# A1 v1 研究记录｜盲题筛选、隔离和复算

2026 年 12 月 29 日（北京时间），运行号 `run-01`。首轮检验评测端能否识别已知错误。参测进程只读取公开 JSON，评测进程用冻结文件判分。[查看结论](../README.md) · [查看本轮审计](results/2026-12-29/run-01/audit.json)

[试题如何选定](#history) · [误差如何计算](#method) · [如何复算](#commands) · [如何提交](#submit) · [版本与来源](#refs)

<a id="history"></a>
## 哪些试题被剔除了

| 时间 | 检查 | 决定 |
|---|---|---|
| 21 时 59 分至 22 时 05 分 | 固定接触缓冲带、核心位点和负对照。第一次链端夹具直接拼接两段坐标，连接处异常 | 改为绕同一连接点旋转末端三点，保持相邻距离。判据不变，链端变化单独测试 |
| 22 时 07 分至 22 时 14 分 | 核对完整序列、链号、备用构象、单位及跨缺口的邻接关系。发现按共同位点导出 A 会暴露 B 的缺口 | 公开 A 的全部可见位置，交集与 B 的对齐留在评测端。开发封包只用于自测 |
| 22 时 36 分至 22 时 40 分 | 与 [B3 三批来源摘录](exclusions.csv)交叉检查。3 组涉及 5 个重复结构号，再查母蛋白和序列，另有 3 组暴露 | 初选包触发拒绝。替换共 4 个正例、2 个对照。新版与登记的 19 个结构、14 个母蛋白和 12 条序列无重合，未审计全部同源折叠或预训练库 |
| 22 时 41 分 | 先过合成、重排和几何检查，封存后用独立进程执行复制起点对照，冻结文件并重复判分 | 两次得分一致。启用正式清单，保留所有失败对照和空值。初选材料留在本机评测目录 |

最终 20 份原始 PDB 文件逐份核对摘要、序列和 Cα 提取结果。正例各有 5–108 对接触跨过缓冲带，4 个对照均为 0 对。机制包括域开合、局部重排、离子或配体响应、连续柔性与末端变化。按可分性筛选会高估随机蛋白上的可识别程度。衍射采集温度不能当作模拟温度。

<a id="method"></a>
## 集合、时序和几何各怎么算

- **可解过程。** 在完整微态上算转移矩阵的 1、4、16 次幂，再按可见起态的平稳条件分布投影。占比以总变差（每态绝对概率差之和的一半）计，另报稀态误差。驻留从进入 A 的通量分布开始，首达均值从 A 的条件平稳分布开始。步数没有物理单位。`1e-12` 只用于数值恒等式。缺第三态时占比误差为 1/13，未知时钟留空。[逐对照结果](results/2026-12-29/run-01/synthetic.csv)
- **接触回放。** 初距小于 0.8 nm 和在 [0.8, 0.95) nm 内的两组 Cα 对均要求序号差至少 4。用种子 20261229 在各副本内打乱整帧，检查逐对计数、相邻翻转率、重复首帧与奇偶抽帧后的同滞后计数。每条轨迹先对接触和相邻帧平均，再等权平均副本和条件。用整条副本作配对单位，穷举 nⁿ 种有放回抽样，取均值差的 2.5% 和 97.5% 经验分位。mdCATH 间隔 1 ns，Villin 去首帧后间隔 50 ps。接触翻转不能换算成跨稳态速率。[逐次记录](results/2026-12-29/run-01/replicas.csv)
- **发现与路径。** 只对共同观测位点评分，候选相邻 Cα 距离须为 0.27–0.46 nm，非相邻对须大于 0.25 nm。发现题按 [几何规则](../README.md#limits)计分。合成再访需两次停留于 B，中间回到 A，每段至少三帧且距离有变化。该检查不授权物理时钟。路径题各取本地第一条参考的首末保存帧，固定这两个端点，对中间帧的非局部距离算逐帧平均绝对误差。复制起点直到最后一帧才切换，6 题为 0.0459–0.1065 nm。每题只有一条对照，无法估计跨起点区间。[逐题误差](results/2026-12-29/run-01/audit.json)

<a id="commands"></a>
## 怎样复核冻结结果

在仓库根目录执行。公开复算需要 Python 3.11 和 NumPy。`reviewer_verified=false` 表示未使用评测密钥。私有复核另用本机的 `cryptography`，本次为 50.0.1。

```sh
r=molecular_dynamics/database/frontier/a1/v1/results/2026-12-29/run-01
.venv/bin/python -m molecular_dynamics.database.frontier.a1.v1.run "$r"
```

评测端在上面命令后追加 `--key "$key"`。本机 `key=p0/private/dynamic-a1/2026-12-29/run-01.key`。程序验证密文、脚本和输入，临时恢复取样依据，重建所有题目并重新判分。私有来源页在同级 `clean/SOURCES.md`。密钥和明文目录都没有入库，需由评测者单独保管。只把 `public/` 交给参测者，使用隔离账户或独立机器。能读取本机私有目录的人具备揭盲权限。

<a id="submit"></a>
## 怎样冻结一次新提交

[模板](results/2026-12-29/run-01/public/template.json)中每题一行对象，按题号匹配。发现题填 N×3 数组，路径题填 T×N×3，单位 nm。坐标按输入顺序，`residue_ids` 从 1 计数。`null` 为拒答。条件与输入的 `target` 匹配。未知费用留空，金额与币种成对。可用 `--training-hashes` 提供训练序列 SHA-256 小写十六进制字符串组成的 JSON 数组，精确重合时拒绝。未提供时标为未申报，不能据此宣称未见家族。

```sh
m=molecular_dynamics.database.frontier.a1.v1.benchmark
key=p0/private/dynamic-a1/2026-12-29/run-01.key
d=$(mktemp -d)
.venv/bin/python -I molecular_dynamics/database/frontier/a1/v1/copy_start.py < "$r/public/split.json" > "$d/submission.json"
receipt=$(.venv/bin/python -m "$m" freeze "$r" "$d/submission.json" "$d/frozen.json")
.venv/bin/python -m "$m" score "$r" "$key" "$d/frozen.json" "$receipt" "$d/review.json"
```

正式评测由评测者在揭盲前独立保存回执。禁止向搜索端回传含逐题标签的 `review.json`，后续比较换新批次。上面命令用复制起点对照，新测耗时与原回执会不同。正式归档的[冻结记录](results/2026-12-29/run-01/copy_a.frozen.json)给出每题 CPU 秒数、墙钟和坐标 JSON 字节数。本轮含封包和自检共 0.936 秒墙钟、0.839 秒进程 CPU 时间，不含前期检索、人工核对、启动和历史 GPU 计算。未估算货币费用。

2026 年 12 月 29 日复核。重新冻结复制起点对照并用评测密钥判分，复现命中 0/8、误报 4/4，6 道路径题均有独立得分。独立分支运行 `.venv/bin/python -m pytest tests/test_dynamic_*.py`，45 项专项测试全部通过。全库测试 763 项通过，122 项跳过，另有 11 项子测试通过。

<a id="refs"></a>
## 版本与原件

- 输入快照 `051310c`，评测代码与本轮输出 `9c9ecf6`。[audit.json](results/2026-12-29/run-01/audit.json)逐文件登记 SHA-256，含 [split.json](results/2026-12-29/run-01/public/split.json)、[answers.fernet](results/2026-12-29/run-01/answers.fernet)、[replay.csv](results/2026-12-29/run-01/replay.csv) 和运行版本。
- 生成与审计见 [run.py](run.py)、[panel.py](panel.py)、[benchmark.py](benchmark.py)、[scoring.py](scoring.py)、[controls.py](controls.py) 和 [copy_start.py](copy_start.py)。[路径开发原件](../../internal/results/conformations.npz)仅用于已知端点任务。
- 原始结构见密文内 `manifest.json`，含 20 个 [RCSB PDB](https://www.rcsb.org/) 记录与下载地址、19 条论文链接，另 1 条论文待核实。接触来源见 [source.csv](../../sampling/source.csv) 与 [mdCATH 方法第 3 节](https://arxiv.org/html/2407.14794v1)。
