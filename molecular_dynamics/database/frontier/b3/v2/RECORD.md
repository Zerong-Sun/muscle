# B3 第二轮研究记录｜放宽提名未找回隐藏构象，保留原门槛

2026 年 12 月 29 日，北京时间。针对[首轮](../archive/2026-12-29-v1.md)“几何已匹配却没获提名”的问题，只改变候选离开起点的判据。**新题探索轨迹完全相同，两版全链确认均为 0/7，修订版还误报 1 道对照。** 另做 A1 正式提交、B1 和 B2 上游核查以及同协议全原子试验。各项独立计分，无可比较的首次全链确认成本。

[先后顺序](#timeline) · [配对结果](#paired) · [独立复验](#challenge) · [成本和区间](#cost) · [复算](#run) · [来源](#source)

<a id="timeline"></a>
## 预测和判分如何隔离

| 时间 | 信息、决定与留存文件 |
|---|---|
| 22:40 起 | [上游复核](upstream/README.md)重读五域存档。33 个不同起点到 1 ps 时有 17 个保留同组接触，要求全部帧保持则为 15 个。唯一跨种子配对在积分前已相近，不能计作独立抵达。 |
| 22:47 起 | [A1 公开题](../../a1/v1/results/2026-12-29/run-01/public/split.json)到位。用 v1 冻结方法搜索，输入仅有发现题匿名 A。独立参照端另从 [Villin 起点](atomic/reference/public/start.pdb)发射 4 条各 100 ps 的轨迹。 |
| 22:51–22:56 | 全原子试跑出现一次积分发散，单独复现后修改生成起点的能量上限，原试跑单列。正式 20 次从头运行，协议、原因和原代码见[修订记录](atomic/PLAN.md)。 |
| 22:53:57 | [独立选题](heldout/README.md)从 65 个条目中留下 10 题，先封存结构和评分规则。配对新题和开发回放并行启动，三进程分开工作。修订规则在看到本次开发回放结果之前已经固定。 |
| 22:54:22 后 | [A1 独立评测者](a1_review/README.md)为 30 份提交留存回执再判分。每份发现题 12/12 拒答，路径题 6 道另列。[从头重算](results/2026-12-29/a1.log)的 330 次有效搜索决定、逐轮临时轨迹摘要与原件相同。 |
| 22:57–23:02 | 开发批回放完成后检查漏报。新题两组分别于 23:01:21、23:01:24 完成，核对[两份冻结回执](results/2026-12-29/pair.sha256)才读取评测端。搜索用临时目录，只含匿名 A 和五份源文件。 |
| 23:02 后 | [全原子提交冻结](atomic/results/2026-12-29/predictions/freeze.json)后，按预案换初速，另加[从 A 的 6 次无偏发射](atomic/RETURN.md)。参照密封到提交完成，补充发射脚本在读取目标前固定。揭盲后补做全链长窗分析、碰撞反例与独立重算，均不改变原分数。 |

隔离采用独立角色、临时工作目录、只读输入和 SHA-256 校验。共同工作区不提供物理访问隔离。已用过的题仅可复算和开发，后续方法比较要另取新题。

<a id="paired"></a>
## 同样的探索数据为何仍找不到 B

[预案](PLAN.md)保留原有全局入口，增加局部位移或区块姿态变化入口。其余计算、提名排序、每轮两处复验名额、每处两条复验、候选邻域 0.10 nm、独立根和外部打分均不变。去除链两端各三位，刚体配准后到 B 的均方根偏差须不超过 0.14 nm 且小于到 A 的距离，活动区偏差还要降至原始差异的 60% 以内。要求探索、两次复验与另一独立根的末三帧都匹配。[判分代码](heldout/judge.py)

| 数据与规则 | 提名次数 | 双复验通过 | 至少一条复验失败 | 已匹配且获提名的段 | 最终确认 | 对照误报题 |
|---|---:|---:|---:|---:|---:|---:|
| 开发原规则 | 297 | 193 | 104（35.0%） | 0/9 | 0/3 | 0/2 |
| 开发修订 | 416 | 273 | 143（34.4%） | 4/9 | 0/3 | 1/2 |
| 新题原规则 | 639 | 371 | 268（41.9%） | 0/0 | 0/7 | 0/3 |
| 新题修订 | 883 | 555 | 328（37.1%） | 0/0 | 0/7 | 1/3 |

[各方法分母](results/2026-12-29/contrast/methods.csv) · [逐次配对](results/2026-12-29/contrast/pairs.csv) · [开发命中在哪一步流失](results/2026-12-29/dev-local/diagnostic/geometric.csv) · [新题全部几何匹配](results/2026-12-29/hold-local/diagnostic/geometric.csv)

表中 0/0 表示没有末三帧全匹配的探索段，不计算比例。复验失败是短时不存留的观测，不能把所有其余候选认作真状态。每道新题每个方法各有 6 次运行。7 道构象题包括 5 对同晶体不同链和 2 对核磁共振模型。只有两道晶体题的配体种类、数量与占位一致。[逐题来源及条件](heldout/README.md#cases)与[起点查重](overlap/README.md)均保留。

1. [配对核对](contrast.py)验证开发 150 对、新题 300 对运行。原始池、筛选特征、入选编号和全部 7,200 段探索坐标逐一相同。新题原始池按生成组共享口径为 7 × 6 × 64 = 2,688 个正题提案，均未匹配。直接组 t10 仅有两帧几何匹配，来自同一条延续路径。
2. 将精确 B 作为静态结构事后检查，[旧规则](results/2026-12-29/hold-base/scores/reference_gate.csv)只接受 t04、t08、t10，[修订规则](results/2026-12-29/hold-local/scores/reference_gate.csv)接受全部 7 个。此检查不要求轨迹存留，不进入成绩。新题实际损失主要出现在生成及到达之前。
3. [独立根检查](results/2026-12-29/contrast/independence.csv)中，t06 混合组误报的两条分支起点到候选为 0.078、0.106 nm，其中一条起步已在邻域内。t08 自适应对照两条起点均在邻域外，但候选不匹配隐藏终态。开发题 q05 的两次告警提名共享同一个根，只计一次运行告警。

<a id="challenge"></a>
## 撤去引导后能否再次抵达或持续存留

主比较只使用预设的两次短复验。补充检查先按相同题和方法，用后三个种子的候选复核前三个种子，再按 0.10 nm 去重。每个中心换 4 套初速。窗口逐个判定，离开后可能再进入。

| 阶段与轨迹数 | 160 步 | 320 步 | 640 步 | 960 步 | 1,280 步 | 1,600 步 |
|---|---:|---:|---:|---:|---:|---:|
| [开发修订，16 条](results/2026-12-29/dev-local/extended/challenge.csv) | 16 | 10 | 1 | 0 | 0 | 0 |
| [新题原规则，8 条](results/2026-12-29/hold-base/extended/challenge.csv) | 8 | 8 | 6 | 1 | 0 | 0 |
| [新题修订，48 条](results/2026-12-29/hold-local/extended/challenge.csv) | 47 | 27 | 12 | 3 | 2 | 3 |

揭盲后对不同根重复到达的中心和最后窗口仍有留存的中心追加[压力测试](stress.py)。5 个中心各 8 条独立发射，共 128,000 步、6.76 CPU 核秒。t08 在第 160、1,600、3,200 步分别为 5、0、0 条通过。40 条中有 2 条在最后窗口通过，来自 t01、t10，但没有一条在全部 20 个窗口通过。首次写清单时传入了字符串路径，导致哈希记录失败。保留[首次输出](results/2026-12-29/stress-test/)，改为 Path 后完整重跑，两次轨迹和逐窗表逐字节相同。[正式逐次成本](results/2026-12-29/stress/costs.csv) · [全部 800 个窗口](results/2026-12-29/stress/windows.csv)

全原子部分独立报告。[局部取向](atomic/README.md)与[再访反例](atomic/audit/README.md)说明直接设置的侧链角度可以在短时保留。20 次主运行只有一项提交另有未设置该角度的独立 A 根。另查[全链接触](contacts/README.md)，240 个短探索段均未稳定改变三对接触。对[6 条较长轨迹](contacts/longer/README.md)做滑窗回放，22 组三元组中 6 组跨副本出现，挑选 4 组各做两次独立发射，均未保持到 5 ps 末窗。该回放已知道参照汇总，不计入盲测。

<a id="cost"></a>
## 质量、费用和不确定性怎样比较

| 运行范围 | 搜索次数 | 积分步 | CPU 核秒 | 批次墙钟秒 | 评分墙钟秒 |
|---|---:|---:|---:|---:|---:|
| [A1 首轮](results/2026-12-29/a1/costs.csv) | 330 | 1,689,600 | 313.39 | 408.40 | 1.80 |
| [开发修订](results/2026-12-29/dev-local/costs.csv) | 150 | 768,000 | 129.50 | 232.32 | 6.66 |
| [新题原规则](results/2026-12-29/hold-base/costs.csv) | 300 | 1,536,000 | 303.06 | 446.98 | 4.64 |
| [新题修订](results/2026-12-29/hold-local/costs.csv) | 300 | 1,536,000 | 299.83 | 444.08 | 5.59 |

同一台 Apple M2 Pro 主机上存在并发，批次墙钟互有重叠。搜索 CPU 包含载入、构模、生成、筛选、积分、短复验和预测落盘，编译、评分、延长与审计单列。两版新题都无确认，不能由墙钟差推断加速。无可核实货币单价。四套[独立全原子成本](atomic/README.md#fail)与粗粒化模型分开解释。

- 每个题和方法的 6 次种子为一组。两版正题各有 210 次运行右删失，不把未发现记为零秒。0/6 的 Wilson 95% 描述区间为 0–39.0%。修订版 t06 混合组误报 1/6，区间 3.0%–56.4%。[原逐题表](results/2026-12-29/hold-base/scores/summary.csv) · [修订逐题表](results/2026-12-29/hold-local/scores/summary.csv)
- 步数和 CPU 预算分别截断，未完成一轮不计发现。两版正题所有截断点均未确认。新题对照上原规则无告警，修订未通过上限。[原预算](results/2026-12-29/hold-base/scores/budget.csv) · [修订预算](results/2026-12-29/hold-local/scores/budget.csv)
- [A1 正式题](a1_review/README.md)按公开要求另计，30 份共用题目，不合并增加样本量。每份全拒答，0/8、0/4 对应上界 32.4%、49.0%。不能据此推断有提交时的误报率。
- [上游记录](upstream/README.md)是同一批 B2 轨迹的复查。[首轮合成检验](../v1/synthetic/README.md)和[六体系历史回归](../v1/regression/README.md)均单列。没有用已知终点引导搜索。保留原提名入口，下一轮只改提案生成，固定其他费用和验收条件。

<a id="run"></a>
## 怎样复核本次交付

[逐次总表 discoveries.csv](results/2026-12-29/discoveries.csv)以题组和运行编号为联合键。含 v1 的 360 次、A1 的 330 次实跑和 30 次输入拒绝、开发回放 150 次、成对新题 600 次和局部试验 20 次。按 level 分层读取。A1 不公开单题标签，匹配和删失留空，拒答仍保留在正式汇总分母中。几何题按是否确认计数，局部题按匹配的取向数计数。evidence 从 B3 目录起算。不可把不同口径的命中或积分步合并成单一指标。

从仓库根目录执行。第一组使用本机 Python 3.9 和项目 Python 3.11 复算配对实验、A1 公开回执和上游结果，不需要密钥。A1 官方评分由独立评测者完成，重复评分见[评测端回执](a1_review/results/2026-12-29/r01/manifest.json)。全原子运行和复查依赖另列在[环境与命令](atomic/README.md#run)。清单覆盖可移交的文件。独立参照本机中间轨迹保留在被 Git 忽略的 checkpoints 目录，另以成本表中的摘要核对，跨机复算可直接用[封存数组](atomic/reference/sealed/results/2026-12-29/r01/samples.npz)。

```sh
b=molecular_dynamics/database/frontier/b3
v="$b/v2"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/python3 -B "$b/v1/verify.py"
/usr/bin/python3 -B "$v/verify.py"
/usr/bin/python3 -B "$v/ledger.py"
/usr/bin/python3 -B "$v/check_release.py"
.venv/bin/python -B "$v/a1_review/review.py"
.venv/bin/python -B "$v/atomic/reference/verify.py"
.venv/bin/python -B "$v/contacts/check.py"
(cd "$v" && shasum -a 256 -c SHA256SUMS > /dev/null)
```

第二组将三次粗粒化运行写入新目录。使用系统 C++17 编译器，搜索代码、编译参数、系统和输入的散列均由运行目录的 freeze.json 记录。重新积分会产生新的计时和回执。两种规则的新题均冻结后才执行联合评分。原记录见[开发冻结](results/2026-12-29/dev-local/freeze.json)、[原规则冻结](results/2026-12-29/hold-base/freeze.json)、[修订冻结](results/2026-12-29/hold-local/freeze.json)。

```sh
dest=$(mktemp -d)
py=/usr/bin/python3
sumfile() { shasum -a 256 "$1" | cut -d ' ' -f1; }
"$py" -B "$v/stage.py" search dev local "$dest/dev-local"
"$py" -B "$v/stage.py" score dev local "$dest/dev-local" \
  "$(sumfile "$dest/dev-local/freeze.json")" "$(sumfile "$b/v1/panel/seal.sha256")"
"$py" -B "$v/stage.py" audit dev local "$dest/dev-local"
"$py" -B "$v/stage.py" search hold base "$dest/hold-base"
"$py" -B "$v/stage.py" search hold local "$dest/hold-local"
sh "$v/score_pair.sh" "$dest"
"$py" -B "$v/contrast.py" "$dest" "$dest/contrast"
"$py" -B "$v/stress.py" "$dest" "$dest/stress"
sh "$b/v1/a1_transfer/run.sh" "$dest/a1" \
  "$PWD/molecular_dynamics/database/frontier/a1/v1/results/2026-12-29/run-01/public/split.json"
```

<a id="source"></a>
## 原文件、入口和校验结果

- [总计划 B3](../../../../../prd/dynamic_protein_generation.md#b3) · [任务分工](../../../../../prd/dynamic_protein_tracks.csv) · [一页结论](../README.md) · [v1 协议](../v1/PROTOCOL.md) · [v2 方案](PLAN.md)
- [隔离和复用程序](stage.py) · [局部条件](gate.py) · [联合评分](score_pair.sh) · [成对核查](contrast.py) · [汇总程序](ledger.py) · [交付检查](check_release.py) · [复算检查](verify.py) · [两次延长的数值对照](checks/readback.log) · [独立复查日志](checks/independent.log) · [全原子逐项重跑](checks/replay.log)
- [新题逐次发现与删失](results/2026-12-29/hold-base/scores/discoveries.csv) · [修订逐次发现与删失](results/2026-12-29/hold-local/scores/discoveries.csv) · [逐条验证](results/2026-12-29/hold-local/scores/validation.csv) · [分支推进与回退](results/2026-12-29/hold-local/diagnostic/segments.csv)
- [评测端结构原件与检索记录](heldout/README.md#source) · [A1 交接与独立复核](a1_review/README.md) · [Villin 数值参照](atomic/reference/README.md) · [全原子轨迹与复核](atomic/README.md) · [归档清单](SHA256SUMS)
