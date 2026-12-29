# A2 v1 研究记录｜怎样复核每条记录能用哪些标签

2026 年 12 月 29 日（北京时间）。`run-01` 冻结六体系回归索引，`b2-01` 在独立目录试验增量导入。两次都按真实来源和保存范围判定可用证据。结果不改变性质训练接口。[查看结论](../README.md)

[登记边界](#scope) · [读表规则](#fields) · [故障与成本](#audit) · [复算](#commands) · [来源](#refs)

<a id="scope"></a>
## 从原件到主表经历了哪些检查

| 时间 | 处理 | 结果 |
|---|---|---|
| 21 时 59 分至 22 时 05 分 | 核对接触位序、Cα 数量、运行账和分配表。初版 4,552 条漏掉内部试跑末帧 | 补回 576 个单帧父节点，拆开投影、试跑和延续。只有后续连续片段启用时间 |
| 22 时 06 分至 22 时 12 分 | 只读导出两组独立观测。用本地分类摘录交叉核验序列摘要，查原文确认 mdCATH 步长与保存间隔 | 5 域归为 4 个已知超家族，Villin 未核实 CATH 分类。缺条件不能产生拼接键 |
| 22 时 37 分 | 逐项检查 Parquet 回读与原件重建是否一致，再用 DuckDB 独立计数 | 主表 5,128 条。10 类故障均被拦截，源文件、记录、计费汇总一致 |
| 22 时 40 分至 22 时 41 分 | 接收 B2 的 `proposals.parquet` 和 `segments.parquet`。逐一核对母体、坐标、步号和许可 | 共新增 1,545 行。760 个候选与旧池相同，81 个在新池内重复。265 个片段共 1,810 帧，只开放结构 |

<a id="fields"></a>
## 哪些键可以用于取数、分组和计费

- **定位。** `record_id` 唯一。`data_path` 相对仓库根，`array_key` 指向 NPZ 数组。保留末尾的 Cα×3 或打包位向量轴，把前导轴按 C 顺序展平，取从零开始的 `offset` 及 `frames` 帧。接触解包按末轴、对数见同域 `_ij`。`run` 是账目，没有坐标。
- **身份。** `sequence_hash` 为大写序列的 SHA-256，`residue_map` 保留来源链、作者编号和残基名。`parent_id` 是直接父记录，`root_id` 是母体系，`run_id` 用于串联账目与分支。共享母体、原序列、超家族或拓扑必须同组。`split=regression` 表示已经使用过的开发归档，不支持未见体系结论。
- **条件。** Villin 的 300 K 是赋初速温度，五个本机域的 320 K 是恒温目标。外部轨迹 320、348、379、413、450 K 分开保存。pH、配体和装配缺失均单列，`condition_id` 为空时禁止跨来源自动拼接。Villin 1,206 行缺同层分类，5,003 行本地产物缺单独许可证记录。科学标签通过不能替代授权审查。
- **结构与权重。** 坐标须为有限值，Cα 相邻间距不超过 0.45 nm，任意两点至少相隔 0.25 nm，并通过来源筛查。`weight_type=branch_estimator` 表示算法分支权重，各次和为 1，并无平衡分布验证。候选生成概率、误差和无证据状态定义保持未知。
- **片段。** 接触轴是第 0–399 个保存序号，相对首帧 0–399 ns，积分步长 0.004 ps。轨迹仅按接触序列回放。连续坐标段的 `frame_steps` 为本支实际步号，步长 0.002 ps，段界按第一和最后保存帧计算。没有从提案前到提案后的跳转时长。缺少入口、退出、删失或路径权重时留空。B2 的 `selected_start` 沿用交接端禁用时间的限制。
- **力。** 主表存 Cα 或观测索引，`all_atoms` 与 `recomputed` 均为假。未随同一帧交付并核验的盒、拓扑、能量、力、检查点及其单位均留空。`precision` 说明归档数组表示，不能据此推断积分精度。
- **损失。** 四个 `valid_*` 布尔值独立读取，`valid_contacts` 另指可回放接触。无观测的损失不参与分子和分母。B2 原拆分存入 `source_split`，重复引用保留在 `duplicate_of`。整合表不替代主档。

<a id="audit"></a>
## 错误如何被抓住，费用如何核算

[主审计](results/2026-12-29/run-01/audit.json)中 `rejected_injections` 给出改动字段、预期失败和记录号。另用测试更改 Parquet 内的坐标地址，即使字段本身合法，也必须与逐记录重建结果一致。母体泄漏测试把整个 1kwgA03 调至测试组，仍因与 1gcyA02 共享超家族被拦截。[专项测试](../../../../../tests/test_dynamic_release.py)

[逐次成本](results/2026-12-29/run-01/costs.csv)中，108 次内坐标生成 667.430 秒，36 次早期生成 402.838 秒，5 次共用准备 30.549 秒，12 次参考 2,037.272 秒，均为历史进程墙钟。`failure_count` 表示该运行是否未过同协议四项精度，实际崩溃重试次数无从推定。未把分支行再次计费。主表本次提取和回读用时 1.940 秒。B2 新增分支墙钟合计 130.964 秒，CPU 12.095 核秒，不含全部生成与共用准备。无价格时不推断费用或提速。

[逐体系清点](results/2026-12-29/run-01/domains.csv)对冻结归档全数复核，没有抽样区间。统计检验与整副本区间见 [A1 回放](../../a1/v1/results/2026-12-29/run-01/replay.csv)。[拒绝明细](results/2026-12-29/run-01/rejections.csv)保留 382 个筛除候选和 144 次生成未达标记录。

<a id="commands"></a>
## 怎样复算

仓库根目录执行。首条核验冻结表，第二条在新目录独立重建。Python 3.11.5、NumPy 2.4.6、PyArrow 21.0.0、DuckDB 1.5.5。摘要不同或回读改变时停止。

```sh
root=molecular_dynamics/database/frontier
r="$root/a2/v1/results/2026-12-29/run-01"
.venv/bin/python -m molecular_dynamics.database.frontier.a2.v1.audit "$r" --verify
.venv/bin/python -m molecular_dynamics.database.frontier.a2.v1.audit "$(mktemp -d)/rebuild"
```

以下两项需要本机 v11 数据库及 B2 交接原件。GitHub 仅含这两项的核验代码和摘要。首次导出时去掉 `--verify` 并改用新目录。实验表与文献表分开，权限 0400。87 条实验涉及 39 条序列、6 组，59 条授权待核实，运行号与接触比例全空。另 4 篇文献的 14 条观测均未关联运行。没有写回源数据库。

```sh
local_out=outputs/dynamic/a2/v1/2026-12-29
.venv/bin/python -m molecular_dynamics.database.frontier.a2.v1.experiment --out "$local_out/run-01" --verify
.venv/bin/python -m molecular_dynamics.database.frontier.a2.v1.ingest "$r/records.parquet" "$root/b2/v1/results/2026-12-29_B2_001" "$local_out/b2-01" --verify
```

2026 年 12 月 29 日复核。从独立分支的历史输入重建主表，用 `cmp` 比对两份 `records.parquet`，字节完全相同。独立分支运行 `.venv/bin/python -m pytest tests/test_dynamic_*.py`，45 项专项测试全部通过。全库测试 763 项通过，122 项跳过，另有 11 项子测试通过。

<a id="refs"></a>
## 原始资料与版本

- 源档提交 `051310c`，索引和程序提交 `9c9ecf6`。[sources.py](sources.py) · [records.py](records.py) · [audit.py](audit.py) · [experiment.py](experiment.py) · [ingest.py](ingest.py)
- [sampling/source.csv](../../sampling/source.csv) · [observations.npz](../../sampling/observations.npz) · [Mirarchi 等，mdCATH 方法第 3 节](https://arxiv.org/html/2407.14794v1) · [原始数据和 CC BY 4.0 许可](https://huggingface.co/datasets/compsciencelab/mdCATH)。[classification.csv](classification.csv)固定 D1 同日分类摘录，含逐域 PDBe 与 RCSB 链接，分类来源为 [CATH，Sillitoe 等](https://www.cathdb.info/download)。
- [internal/METHODS.md](../../internal/METHODS.md) · [allocation.csv](../../internal/results/allocation.csv) · [pools.npz](../../internal/results/pools.npz) · [conformations.npz](../../internal/results/conformations.npz) · [scores.csv](../../internal/results/scores.csv) · [generation/trials.csv](../../generation/results/trials.csv) · [states.csv](../../generation/results/states.csv)
- 本机 `outputs/properties/v11/local/properties.duckdb` 的 `assays`、`v11_md_observations` 两表及 [experiment_audit.json](results/2026-12-29/run-01/experiment_audit.json)。B2 输入、版本、重复数和输出指纹见 [ingest.json](results/2026-12-29/b2-01/ingest.json)。
