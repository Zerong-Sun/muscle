# P0 六项复核｜B1 暂留连续坐标，B3 保留原基线

2026-12-31，按[事前方案](PLAN.md)复核主线 9bb257cd。**两项均未通过独立验收。** B1 的 320 K 分歧集中在旧副本 4，348 K 的失败跨副本存在。B3 误报在不同种子间重复出现。按[排期](../../../../../prd/dynamic_protein_generation.md#start)保留正式验证预算，优先等齐一个温度的三条独立副本。新增模拟仅用于 A4 的短时误差复核。

[六项交付](#results) · [过程与费用](#record) · [复算](#replay) · [原始资料](#files)

<a id="results"></a>
## 哪些结论改变了下一步

| 方向 | 本次证据 | 决定 |
|---|---|---|
| [B1 状态边界](../../b1/v3/README.md) | 320 K 几何能判侧而接触不能的 342 帧中，228 帧来自同一副本。348 K 逐一去掉一条后仍未通过。 | 不删副本。两温度各缺三条同协议独立运行。 |
| [B3 终态搜索](../../b3/v5/README.md) | 复查 226 对，a05 六个种子的误报均有其他种子支持。h02 两个确认中心相距 0.100397 nm，c02 缺全链匹配。 | 维持原判据。没有新盲测批次，不能用旧题重计成功。 |
| [B2 候选重达](../../b2/v3/README.md) | 局部接触在 9/12 个候选上重现，整体邻域 0/12。 | 仅保留候选，1kwgA03 三个起点优先复核。 |
| [A1 评测](../../a1/v2/README.md) | 20 项自检及 52 组重排通过，登记 44 道已暴露题。 | 旧题限回归。 |
| [A2 来源](../../a2/v2/README.md) | 3,810 次运行扣除历史和完全相同的文件组合后留 1,398 条。 | 仅计入审计，不赋物理时间。 |
| [A4 泛化](../../a4/v2/README.md) | 原 15 项告警组合均重现，新增的单对告警未重现。 | 保留物理复核，已连接的近邻同组。 |

<a id="record"></a>
## 本轮运行与失败怎样记录

1. 固定 [PLAN.md](PLAN.md)，登记旧输入和缺口。回放 A1、B1 接收测试和 B2 v2，核对 15 张 CSV、两份 Parquet 及原判定。[回放日志](logs/regressions.txt) · [B1 接收记录](../../b1/v3/results/2026-12-31/01-p0/intake/run.json)
2. 原规则重判 B3 共 3,810 次。日志中 16 个确认提名按运行合并后为 9 次，全部来自旧开发材料。重判后才做跨种子诊断，未改变原提名或费用。[重判日志](logs/b3.txt) · [逐题统计](../../b3/v5/results/2026-12-31/01-p0/b3_cases.csv)
3. A4 使用原准备坐标、OpenMM 8.6.1 和 Apple M2 Pro OpenCL 单精度，先跑 8 条，按[追加登记](FOLLOWUP.md)再跑 2 条。10 条共 100 ps，累计墙钟 32.36 秒，进程 CPU 7.59 核秒，含各次初始化与写出，未计历史准备和环境安装。没有独立设备计时或货币账单。[首批](../../a4/v2/results/2026-12-31/01-p0/a4_reference.csv) · [追加](../../a4/v2/results/2026-12-31/01-p0/a4_extra.csv)
4. 复查 B2 尾端不足三帧的九次进入。四次在已观察帧内就失去同组条件，归为失败。其余五次才记为右删失，即观察结束时还无法判断。[逐次记录](../../b2/v3/results/2026-12-31/01-p0/b2_entries.csv)

<a id="replay"></a>
## 如何复算 26 张结果表

从本目录运行。CPU 使用 Python 3.11.5、NumPy 2.4.6。B3 使用 Python 3.9.6、NumPy 1.26.2。TMTOOLS 指向含 tmtools 0.3.0 的模块目录，若已安装可不设。仅重算评分和表格，无需密钥、网络或新模拟。

```sh
export CPU="$PWD/../../../../../.venv/bin/python" B3=/usr/bin/python3
w=$(mktemp -d)
sh verify.sh "$w/tables"
```

[verify.sh](verify.sh) 的[计时日志](logs/replay.txt)按脚本列出墙钟、用户和系统 CPU 秒。B1 用 0.33 秒，B2 用 0.53 秒，A4 复评用 0.14 秒，B3 配对用 6.65 秒，分组用 41.65 秒，来源核验用 3.79 秒。仅计本次表格复算。全部 26 张逐字节一致。

若要独立重跑 A4 模拟，在仓库根目录设置 GPU 为带 OpenMM 的 Python 3.13 解释器，执行以下命令。使用新目录，实际浮点轨迹和费用可能不同。

```sh
f=molecular_dynamics/database/frontier/p0/v1
w=$(mktemp -d)
export GPU
sh "$f/reference.sh" "$w/initial"
sh "$f/reference.sh" "$w/extra" followup
```

<a id="files"></a>
## 原件和代码在哪里

- [研究计划](../../../../../prd/dynamic_protein_generation.md#p0) · [进度表](../../../../../prd/dynamic_protein_progress.md#tracks) · [任务表](../../../../../prd/dynamic_protein_tracks.csv)
- [boundaries.py](boundaries.py) · [returns.py](returns.py) · [corroborate.py](corroborate.py) · [grouping.py](grouping.py) · [ledger.py](ledger.py) · [reference.sh](reference.sh) · [review.py](review.py) · [records.py](records.py)
- [A1 原评测](../../a1/v1/RECORD.md) · [A4 规则](../../a4/v1/protocol.md) · [B1 原判据](../../b1/v1/PROTOCOL.md) · [B2 原名单](../../b2/v2/results/2026-12-29_B2_002/supported.csv) · [B3 冻结方案](../../b3/v4/PLAN.md)
