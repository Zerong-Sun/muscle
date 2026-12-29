# E1 v2 研究记录｜12 组独占计时完成，保留失败成本与两套判分

2026 年 12 月 29–30 日，UTC+8。首轮共享 GPU 的结果不足以判断性能。本轮先复跑同一任务，再拆开准备、调度、内核与物理质量。正式计时有 3,006 次独占检查，未检测到其他计算客户端。**保留独立上下文并行方案供逐批核验，保留 V16 作连续运行基线。** [总览](../README.md) · [独占汇总](results/2026-12-29/E1/exclusivity.csv)

[问题与证据](#map) · [实验过程](#log) · [排期与异常](#concurrency) · [费用口径](#cost) · [复算与重跑](#replay) · [输入和源码](#source)

<a id="map"></a>
## 各项验收从哪里查

| E1 要回答的问题 | 对照与读数 | 可复查的资料 |
|---|---|---|
| 准备能共用到哪一步 | 五域，各自极小化一次，副本独立赋速热化。单次冷启动与两轮摊销分列 | [准备原件](results/2026-12-29/E1/F01/raw.zip) · [完整进程](results/2026-12-29/E1/profile.csv) · [分组成本](results/2026-12-29/E1/costs.csv) |
| 并批是否改动状态或输出 | 冷启动、拓扑复用、混合规模、按原子数分桶、异步写盘、设备统计、双副本并行。显式水另测常驻与重建 | [短任务](SHORT.md) · [逐副本七项摘要与能量差](results/2026-12-29/E1/isolation.csv) · [GPU 统计](stats/README.md) |
| 网格、截断、邻居余量、精度怎样取舍 | 原生、V16、重分短长程和 16 种双网格组合。先比较同帧力与势能，再定时并复核留出帧 | [配置筛选](sweep/README.md) · [精度原表](sweep/results/2026-12-29/E1/K02/accuracy.csv) |
| 不同规模和溶剂是否都受益 | 五个隐式溶剂结构域（639–799 原子），2,685 原子纯水，8,867 原子含水蛋白。邻居表另作暴力抽检 | [跨规模历史对照](../v1/kernel/README.md#scale) · [本轮分类邻居表](neighbor/README.md) · [逐次覆盖](neighbor/results/2026-12-29/E1/N02/coverage.csv) |
| 具体慢在哪段 | 设备侧构表、索引与电荷写入、网格变换、力回传、约束。主机侧调用和等待。三种时钟分别保留 | [历史内核时间](../v1/kernel/results/2026-12-29/E1/K01/profile.csv) · [新构表诊断](neighbor/results/2026-12-29/E1/N02/diagnosis.csv) · [同步调用](sync/README.md) |
| 是否保留物理质量 | 1 ns 漂移、约束、恒温统计、两套参考的集合误差和跨家族配对结果 | [长测](LONG.md) · [温度](results/2026-12-29/E1/thermostat.csv) · [集合误差](results/2026-12-29/E1/quality.csv) · [同时上界](results/2026-12-29/E1/noninferiority.csv) |

这些实验覆盖不同规模与溶剂比例。新双网格的 1 ns 性能只在 Villin 上验证，纯水盒只用于邻居表。内核分项来自独立诊断，各方案均另计全进程秒。不能把历史内核用时当成本轮入选配置的实测分解。

<a id="log"></a>
## 怎样避免用复核结果回头挑方案

1. 12 月 29 日先固定 [protocol.json](protocol.json)。历史主判据不改，R01 的四条同协议参考单列。J01 用单独种子检查执行路径。T01 对照 CPU 与 GPU 接触统计。Y01 记录共享状态下的同步调用。L01 从 101 初态启动首轮 loop 延长，K02 先离线判分同帧 GPU 结果。以上均不作正式性能排序。[试运行](results/2026-12-29/E1/J01/process.jsonl) · [首轮记录](../v1/LOG.md)
2. 23 时 53 分起按原样重测 X01，继而运行 F01、邻居表和 Y02。K02 在 23 时 57 分 30 秒锁定 [z24_r675_mid_p28](sweep/results/2026-12-29/E1/K02/selection.json)，再用另四个种子和十个留出帧复核。K03 的四个 50 ps 种子和交替顺序在 K02 正式计时前已定。X02 做七种调度筛查，X03 固定三种方法复验。[跨轮比对](results/2026-12-29/E1/repeat.csv) · [K03 逐对数据](results/2026-12-29/E1/sustained_pairs.csv)
3. 12 月 30 日零时后进行 X04 显式水状态隔离、R01 同协议参考、N02 修订重跑和 K03。按 X02 筛查结果追加 X05，以新初速独立比较双副本并行。追加 K04，用 K02 锁定配置和已保存的 101、202 初态做两对 1 ns 完整计时。追加组分别报告，未并入原定复验。L02 待正式计时结束后才共享 GPU。目录日期沿用实验启动日。[独占时间线](results/2026-12-29/E1/exclusivity.csv) · [X05 方案](x05.py) · [K04 原件](results/2026-12-29/E1/K04/raw.zip)

<a id="concurrency"></a>
## 如何确认其他任务已恢复

[排期记录](results/2026-12-29/E1/dispatch.csv)按秒摘录调度和恢复事件。23 时 14 分起暂停 V17 新任务派发，已启动的任务继续运行。接通电源后，原电源管理程序在 23 时 32 分恢复派发。重新暂停时已多启动一条，仍等它自然完成。23 时 53 分 52 秒在跑任务归零。仅在正式计时窗口暂停 Blender，每段结束即恢复。最后一次在 00 时 23 分 15 秒恢复 Blender，下一秒恢复 V17 调度。L02 开始时已测到两个 V17 进程。

- 首次 N02a 纯水小体系绕过建表，子进程正常退出却没有六条必需的抽检记录。主控判失败，保留 1.519 秒费用。修正后给三种方案同时启用建表并重跑全组。[失败原件和原因](neighbor/results/2026-12-29/E1/N02a/README.md) · [失败监控](results/2026-12-29/E1/exclusive/N02a.jsonl)
- 23 时 55 分 32 秒，恢复计时的辅助程序未找到续跑日志，约一秒后恢复渲染。此时没有试验启动。建立日志后再执行，未重复使用旧进程的输出。
- [独占原始监测](results/2026-12-29/E1/exclusive/)中，12 个成功组共 3,006 次检查，含 12 次启动前检查。2,839 次读到本组计算客户端，其他计算客户端为零，Blender 采样占比最高为零。桌面合成仍在运行，采样之间可能有短暂活动。另有 1,483 次独立温度与负载读数，芯片最高温度读数范围 52.67–61.11 °C，热状态均为 0。未采到温度的短进程保留空值。[监测程序](exclusive.py) · [温度探针](../v1/thermal.m)

<a id="cost"></a>
## 研究、生产和核验各花了多少时间

[进程账本](results/2026-12-29/E1/campaign.csv)只加总记录过完整墙钟的 E1 子进程，每个进程计一次。各组可能重叠，不能据此推算从开始到交付的历时。共享组不作独占 GPU 小时计费。空白 CPU 核时表示没有采集，不能代作零。

| 范围 | 进程数 | 墙钟合计，秒 | 用途 |
|---|---:|---:|---|
| 12 组独占实验 | 312 | 1,690.23 | 含诊断、对照、复核和失败的标签 |
| 首次 N02a | 1 | 1.52 | 诊断记录缺失，剔出比较，费用保留 |
| 共享预检 J01、Y01 和 K02 同帧检查 | 30 | 112.34 | 功能与精度 |
| 共享物理核验 L01、L02 | 2 | 4,839.50 | 仅比较漂移和集合 |
| CPU 独立复读 A01、A02 | 12 | 9.06 | 两组各三种方法，正反各一次 |
| 合计 | 357 | 6,652.64 | 只含有完整进程记录的试验 |

其余有计时的操作见[分项补表](results/2026-12-29/E1/ancillary.csv)。T01 单独建立统计上下文 0.829 秒，六次调用共 0.042 秒。N02 共同输入与首次高精度参考准备 25.377 秒，按回传坐标复核 1.689 秒。构建、历史模拟、人工整理和未计时的离线分析未计入表内。没有设备小时或电费单价，保留实测时间。

**如何看生产节省。** 五域实际共做一次 F01，耗时 5.704 秒。单独部署一种方法时它需要承担整笔，所以[方法比较表](results/2026-12-29/E1/costs.csv)给每种方案都加一次，不能再跨方法相加。独立参考 R01 的 20 条轨迹另用 55.32 秒。X05 生产加判分比异步串行少用 13.88 秒，低于 X02 七方案筛查的 47.66 秒。K02 从首次同帧检查到留出复核共 107 个进程、179.83 秒，同样超过 K04 两条 1 ns 对照的 54.47 秒差额。两项节省都只描述该次生产量，不证明已收回全部研究成本。[核验耗时 A01](results/2026-12-29/E1/A01/process.jsonl) · [A02](results/2026-12-29/E1/A02/process.jsonl)

<a id="replay"></a>
## 如何复算现有原件

在完整仓库根目录执行。Python 3.11 或 3.13 配 NumPy 即可。禁用字节码写入，保持断言开启。程序只读数据，校验两版文件摘要、输入和任务顺序，核对归档轨迹、逐帧输出、采样窗口和汇总表。

```sh
w="$PWD/molecular_dynamics/database/frontier/e1/v2"
python3 -B "$w/check.py"
```

若需重新计时，先按 [v1 构建说明](../v1/build/README.md)准备同版 macOS、Apple Clang、Python、OpenMM、NumPy 和 GROMACS 拓扑。在已空闲的 GPU 上使用下列命令，新输出只写临时目录。保留该目录以便核验。安装路径不同可能改变动态库摘要。重跑使用修正后的邻居表，不重放失败。脚本不会暂停其他工作。

```sh
set -eu
w="$PWD/molecular_dynamics/database/frontier/e1/v2"
d=$(mktemp -d)
p=$(command -v python3)
export GMX_INC=/opt/homebrew/share/gromacs/top
unset OPENMM_PLUGIN_DIR PYTHONOPTIMIZE PYTHONPATH
sh "$w/../v1/build/build.sh" "$d/build"
sh "$w/sweep/build.sh" "$d/build" "$d/sweep"
sh "$w/neighbor/build.sh" "$d/build"
"$p" -B "$w/neighbor/prepare.py" "$d/in"
clang -fobjc-arc "$w/../v1/thermal.m" -framework Foundation -framework IOKit -o "$d/thermal"
"$p" -B "$w/sweep/run.py" accuracy "$d/K02" --build "$d/sweep" --thermal "$d/thermal"
sh "$w/formal.sh" "$p" "$d" "$d/thermal" "$d/build" "$d/sweep" "$d/build"
"$p" -B "$w/long.py" 101 "$d/L01" "$d/thermal" "$d/build"
"$p" -B "$w/long.py" 202 "$d/L02" "$d/thermal" "$d/build"
"$p" -B "$w/seal.py" "$d" "$d/archive" F01 R01 X01 X02 X03 X04 X05 L01 L02 K03 K04 exclusive
```

[formal.sh](formal.sh) 会按新测结果重新选择配置。K03 和 K04 使用同一个选择文件。若本轮选择不同，作为新实验归档。单独复测现有归档的 CPU 判分开销，可另建空目录再运行 [accept.py](accept.py)。A01 对应 X03，A02 对应 X05。输入路径固定为发布版，不会自动改读新轨迹。

<a id="source"></a>
## 原始输入、代码与历史版本

- [首轮任务原文](../v1/sources/assignment.md) · [首轮固定快照](../archive/2026-12-29-v1.md) · [结构输入](../v1/inputs/) · [历史参考及版本](../v1/METHODS.md) · [超家族分组](families.csv)
- [判据](protocol.json) · [方法](METHODS.md) · [任务生成](batch.py) · [调度追加](x05.py) · [50 ps](sustained.py) · [1 ns](marathon.py) · [旧配置延长](long.py)
- [原件归档](seal.py) · [轨迹复算](replay.py) · [长时复算](persistence.py) · [统计与配对](report.py) · [逐进程核算](ledger.py) · [回归测试](test_replay.py) · [文件摘要](SHA256SUMS)
