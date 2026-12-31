# B3 第七轮｜候选覆盖在一道旧题上改善，独立盲评未通过

2026-12-31。仅改候选生成，完成 180 次回归和 120 次独立题预测。**新方法 compact 与原 shear 均确认 0/1，对照告警 0/1，保留原基线。** 回归题 n05 首次有两个候选通过隐藏几何判据，进入探索后接触变化不足。旧误报 a05 本轮零告警，但新方法提名也明显减少。两道备用题已用完。

[独立结果](#blind) · [回归](#dev) · [候选生成](#method) · [隔离与费用](#cost) · [下一轮](#next) · [复算与来源](#replay)

<a id="blind"></a>
## 独立题的失败发生在提名前

正题 [1FAQ](https://www.rcsb.org/structure/1FAQ) 用 A 链核磁模型 2 和 23，内部均方根偏差 0.16149 nm，精确终态有 13 对接触变化，[满足准入条件](results/2026-12-31/blind/compact/scores/reference_gate.csv)。对照 [3OP8](https://www.rcsb.org/structure/3OP8) 用晶体 A、B 链，偏差 0.02446 nm。题目检验未知结构发现，不能据此认定真实动力学稳态。[来源与原件摘要](reserve/cases.csv)

| 正题指标 | compact | shear |
|---|---:|---:|
| 原始池最近距离（nm） | 0.17517 | 0.20190 |
| 入选点最近距离（nm） | 0.17517 | 0.20190 |
| 探索帧最近距离（nm） | 0.14382 | 0.14683 |
| 距 B 不超过 0.14 nm 的原始候选 | 0/384 | 0/384 |
| 距 B 不超过 0.14 nm 的探索帧 | 0/2,400 | 0/2,400 |
| 提名 / 双复验通过 / 全链确认 | 4 / 0 / 0 | 39 / 4 / 0 |

[逐级覆盖](results/2026-12-31/analysis/coverage.csv)和[逐题结果](results/2026-12-31/analysis/cases.csv)显示，两法均未进入目标半径。compact 正题的八条复验全部回到起点附近。shear 的四次双复验通过均未匹配目标。两法在对照上分别有 19、65 次提名。单题零告警不足以判定总体误报率。五个分支分别都是 0/6，种子层面 Wilson 95% 区间为 0–39.03%。[compact 分支](results/2026-12-31/blind/compact/scores/summary.csv) · [shear 分支](results/2026-12-31/blind/shear/scores/summary.csv)

<a id="dev"></a>
## 回归中哪些改善能复现

比较对象为[上轮五题](../v6/README.md)与 [a05](../v4/results/2026-12-30/alerts.csv) 的原 shear 冻结预测。新方法完整运行六题。三个不调用生成器的分支在八题上共 144 次配对，探索和复验轨迹逐帧一致。直接与混合分支共用每种子 64 个候选及 8 个入选点，各只计一次。

- **n05 有几何命中，仍无合格提名。** 旧法原始池 0/384，compact 为 2/384，入选 1/48。11 个通过几何判据的探索帧都来自种子 31903 的同一候选 50，不能算独立重现。混合分支第 9 段（从 0 编号）的末三帧均匹配 B，但接触变化仅 1、0、1 对，原要求每帧至少 3 对。[逐段原因](results/2026-12-31/analysis/loss.csv)
- **n01、n02 均未覆盖。** 新法原始池最近距离分别为 0.16856、0.18802 nm。三道正题均未确认。
- **三道对照零告警。** a05 的告警运行从 12/30 降到 0/30。提名也从 96 次减到 23 次，46 条复验中 42 条未保持离开起点的距离。仍需区分抑制误报与整体灵敏度下降。[逐次回归](results/2026-12-31/dev-compact/compact/scores/discoveries.csv)

<a id="method"></a>
## 怎样改进候选生成

[compact](compact/generator.py) 以起点的相邻残基和空间接触构图，用图拉普拉斯矩阵的前八个非平移模式生成平滑位移。前两种模式主导四组随机方向，各配反向伙伴和小幅扰动，共 64 个。随后复用原局部距离修复。搜索程序只接收起点坐标。接触、刚体配准、提名、独立根及两次复验条件维持[原规则](../v4/PLAN.md#score)。

开发时用同一组六个种子检查五版原始池，选择后才跑完整回归。下表为 n05 的原始匹配和入选数，另外两道旧正题各版均为零。开发比较不并入正式分数。

| 版本 | 尝试 | 匹配 / 入选 |
|---|---|---:|
| [spectral](dev/spectral.csv) | 按柔性分配不同尺度的位移 | 1 / 0 |
| [balanced](dev/balanced.csv) | 平衡前两个模式 | 3 / 0 |
| [paired](dev/paired.csv) | 共享四组主方向 | 3 / 0 |
| [strata](dev/strata.csv) | 按组改变两模式的比例 | 2 / 0 |
| [compact](dev/compact.csv) | 减小组内扰动和幅度差异 | 2 / 1 |

<a id="cost"></a>
## 如何复核盲性和预算

[预案 697ed61f](https://github.com/Zerong-Sun/muscle/commit/697ed61f)先于开发。完整回归通过启用条件后，[冻结代码和对照 7435dac3](https://github.com/Zerong-Sun/muscle/commit/7435dac3)，核对 [v6 封存摘要](../v6/locks.json)，[仅发两份匿名起点](issued/public/)。两法[全部预测回执](results/2026-12-31/blind/receipts.json)在[提交 921ecaca](https://github.com/Zerong-Sun/muscle/commit/921ecaca)后才用于释放答案。原结构重读与[排重复核](results/2026-12-31/analysis/overlap.csv)通过。执行和评测同机，程序隔离，未作第三方认证。题号按批次区分，[公开清单](results/2026-12-31/analysis/exposed.csv)新增 v7_n01、v7_n02，共 51 题，仅作回归。

| 批次 | 次数 | 简化积分步 | CPU 核秒 | 墙钟秒 |
|---|---:|---:|---:|---:|
| [回归 compact](results/2026-12-31/dev-compact/compact/freeze.json) | 180 | 921,600 | 61.75 | 97.20 |
| [盲测 compact](results/2026-12-31/blind/compact/freeze.json) | 60 | 307,200 | 4.92 | 11.89 |
| [盲测 shear](results/2026-12-31/blind/shear/freeze.json) | 60 | 307,200 | 5.19 | 12.21 |

每次固定 5,120 步。CPU 为各次搜索加总，墙钟含编译，不含开发筛选、出题和离线复核。[等费用表](results/2026-12-31/analysis/budget.csv)中每次 0.2 CPU 核秒时盲测两法均已完成全部轮次，判断一致。正题均到预算终点仍未确认，无首次成功成本。搜索步不代表物理时间。

<a id="next"></a>
## 下一轮先检验局部运动和接触变化

[事后线性拟合](results/2026-12-31/analysis/span.csv)中，前两种模式加刚体项可解释旧 n05 位移平方和的 78.6%，对新正题仅 10.5%。扩到 16 种时新题为 75.0%。拟合使用已公开的 B，只用于定位表示能力，不能作为搜索表现。

建议采样组在两周内固定 64 个名额，比较局部环段、较高阶模式与现有方案。逐题记录进入半径、活动区、接触保持、提名和独立根，特别检查是否因减少提名而少报。A1 另备排重后的新正题与对照。新方法冻结后重新盲评，原有全链确认与零告警要求不变。

<a id="replay"></a>
## 如何从原始预测复核

首次判分已写出 compact 的全部主评分。双复验通过数为零时，[旧版附表导出器](../v1/frontier.py)读取不存在的第一行，[出现空表错误](results/2026-12-31/audit/first-export.txt)。[复算脚本](replay.py)在此情形仅写原表头。未调整评分器、预测或门槛，原主表与重新生成的 CSV 逐字节一致。[复核记录](results/2026-12-31/audit/replay.txt)

在本目录使用 Python 3.9.6、NumPy 1.26.2。最后的来源核对使用 Python 3.11、Biopython、NumPy 2.4.6 和 tmtools 0.3.0。无须密钥或重新预测。

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
w=$(mktemp -d)
/usr/bin/python3 -B replay.py
/usr/bin/python3 -B audit.py "$w/check"
python -B register.py "$w/check"
for f in "$w/check/"*.csv; do cmp "$f" "results/2026-12-31/analysis/$(basename "$f")"; done
```

[PLAN.md](PLAN.md) · [开发检查](probe.py) · [执行](run.py) · [冻结程序](holdout.py) · [protocol.json](protocol.json) · [判分后分析](audit.py) · [排重](register.py) · [原始题包](reserve/) · [全部输出](results/2026-12-31/)
