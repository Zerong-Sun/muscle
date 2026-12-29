# 1kwgA03 短时换水复验｜12 对分支均留在原侧，核心判定受朝向影响

2026 年 12 月 29 日。取原有三条留出副本的首次确认帧，在 320 K 和 348 K 分侧重新加水，各启动两条短轨。**12 对分支在所有保存帧上均留在原侧。** 观察只有 1 ps，水环境仍在调整。结果只支持所选起点的局部可行性，无法确认纳秒级稳态或原协议下的寿命。

[取样与判定](#sample) · [分组结果](#outcome) · [水与数值误差](#water) · [运行与成本](#run) · [来源](#refs)

<a id="sample"></a>
## 起点与分支怎样配对

每个温度的 2、3、4 号副本各贡献负侧、正侧两个起点。取[原始访问](../../v1/results/2026-12-29/03-md/events.csv)中该侧第一次满足连续三帧要求的确认帧。12 个起点都在原侧核心，逐帧重算与原投影的最大差为 0.01275 以内，未替换起点。[起点表与原子顺序](inputs/starts.json) · [原子坐标，Å](inputs/starts.npz)

按[事先写下的方案](plan.json)，每条分支对蛋白作随机刚体旋转，重新溶剂化，采用不同速度与恒温器种子。OpenMM 8.6.1，CPU 每任务两线程，Amber ff14SB 和显式 TIP3P，立方周期盒边缘留 1 nm 并中和电荷。用粒子网格 Ewald 法计算静电，实空间截断 0.9 nm。含氢键长约束，LangevinMiddle 步长 2 fs、摩擦系数 1 ps⁻¹。能量最小化后先运行 100 步，再观察 500 步，无额外构象偏置。该力场与 mdCATH 不同。

每条分支保留最小化后、观察起点和其后每隔 0.1 ps 的十帧，共 12 帧。沿用原模型，将投影乘起点一侧的符号。每个保存帧均大于 0.10 才算全程同侧，末帧至少 0.60 才算回到或仍在核心。任一分支曾越界，该起点就不能计入全程同侧。不推断两次保存之间的运动。

<a id="outcome"></a>
## 哪些起点保持在原侧

按[三条母副本分组](results/2026-12-29/B1-PHY-review/conditions.csv)。括号为把同一温度、同一侧的三个起点视为独立二项试验时，Clopper–Pearson 95% 参考区间。共享平衡起点与事先筛选会限制外推，不能把两侧、两个温度或同一起点的两分支合并来缩窄区间。

| 温度 | 起点侧 | 两支全程同侧 | 两支末帧在核心，原朝向 |
|---|---|---|---|
| 320 K | 负 | 3/3（29.2%–100%） | 3/3 |
| 320 K | 正 | 3/3（29.2%–100%） | 2/3 |
| 348 K | 负 | 3/3（29.2%–100%） | 3/3 |
| 348 K | 正 | 3/3（29.2%–100%） | 2/3 |

[24 条轨迹](results/2026-12-29/B1-PHY-review/arms.csv)都未观察到越过退出阈值，最小余量 0.129。观察结束仍在原侧，退出时刻未知，均按右删失记录。原朝向的 02 和 23 号分支末帧落在核心外，涉及不同温度的两个起点。[12 对逐项判定](results/2026-12-29/B1-PHY-review/paired.csv) · [288 帧投影和势能](results/2026-12-29/B1-PHY-review/frames.csv)

<a id="water"></a>
## 水环境与数值精度怎样影响解读

[原始短轨](results/2026-12-29/B1-PHY-01/)保存观察首末两帧水氧与盒向量。按周期最短距离计算，距任一蛋白重原子不超过 0.35 nm 的水分子每个只计一次。首帧为 36–57 个，末帧为 93–128 个，每条净增 45–87 个。两个时间点无法估计水的停留时间，水与初速也没有单独拆分。

[旋转复查](rotation/README.md)中，8 个刚体朝向都保留 12 对全程同侧。第 5 个方向下，348 K 的 15 号分支末帧由 0.600830 降至 0.589198，双核心从 10 对减至 9 对。沿用原来的溶剂可及表面积，翻转消失。临界核心判断应保留这个误差。

<a id="run"></a>
## 运行记录、成本和复算

[24 条分支逐次计时](results/2026-12-29/B1-PHY-review/costs.csv)合计墙钟 1,118.480 秒、984.558 CPU 核秒。并行执行有重叠，合计值不能当作总等待时长。选点和评分另用 0.364 和 1.672 CPU 核秒，[旋转](rotation/results/2026-12-29/01/audit.json)用 24.765 CPU 核秒。新增 GPU 为 0 小时，货币单价未知。[输入、程序与输出散列](results/2026-12-29/B1-PHY-review/audit.json)

最初启动 0–23 号串行任务，后将 8–15 和 16–23 分开运行。原任务写完 07 后在 08 触发防覆盖退出。核验 24 个不同种子、24 份完整坐标与成功日志，无覆盖或补选。初版评分脚本修正变量名后重新评分，五张 CSV 完全一致。重新积分会受平台和浮点细节影响，归档坐标用于精确回放。

从仓库根目录执行。前两条 Python 命令只重打分和运行单测。最后两条会重新执行 24 次模拟并给新结果打分。重建起点另见[总复算命令](../RECORD.md#replay)。

```sh
d=molecular_dynamics/database/frontier/b1/v2/physical
w=$(mktemp -d)
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD/outputs/properties/v35/xtc-env"
python -B "$d/score.py" "$d/results/2026-12-29/B1-PHY-01" "$w/review"
python -B "$d/test_score.py"
PYTHONPATH="" OPENMM_CPU_THREADS=2 outputs/dynamic/c5/env/bin/python -B "$d/shoot.py" "$w/runs" 0 24
python -B "$d/score.py" "$w/runs" "$w/new-review"
```

<a id="refs"></a>
## 原件与程序

[mdCATH 来源](../../../sampling/source.csv) · [原模型](../../v1/results/2026-12-29/03-md/states.json) · [1kwgA03.pdb](../../../internal/data/1kwgA03.pdb) · [1kwgA03.bonds](../../../internal/data/1kwgA03.bonds) · [system_md.py](../../../internal/system_md.py) · [starts.py](starts.py) · [shoot.py](shoot.py) · [score.py](score.py) · [test_score.py](test_score.py)
