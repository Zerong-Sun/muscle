# B3 分块铰链提案｜旧题 192 个入选骨架中 191 个达到开发目标

2026 年 12 月 29 日，23:39 冻结 [generator.py](generator.py)。只改变 64 个候选的生成方式，保留原有 6 个代表和 2 个探索的筛选方式。用 v1 三批公开起点 A 做静态开发回放。**入选骨架的几何达标数从 17/192 增至 191/192**。没有启动动力学、读取隐藏终态或测量独立再访。[逐题结果](results/2026-12-29/dev01/development.csv)

[方法](#method) · [结果边界](#limits) · [复算和来源](#sources)

<a id="method"></a>
## 怎样让不同区块协同运动

沿链分段，在各段选取跨段接触最少的位置，围绕该处相邻两条 Cα 虚拟键构造转动方向。按起点中 0.90 nm 内的非局部距离变化给各方向计算代价。抽取 64 组独立随机角度，优先用轻微改变原接触距离的组合。再对相邻一至三位的距离做几何修正，缓解局部碰撞，交给原选择器。每次只生成一个池，不重抽补缺。

开发时发现 x01 和 x04 有少数低约束关节吸收几乎所有形变，首版种子 31901 分别只有 3/64 和 15/64 个原始候选达标。随后按跨段接触数增加对集中位移的惩罚，并加强局部距离修正。冻结版同种子分别为 64/64 和 62/64。

<a id="limits"></a>
## 静态回放能说明什么

使用 12 个旧起点，各跑种子 31901、31902。要求通过[原筛查](../../v1/policy.py)，去除两端各三个点并刚体配准后，离 A 的均方根偏差为 0.16–0.25 nm，至少 3 对接触跨越缓冲带。原版和分块版各 1,536 个提案，分别有 176、1,529 个达标。冻结版入选后唯一未达标的是 x04 的第二个种子。最接近的同池两帧也相距 0.0811 nm。去重检查不能证明两条物理路径独立。

[生成阶段累计 CPU 核秒](results/2026-12-29/dev01/inputs.json)原版 0.122，分块版 1.208，未计共同构模、筛选、校正及复验。分块版增加了生成成本。开发目标直接参与了调参，成效需由新题与独立复核判断。

<a id="sources"></a>
## 如何复核版本与数据

从仓库根目录执行。程序核对[冻结摘要](LOCK.sha256)、形状、有限值、输入不变、种子复现、刚体变换、重复帧和结果表。回放仅使用 [panel](../../v1/panel/public/)、[replication](../../v1/replication/public/)、[midrange](../../v1/midrange/public/) 的 A 坐标及 [model.py](../../v1/model.py)、[policy.py](../../v1/policy.py)。

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/python3 -B molecular_dynamics/database/frontier/b3/v3/block/check.py
```

[check.py](check.py) · [generator.py](generator.py) · [development.csv](results/2026-12-29/dev01/development.csv) · [inputs.json](results/2026-12-29/dev01/inputs.json)
