# V13 延长复验｜腺苷酸激酶候选在 5 ps 末未维持闭合

2026 年 12 月 30 日，[V10 条件组](../v10/README.md)有一条路径的终点曾在 0.5 ps 内通过两次初速复核。延长窗口并重新赋速后，三个独立重复都在前 0.3 ps 满足闭合几何，**到 5 ps 时没有一个能连续三帧达标**。三条轨迹均从已经闭合的候选出发，这个结果反映保持能力。见[冻结预案](PROTOCOL.md)和[九条发射记录](results/2026-12-30/analysis/shots.csv)。

[变化](#change) · [费用](#cost) · [结构](#structure) · [复算](#verify) · [依据](#sources)

<a id="change"></a>
## 什么变化最明显

![无配体模拟中，条件组的闭合接触恢复率随时间下降](examples/contacts.svg)

图中三条线为三个新初速的均值。每个点代表一次观测，间隔 0.1 ps。单条路径每帧需恢复 27 对标志接触中的至少 11 对，且同时满足两个结构域的进度、偏差和骨架门槛。均值曲线仅用于说明趋势。[逐帧原表](results/2026-12-30/analysis/frames.csv)

| 末态初始条件 | 首 0.5 ps 平均恢复率 | 最后 1 ps 平均恢复率 | 最后 1 ps 至闭合晶体平均偏差 | 末三帧达标 |
|---|---:|---:|---:|---:|
| 直接从开放态出发 | 0.0% | 0.0% | 0.835 nm | 0/3 |
| 仅开放态生成，路径 2 | 35.8% | 16.4% | 0.278 nm | 0/3 |
| 给定 16 个结构域间距，路径 3 | 51.1% | 13.0% | 0.253 nm | 0/3 |

先对核心区刚性对齐，表中偏差为 214 个 Cα 的均方根距离。每组首窗含 3×5 帧，末窗含 3×10 帧。同一条轨迹内的帧有关联。条件组末窗两域投影进度均值仍为 0.862 与 0.764，但缺少足够的新接触。仅看整体位移容易把短时闭合高估为稳定结构。

[V6 物理系统](../v6/README.md)只有蛋白，没有闭合晶体中的配体。观察到接触减少不能单独区分配体缺失、入选几何缺陷、力场误差或短时热涨落。复验采用相同的最小化后起点，配以新速度和热浴随机流。选择过最有希望的样本，结果不可用于推断新蛋白成功率。

<a id="cost"></a>
## 这次复验花了多少秒

3 组共实际积分 22,500 步。每组成本包含其三次运行、共同准备和整批验收。加上[原有生成与筛选开销](../v10/README.md#cost)，得出从首轮到追加检验的累计成本。直接组从 V6 起算。原始测量见[分项判定](results/2026-12-30/analysis/decision.json)。

| 方法 | 原有成本，秒 | 本次追加，秒 | 累计，秒 |
|---|---:|---:|---:|
| 直接法 | 23.332 | 26.754 | 50.086 |
| 仅开放态 | 90.872 | 27.129 | 118.002 |
| 已知部分闭合信息 | 74.714 | 25.333 | 100.047 |

三组都没有交付持续合格的状态，因此无法给出等质量速度比。这里只记录已有批次中启动、传播、存盘与评分的花费，外部测晶体、开发与事后绘图未计入。

<a id="structure"></a>
## 可以导出哪些结构

- [adk-conditioned.pdb](examples/adk-conditioned.pdb) 含 3,341 原子和四个模型。依次为加氢后的开放初态、[V10 条件路径 3](../v10/results/2026-12-30/conditional-analysis/paths.csv) 第 5、11、16 步的各自校正末帧，取第一条发射。
- [1kwgA03-path1.pdb](examples/1kwgA03-path1.pdb) 含 799 原子和五个模型。取 [V9 合格几何路径 1](../v9/results/2026-12-30/V9/analysis/paths.csv) 的五个节点，各用第一次发射的末帧。

两个 PDB 的相邻模型来自独立的短程校正，不能用来估计物理速度或等待时间。坐标按 PDB 格式以 Å 表示，程序内的长度单位为 nm。[导出脚本](export.py)没有在节点之间补帧。

<a id="verify"></a>
## 如何复核或另做实验

在仓库根目录执行。离线复核只需要 Python、NumPy 和已提交的数组。

~~~sh
cpu="$PWD/.venv/bin/python"
md="$PWD/outputs/dynamic/c5/env/bin/python"
export PYTHONDONTWRITEBYTECODE=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd molecular_dynamics/database/frontier/b4_c1_c2/v13
"$cpu" -B test_hold.py
~~~

使用原生 OpenMM 8.6.1、OpenCL 单精度和 V6 的已备系统重做检验。以下命令继续使用上面的路径，写入新目录。

~~~sh
unset OPENMM_PLUGIN_DIR
"$md" -B hold.py --out results/repeat
"$md" -B audit.py --src results/repeat --dest results/repeat-analysis
~~~

<a id="sources"></a>
## 记录与输入

[hold.py](hold.py) · [audit.py](audit.py) · [test_hold.py](test_hold.py) · [原始时间与指纹](results/2026-12-30/hold/wall.json) · [每次运行](results/2026-12-30/hold/ledger.json) · [V6 开放坐标和闭合参照来源](../v6/input/sources.json) · [V10 结果](../v10/results/2026-12-30/) · [V9 节点](../v9/results/2026-12-30/V9/path1.npz)
