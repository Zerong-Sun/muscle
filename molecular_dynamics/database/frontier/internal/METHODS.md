# 如何复核内坐标生成、状态筛选和 GPU 校正

2026 年 12 月 29 日。实验从单个结构生成多组同时包含全部原子的构象，目标是重建接触占有率、柔性和紧致度。各状态独立重启，不能从输出帧顺序估计转变速率。[返回结果](README.md)

[输入与参考](#data) · [实验组](#arms) · [校正分配](#budget) · [成本和判据](#test) · [复现与来源](#replay)

<a id="data"></a>
## 两类参考分别回答什么问题

- **Villin N68H** 有 35 个残基。用 [warm.gro](../../../data/v1/warm.gro) 和 [topol.top](../../../data/v1/topol.top) 构建 8,867 原子显式水体系。沿用[原生单精度实现](../../../gpu/src/run.py)，PME 42×40×36，Verlet 步长 2 fs，初速 300 K。参考为两个不同初速的 1 ns 原生轨迹，各保留去掉起点后的 20 帧，先校验坐标摘要。[101 原件](../../../gpu/results/v1/ns_stock_101.frames.npz) · [202 原件](../../../gpu/results/v1/ns_stock_202.frames.npz)
- **新增五个结构域** 沿用[原有五个小体系](../sampling/source.csv)。[输入处理](sources.py)按 PDB 原子顺序读取封端和氢原子，PSF 提取蛋白内部全部键，保留二硫键。按[本机体系设置](system_md.py)使用 Amber ff14SB、OBC2 隐式溶剂、无截断、含氢键长约束、320 K LangevinMiddle、2 fs。初次投影和最多 30 次极小化迭代后，以 10 ps⁻¹ 摩擦系数预跑 200 步。由同一坐标独立赋速，摩擦系数改为 1 ps⁻¹，各跑 5,000 步，每 100 步存一次，共两条 10 ps 参考。此短窗只检验同模型初期响应，不能代表平衡分布。[预处理与参考](baseline.py) · [耗时](results/controls.csv)
- **外部长时对照** 对每个结构域取 mdCATH 320 K 五条轨迹各前 400 帧，按原始 PDB 定义初始接触。原始模拟用 CHARMM22*、显式水、20 ns 平衡及每 1 ns 存帧，见 [mdCATH 方法](https://arxiv.org/html/2407.14794v1)。本机短跑的预处理、力场、溶剂、时间窗均不同。只用来检测对该目标的覆盖，误差不能全部归因于生成器。不同时间窗分开统计。

<a id="arms"></a>
## 各组只改变哪些环节

所有分支使用种子 22001 和 22002，后者文件名加 `_b`。每个种子重新生成候选和初速。有多组比较的轮次中，第二个种子按相反组序执行。除对照和缩短版外，共生成 64 个候选，挑出 4 或 8 个起点，总计 800 步。[第一轮](batch.py) · [第二轮](refine.py) · [第三轮](collective.py) · [第四轮](surface.py)

| 标识 | 起点与分配 |
|---|---|
| plain | 从同一坐标赋四组不同初速，各 200 步，无生成筛选 |
| bridge | 仅三个含二硫键的结构域，限于切开后两侧分离的主链键，选四个起点，自适应分配 |
| fixed | 对二硫键作闭环处理，四个代表按最近簇大小赋权，每个 200 步 |
| adaptive | 与 fixed 有完全相同的起点和权重，按试跑分配步数 |
| eight | 同上，选八个代表，校正后每个仍存五帧，合计 40 帧 |
| moment | 四个等权代表，优先匹配候选池波动、中心和接触比例，自适应分配 |
| cover | 八个等权代表，增大遗漏接触的惩罚，自适应分配 |
| elastic | 四个代表，使用相关的主链扭转提案，再按 moment 筛选和分配 |
| cross | 八个起点，以接触阈值为目标生成协同转动，代价中惩罚遗漏状态，自适应分配 |
| tiny、fast、quick | 仅 Villin，依次对应 adaptive、moment、elastic，总步数降至 160 |

**生成。** [内坐标生成器](TORSIONS.md)在 φ 和 ψ 主链键上做相反方向的成对扰动，局部多轴转动抵消窗口外的一阶刚体运动。含二硫键时用[约束投影和非线性闭合](CLOSURE.md)，真实 MD 中始终保留共价键。闭合同时固定二硫键扭角，可能限制局部柔性。Villin 还按邻近主链位移平移整分子水和离子。起点均由单一结构生成，几何簇不保证对应独立的热力学状态。

**相关转动。** [elastic.py](elastic.py) 令 J 表示起点中小于 1 nm 且序号差至少 2 的 Cα 距离对主链角的导数，U 为二硫键约束零空间的正交基。在此空间构造精度矩阵 H = I / 0.20² + (JU)ᵀ(JU) / 0.055²，角度单位 rad，距离单位 nm。对 H 作 Cholesky 分解，用逆转置映射标准高斯向量，鼓励保持已有接触的协同运动。随后限制幅度、成对取反、校正闭环。这是提案分布，参数没有用参考轨迹拟合。

**尝试跨越接触阈值。** [crossing.py](crossing.py) 将序号差至少 4、初始距离 0.65 至 0.95 nm 的残基对随机分组。用上文的相关角度映射，在白化后的角度空间求代价小的一阶位移，把距离从阈值一侧推到另一侧 0.035 nm 处。每次把新方向投影到此前已选距离梯度的正交补，最多组合四个目标。然后限制角度、位移和闭环偏差。非线性、物理投影与后续校正都可能使接触回到原来的一侧。筛选按是否漏掉接触开合计罚，系数 1.5。新增组在查看前 96 次结果之后设计，未向生成器输入具体残基对或参考占有率。

**筛选。** [moment.py](moment.py)在额外压缩不超过 0.05 nm 的候选中求目标统计量。对代表集计算逐残基波动和平均坐标误差、硬接触和软接触比例误差，再惩罚代表中没出现的接触状态和碰撞。波动按候选标准差归一化，分母至少 0.02 nm。用五种初始化，逐个替换代表，至多八轮。moment 与 cover 的遗漏项系数分别为 0.35 和 6。两组的代表个数也不同，须与各自同数量对照比较。候选池的变化对计数覆盖所有序号差至少 4 的残基对，验收与主表的变化对数只计模板距离小于 0.95 nm 的对。两种统计不直接相除。

<a id="budget"></a>
## 怎样把校正步数分到每个起点

[校正代码](correct.py)调用[原有约束投影和能量修正](../generation/produce.py)。最多四档振幅，每档最多 20 次下坡迭代。投影重试、速度初始化和失败尝试全部计入准备时间。四起点每个先跑 40 步，八起点各 20 步，缩短版各 10 步。保存位置和速度，后续恢复同一状态，恒温器使用上下文中连续的随机数流。

若分层估计方差近似为 Σ wᵢ²vᵢ/nᵢ，等成本下最优步数正比于 wᵢ√vᵢ。这里的 vᵢ 只用一次试跑前后变化估计，取 0.25 加上软接触变化的均方除以 0.02²，并加上链端、链内均方位移的等权平均除以 (0.025 nm)²。先保证每个起点总步数至少为试跑的两倍，余量按以上比例和最大余数法分配，每块为半个试跑长度。每个起点在余下时间里均匀保存五帧，帧权为 wᵢ/5。步数多不会直接提高该起点的概率。此启发式分配不能消除初态偏差，也没有证明时间相关样本满足独立方差公式。[每状态记录](results/allocation.csv)

<a id="test"></a>
## 怎样计算成本和验收

[计时程序](launch.py)在新解释器外测量从启动到退出的墙钟。新增体系每次都加回一次共有准备 P，即使实际复用了准备文件。基线 P + min(T₁,T₂)，候选 P + T方法。Villin 从现成 warm.gro 开始，历史 [101](../../../gpu/results/v1/ns_stock_101.log) 和 [202](../../../gpu/results/v1/ns_stock_202.log) 的进程时间为 373.42 和 1,337.07 秒，选前者。历史流程每 250 步还有读回、哈希和日志成本。没有独占 GPU，跨时间的墙钟比不能用来判断小幅内核性能差异。

T方法涵盖输入、初始化、生成、筛选、投影、试跑、分配、后续积分、坐标读回、约束检查、全原子文件压缩和进程退出。[分项成本](results/costs.csv)中 other_s 为计时余项。输入为已有结构与键表，无训练。获取外部参考、独立对照、事后打分、诊断和制作展示包属于实验验证，未加到单次构象生成时间。两边均计各自实际输出成本，不把一条基线的两个重复相加。

[验收说明](ASSESS.md)定义初始接触、近邻新接触、逐位点均方根波动（RMSF）和回转半径四项。候选对各参考的平均误差要逐项不大于参考之间的平均互差，同时基线时间至少为方法用时的 100 倍。只有 xyz 是最终结果。raw、placed、pilot 分别为筛出、投影后和试跑后，表中时间仍为完整流程。后续轮次在同一开发集上探索，无独立盲测或统计非劣保证。

<a id="replay"></a>
## 复算及来源

使用 NumPy 和 SciPy，从本目录执行 `python verify.py` 即可回读归档、复核精度、成本和调权界限，无需 OpenMM 或网络。全流程重跑使用空目录，`GPU` 指向 OpenMM 8.6.1 与 NumPy 的 Python，`CPU` 指向带 SciPy 的 Python。原机 Apple M2 Pro，OpenCL 单精度，NumPy 2.5.5 用于 GPU 流程，1.24.3 与 SciPy 1.11.1 用于复核。按实际情况设置 GMX_INC 指向 GROMACS top。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export GMX_INC=/opt/homebrew/share/gromacs/top
unset OPENMM_PLUGIN_DIR
out=$(mktemp -d)
d="1ha8A00 1kloA01 1kwgA03 1e8rA00 1gcyA02"
"$GPU" launch.py data "$out/runs" $d
"$GPU" batch.py data "$out/runs" $d villin
"$GPU" refine.py data "$out/runs" villin $d
"$GPU" collective.py data "$out/runs" villin $d
"$GPU" surface.py data "$out/runs" villin $d
"$CPU" archive.py "$out/runs" "$out/report"
"$GPU" pools.py data "$out/runs" "$out/report"
"$GPU" export.py data "$out/report"
"$CPU" summarize.py data "$out/runs" "$out/report"
"$CPU" rollup.py "$out/report"
"$CPU" support.py data "$out/report"
"$CPU" transfer.py "$out/report"
"$CPU" joint.py "$out/report"
"$CPU" verify.py "$out/report"
```

以上为 POSIX sh 命令。实测按数据就绪顺序穿插执行不同域，先后顺序会影响共享 GPU 计时。[归档](archive.py) · [打分](summarize.py) · [汇总](rollup.py) · [重建提案](pools.py) · [合并诊断](support.py) · [逐阶段跟踪](transfer.py) · [联合界限](joint.py) · [读回测试](verify.py) · [导出](export.py)。

Mirarchi、Giorgino 与 De Fabritiis，[mdCATH 论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11643217/)，2024 年。[固定版原始数据](https://huggingface.co/datasets/compsciencelab/mdCATH/tree/5e3ed8aec62b689e01751db16275fdcdbc39e47f)采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。2026 年 12 月 29 日提取[蛋白坐标、成键索引和参考 Cα 数组](data/)，坐标数组从 Å 换算至 nm。可用带 h5py 的 Python 执行 `python sources.py 缓存目录 新输出目录`，按[原件 SHA-256](../sampling/source.csv)核对并与[接触位图](../sampling/observations.npz)交叉检查。
