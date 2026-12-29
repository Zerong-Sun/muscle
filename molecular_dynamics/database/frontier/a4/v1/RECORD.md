# A4 v1 研究记录｜九个结构域如何分组、生成与独立复核

2026 年 12 月 29 日（北京时间），运行号 `run-01`。在固定起点、温度和生成帧数下，检查五种模型在陌生结构上的误差、自信程度与拒答。**四个外部域的接触误差相对近邻均无稳定改善，两个域需保留物理复核。** [结果解读](../README.md) · [审计清单](results/2026-12-29/run-01/audit.json)

[过程与分组](#history) · [模型](#methods) · [误差和复核](#review) · [预算](#cost) · [复算](#replay) · [独立复核](#acceptance) · [来源](#sources)

<a id="history"></a>
## 怎样把九个域和已有轨迹放到正确一侧

| 时间 | 核查与处理 | 结果 |
|---|---|---|
| 23 时 09–11 分 | 对照 A2 首批五域和 D1-E02 后四域的归档，抽取准备起点和连续参考。核对保存步长、协议、温度、数组及初速 | 26 条模拟，每条 50 帧，间隔 0.2 ps。提取为 float32，单位 nm。五条训练参考与 21 条评分参考分开保存 |
| 23 时 11–13 分 | 逐链获取 PDBe 的 UniProt 映射，核对首次发布日期。检查本机 ESM-2 权重指纹，单线程重算九域特征 | 九域共 476 个残基。原五域 83,200 个值与旧特征逐项一致。评分前固定[回放方案](protocol.md) |
| 23 时 13–17 分 | 计算 36 对 TM-align 比对并保留对应位点。合并关系图，先生成、再冻结名单、最后读取第二初速 | 20 对跨集合比对，最高 TM 分数 0.4014，最高无缺口一致率 18.18%。首轮预跑已保留全部 65 项预测 |
| 23 时 18–20 分 | 增加 A2 全表回读和完整连通组的配对差。首次投影读取列时 PyArrow 拒绝元组，改用列名列表后重跑 | 正式包与预跑权重、预测、分层得分、逐初速评分、复核表逐字节相同。八项故障注入均被拦截，公开评测 14 项测试通过 |

[分组代码](groups.py)先合并同 PDB、同 UniProt、同序列或截短、同 CATH 超家族的域。无缺口滑动对齐要求覆盖短链至少 80%，取最高一致率，达到 30% 也连边。三维比对按两条链的长度分别归一化，较大 TM 分数达到 0.50 就连边。取传递闭包，全组只能出现于同一侧。日期按 PDBe 的首次发布日，原五域全部在 2002 年年末前公开，后四域的公开日为 2003–2006 年。该日期来自已有样本构成，不能当作真正前瞻测试。未系统排查远缘同源、全蛋白的其他结构域或所有外部数据库。

[谱系审计](lineage.py)对 A2 的 5,128 个记录号核对母结构、父记录、序列摘要及运行归属。相同链的副本、衍生结构、温度和失败记录跟随母体，Villin 缺分类整组排除。同起点新初速是单列的已见结构测试，升温是四个外部域内的[配对清单](results/2026-12-29/run-01/conditions.csv)。跨集合连通、日期越界、缺分类或错用初速等问题直接停止，见[故障记录](results/2026-12-29/run-01/faults.csv)。

<a id="methods"></a>
## 五种模型接收哪些信息

[生成程序](models.py)只用 320 K 初速 21901 的五条训练轨迹。将每帧平移、旋转到准备起点，计算各位点相对本轨迹均值的均方根波动（RMSF）。没有任何离散状态拟合。几何和 ESM-2 两组在训练域内部算逐特征均值和标准差，标准化后再除以特征数的平方根。以 RMSF 的自然对数为目标做岭回归，惩罚为 10，截距为目标均值。未按测试得分调参。

| 方法 | 位移幅度 | 空间关联 |
|---|---|---|
| nearest | 取与起点 TM 分数最高的训练域。按结构比对转移逐位波动，缺口线性插值，链端沿用最近值 | 各位点独立 |
| geometry | 八个特征含距质心、距近端、端部指数衰减、四个距离下的邻居数和相邻两侧残基间距 | 各位点独立 |
| esm | ESM-2 第六层每位 320 维冻结向量，去掉首尾特殊符号。只拟合线性读出 | 各位点独立 |
| physics | 0.7 nm 内的 Cα 对构成高斯弹簧网络。固定弹簧系数 400 kJ/(mol·nm²)，无测试拟合 | 每个笛卡尔轴的协方差为接触图拉普拉斯矩阵的伪逆乘以 RT/400，去掉平移模态 |
| hybrid | 几何组预测逐位波动，保留弹簧网络的相关系数矩阵 | 物理网络的协方差平方根逐行归一化再缩放 |

除固定弹簧网络外，波动限制在 0.01–0.25 nm，再按温度相对 320 K 的平方根缩放，三轴均分方差。五组共享标准正态噪声、起点与八轮奇偶交替的相邻键长校正。固定种子 17、29、43 各生成 32 帧。输出是局部波动的简化模型，没有全原子能量筛查或真实动力学时钟。不能解释为新稳态发现、平衡占比或等待时间。

<a id="review"></a>
## 怎样避免把首轮打分当成复核

[训练与冻结](run.py)先保存[权重](results/2026-12-29/run-01/weights.json)、[每项的逐对概率、逐位波动和各随机种子的有效帧数](results/2026-12-29/run-01/predictions.json)与[冻结摘要](results/2026-12-29/run-01/freeze.json)，再打开评分包。预测和回放在同一程序内分阶段进行，未实施账户隔离。

[评分器](evaluate.py)用外部域初速 31901 和已见域初速 21902 生成[待复核名单](results/2026-12-29/run-01/screen.csv)，保存指纹后才取外部域 31902。除触发预警者外，其余外部域也逐一复核。若比较对象是已见域，保留该域 21902 作固定基准。预测本身不变，复核仅检验误差上升是否持续。两次模拟共享准备起点和力场。独立初速不代表独立制备或实验复验。

- 取 96 帧中指定残基对的接触频率 p。自信程度是 max(p, 1−p) 的逐对均值。`confidence_gap` 为其减去参考中预测多数类别的实际比例，平局判接触。正值表示过度自信。
- 逐项检查相邻 Cα 为 0.27–0.46 nm、非相邻至少 0.25 nm。96 帧中少于 87 帧有效，或可评分对不足三对时拒答。拒答计入所有尝试，对应最坏风险记 1。缺失条件不用于跨实验拼接。
- [分层统计](results/2026-12-29/run-01/strata.csv)以域等权，先平均同域的两条可用外部参考，再求域均值。[配对差值](results/2026-12-29/run-01/paired.csv)先在同域减结构近邻。每层按 n 个连通组有放回抽 n 组，穷举 nⁿ 种，组内所有域一起保留，取 2.5% 和 97.5% 分位。小样本区间只反映本批域的选择敏感性。没有对五法择优作显著性推断。

[逐域误差范围](results/2026-12-29/validation-01/ranges.csv)补列各外部域两条参考的最小值与最大值。接触误差按比例保存，逐位波动误差单位为 nm。已见域只有一条留出初速，区间留空。[核验脚本](validation/ranges.py)逐项核查 65 个均值和初速去重。代码与正式运行快照见提交 `9069e79`。

<a id="cost"></a>
## 实际消耗是多少

[历史模拟账](inputs/simulations.csv)的训练、已见域复核和外部参考分别为 162.881、163.901 和 154.200 秒，按记录各计一次。原两批程序的计时边界有差异，未重跑 GPU。此次[九域 ESM 编码](inputs/encoding.json)使用 3.869 秒墙钟、4.017 秒进程 CPU。[正式评测](results/2026-12-29/run-01/audit.json)用时 5.829 秒墙钟、1.739 秒进程 CPU，含分组、读表、拟合、采样和评分，不含前置检索、特征提取及启动。[逐项开销](results/2026-12-29/run-01/costs.csv)属于上述评测的一部分。预算锁定生成帧数，未匹配各方法的壁钟或采购费用。没有单价记录。

<a id="replay"></a>
## 如何在独立分支复核

从仓库根目录运行。使用 Python 3.11.5、NumPy 2.4.6、PyArrow 21.0.0。首条命令核验输入、脚本和归档，离线重算并比对数值。第二条写入新目录。程序拒绝覆盖已有归档。

```sh
m=molecular_dynamics.database.frontier.a4.v1
d=molecular_dynamics/database/frontier/a4/v1
.venv/bin/python -m "$m.run" "$d/results/2026-12-29/run-01" --verify
.venv/bin/python -m "$m.run" "$(mktemp -d)/replay"
.venv/bin/python "$d/validation/ranges.py" --check
.venv/bin/python -m pytest tests/test_dynamic_a4.py
```

以下是可选的上游重建。第一条需要完整 A2、D1-E02 工作区和 tmtools 0.3.0。第二条需要本机已有的精确权重快照和[编码环境](inputs/encoding.json)，各自的 Python 解释器可不同。发布分支已包含九域最小输入，无需这些依赖即可运行上面的核验。

```sh
tmp=$(mktemp -d)
python -m "$m.prepare" "$tmp/extract"
python -m "$m.embed" "$SNAPSHOT" "$tmp"
```

<a id="acceptance"></a>
## 把预测和两轮评分分开后，结论是否改变

**15 项预警仍全部重现。** 2026 年 12 月 29 日，评测端用提交 `d42dcfe` [分进程重放](validation/isolate.py)了 `7583e70` 的冻结结果。三个新进程各用单独的临时目录。预测端只收到拟合所用的 5 条轨迹、起点、特征和分组资料。核对预测指纹后，初筛端才收到 13 条参考。核对初筛名单后，复核端才收到另外 8 条。两轮分别产生 65 和 40 条分数，已见域仍固定原参考。分组、权重、预测、初筛、评分、复核六份文件的 SHA-256 全部吻合。[回执](results/2026-12-29/acceptance-01/isolation.json)记录各进程用时 1.291、0.113、0.121 秒，含进程启动，不含上游模拟。这里只隔离工作目录与输入文件，未设置操作系统账户隔离。

[双层配对重采样](validation/paired.py)保留连通组内的全部域，再对每个外部域有放回地抽取两条完整初速轨迹。所有方法和指标使用同一组抽样下标。截止日后四域和升温四域各有 65,536 种有序抽法，新家族与新拓扑各 64 种。已见五域只有一条留出初速，按四个连通组抽取，共 256 种。未按帧重复计数。[40 项误差差值](results/2026-12-29/acceptance-01/paired_velocity.csv)均与原表均值一致。

四个外部域在 320 K 下，混合组相对结构近邻的接触误差差值为 −0.91 个百分点。计入初速变动后，中央 95% 范围为 [−1.89, +0.13] 个百分点，四种替代方法的接触误差范围都跨零。每层有 4 种替代方法和 2 个指标，按 Bonferroni 校正取单侧 99.375% 经验分位，混合组接触误差上界为 +0.39 个百分点。若暂取最大容许退化 δ=0，没有一种方法在同一层内同时满足接触误差和逐位波动误差两项要求。这是小样本事后敏感性检查，无法保证总体置信区间覆盖率。

评测端还在本机重做了 [2,184 次密封结构比对](sealed/README.md#screen)并核对序列和公开日期，仍有 4/12 题需复核。密封原件与逐题身份留在本机。下列命令仅使用分支内的公开输入。[回归测试](../../../../../tests/test_dynamic_acceptance.py)另检查预测被修改时会在评分前停止，缺少配对参考时拒绝汇总。

```sh
d=molecular_dynamics/database/frontier/a4/v1
m=molecular_dynamics.database.frontier.a4.v1
r="$d/results/2026-12-29/acceptance-01"
.venv/bin/python -m "$m.validation.isolate" "$r/isolation.json" --verify
.venv/bin/python "$d/validation/paired.py" --check
.venv/bin/python -m pytest tests/test_dynamic_acceptance.py
```

<a id="sources"></a>
## 输入原件及来源

- [panel.csv](inputs/panel.csv)逐域列出发布日期及 PDBe、mdCATH 来源。[accessions.csv](inputs/accessions.csv)为 PDBe UniProt 按链映射及原回复指纹。[alignment.csv](inputs/alignment.csv)记录 [TM-align](https://pmc.ncbi.nlm.nih.gov/articles/PMC1084323/) 的对齐、两种长度归一化得分和所用版本。[阈值依据](https://pmc.ncbi.nlm.nih.gov/articles/PMC2913670/)
- [A2 records.parquet](../../a2/v1/results/2026-12-29/run-01/records.parquet) · [conformations.npz](../../internal/results/conformations.npz) · [D1-E02 归档路径及指纹](inputs/upstream.csv) · [mdCATH 版本](https://huggingface.co/datasets/compsciencelab/mdCATH/tree/5e3ed8aec62b689e01751db16275fdcdbc39e47f) · [Mirarchi 等，2024，作者预印本](https://arxiv.org/abs/2407.14794)及期刊版 DOI `10.1038/s41597-024-04140-z`。按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用 mdCATH 输入，提取域序列及 Cα，参考为本地模拟。
- [高斯网络原理](https://bahargroup.org/Faculty/bahar/publications/conformational_dynamics.html) · [ESM-2 训练库版本表](https://github.com/Biohub/esm-archive) · [权重版本元数据](https://huggingface.co/api/models/biohub/esm2_t6_8M_UR50D/revision/c731040fcd8d73dceaa04b0a8e6329b345b0f5df) · [预训练指纹](inputs/pretraining.json)
- [prepare.py](prepare.py) · [embed.py](embed.py) · [starts.npz](inputs/starts.npz) · [fit.npz](inputs/fit.npz) · [score.npz](inputs/score.npz) · [esm.npz](inputs/esm.npz) · [SHA256SUMS](inputs/SHA256SUMS) · [专项测试](../../../../../tests/test_dynamic_a4.py)
