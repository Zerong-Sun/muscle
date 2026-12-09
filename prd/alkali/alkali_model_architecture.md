# 可实施架构规格：全长蛋白在给定碱暴露条件下的完整性与功能预测

版本：2026-12-07；根据用户最新说明，原始数据已经具备，集群有A100/H100/T4。本规格直接定义训练模块、张量、阶段和计算分工。以下维度是建议实现配置，非已有模型性能。主线先实现轻量独立端点v1；局部结构、FiLM、低秩共享和LoRA逐项开启，不同时加入。

已运行的 Mac 基线、结构消融和训练阶段以执行记录为准。冻结候选及其适用范围见模型卡。 [Mac 训练执行记录](mac_training_execution.md) · [冻结模型卡](mac_training_model_card.md)

项目同时评估物理完整性、化学完整性和功能保留。功能读数保持稳定时，局部化学损伤或原生装配变化仍可影响完整性评价。理性筛选可结合易损残基、邻位序列、结构可及性及碱暴露条件给出位点风险，作为候选排序的机制先验。位点风险与全分子完整性各自需要对应的实测证据。碱后酶残活是目前已有足够数据拟合冻结候选的功能端点。

## 1. 四级实现路线与训练对象

| 版本 | 核心输入/架构 | 实际更新的参数 | 目的 |
|---|---|---|---|
| B0强基线 | 工况；理化；冻结ESM全向量；Ridge/核 | 每端点几百至数千线性系数，超参折内选 | 建立强、便宜、可解释的比较基准 |
| v1独立端点 | 冻结ESM→固定池化/折内PCA64；理化32；暴露32；复测16→小头 | 每端点约1万量级，编码器全部冻结 | 首个生产原型，直接输出条件化分布 |
| v1b局部/条件交互 | v1基础上逐项增加全长多链DeepSet、位点支路、FiLM | 完整示例约0.3–0.5M/模型；稀疏端点仍可只用v1 | 检验组成相近但局部环境不同的蛋白 |
| v2有限共享 | 共用表征+秩2/4任务参数化；端点独立分布/噪声 | 数万至数十万；不增加基础PLM自由度 | 利用实测端点桥接，检验负迁移 |
| v3编码器适配 | 选优v1/v2+最后4层Q/V LoRA | rank4约81,920，rank8约163,840个LoRA参数，另加预测头 | 数据和冻结模型显示明确瓶颈后再适配 |

v1的多端点“独立”指除冻结预训练编码器和确定性特征外，监督拟合参数不共享；共享了同一个ESM并不等于已训练出多任务迁移。v2才引入受真实标签联合更新的共享参数。

## 2. 数据单位与张量约定

B=批内独立受测构建，C=每构建不同实际肽链数（例如IgG为H/L两种链，拷贝数各2），L=最长链的padding长度，M=某构建的所有有效残基位置总数，E=明确区分的实验端点数。

输入对象必须把序列身份与观测分开：

- `construct_id -> chains[{sequence, chain_role, copy_number, termini, modifications}]`。
- `observation_id -> construct_id, exposure, recovery, assay, endpoint, value/interval, denominator, study, batch`。
- 同一构建多工况复用序列/结构缓存；在一个batch采样多个观测时，按构建与实验单元权重控制重复。

ESM-2 650M官方配置为33层、1280维隐藏表示；150M为640维，35M为480维。已从官方模型配置和官方仓库核验。

| 张量 | 形状 | 内容 |
|---|---|---|
| `H` | `[B,C,L,1280]` | 冻结ESM逐残基表示，无BOS/EOS/PAD |
| `residue_mask` | `[B,C,L]` | 真实有效残基位置 |
| `chain_copy` | `[B,C]` | 正整数计量数，padding为0 |
| `chain_role` | `[B,C]` | H/L、受体链、辅助链、单链、未知等语义角色 |
| `S, S_mask` | 各`[B,C,L,16]` | 16项可用结构描述符及逐项已知标记 |
| `phi` | `[B,32]` | 整构建理化基线特征 |
| `x_exp` | `[B,40]` | 暴露数值、缺失标记及类别嵌入 |
| `x_assay` | `[B,28]` | 复测/恢复数值、缺失标记及类别嵌入 |
| `y, observed_mask` | 各`[B,E]` | 不齐全端点及其真实观测掩码；原表实际按长表存 |

模型里`B`可落实为唯一构建批、观测用index选取其表征。不能为了张量方整，将未知标签填0后参与损失。

## 3. 全长、长链和多链编码

### 3.1 单链与长链

ESM一次只编码一条实际连续肽链。不要直接用任意连接符拼接重轻链，让其产生不存在的序列邻接关系。真实共价融合体保留linker并作为连续链。

短链一次编码。长链的稳妥起始方案是1022 aa窗口、256 aa重叠，末窗向右对齐链末端；每个位置用各窗口内的加权平均合并，中心权重高、窗边低；首尾的真实链端不应被错误标成截断端。所有位置必须被覆盖。记录原始长度、窗口起止、权重和覆盖率。

注意：官方HF配置中的`max_position_embeddings=1026`不是“任意长蛋白都可靠”的证据，也不能机械等同可用残基数。窗口1022是本项目保守实现选择，最终以实际tokenizer/BOS/EOS和本地checkpoint接口做长度检查。ESM-2使用rotary positional embedding；本项目仍不依赖未验证的长长度外推。

窗口方法保留全序列覆盖，但跨窗口远程相互作用没有被原编码器完整看见。v1明确记录这一限制。后续若长链样本足够，可把窗口表示送入2层、4头、128维的窗口聚合Transformer，再与固定加权池化比较；不可只为“全长”名义对全部短链增加模块。

### 3.2 多链和计量

每种相同链只编码一次，拷贝数单独给出。IgG H/L不同角色不互换，等价H链交换则预测不变。使用按链的DeepSet聚合，无任意链序列顺序embedding。保留完整H/L链的改造、标签和剪切状态；未知糖型/末端作为元数据缺失，不用参考序列假装已证实。

若有结构，提取链间接触/界面描述符；仅有逐链ESM并不能看到真实装配几何。结构缺失时仍能跑sequence-only路径。

## 4. 两种可执行序列架构

### 4.1 v1：先上线的轻量独立头

固定计算：每链mean pooling，再按`copy_number × chain_length`加权，得整构建`g_raw:[B,1280]`。对同源面板额外比较parent差值表示，但部署时不得要求不存在的实测亲本。

折内PCA：`g_raw -> g64:[B,min(64,n_train−1)]`；维度不足用实际维度建层，不对少量训练集伪造64个PC。平行强基线直接用1280维Ridge，不PCA。

`phi32` 是建议的输入宽度。已运行的 M2 理化基线使用链长度、链角色和计量、20 种氨基酸比例、组成派生量及 10 种局部二肽频率。其电荷代理由带电残基组成计算。实际 pH 电荷曲线和全 400 种二肽属于后续消融项。 [理化基线实现](../../datasets/alkaliprotein/mac_training_baselines.py)

暴露编码32、复测编码16后：

`[g64, phi32, c_exp32, c_assay16] = 144维 -> Linear(144,32) -> GELU -> Dropout(0.1) -> Linear(32,2)`。

最后2维是端点变换尺度的均值与未约束尺度参数，尺度经softplus+epsilon。每个端点独立拟合这套头。缺少足够数据时方差先用端点全局标量而非逐样本heteroscedastic头。

v1不需要结构图网络，不需要LoRA，不需要latent mixup；这些是后续受控比较项。

### 4.2 v1b：全局与位点两支路（只有增益证据后启用）

**全局支路**：

1. 每链mean/max分别1280，链角色embedding8，log链长1和log计量数1，拼为2570。
2. `2570 -> 64 -> 64`，GELU，得到`G_chain:[B,C,64]`。
3. 计算计量加权mean64、chain max64、计量加权sum64，加4个装配元数据（总残基数、总链数、不同链数、已知重复域数）及对应4个missing indicator，为200维。重复域数没有注释时其数值填训练折中心，missing为1。
4. `200 ->128`得到`g:[B,128]`。元数据的尺度与缺失填补仅在训练折拟合。

**位点支路**：

1. 冻结ESM位点`1280 ->64`。
2. 结构向量16及mask16、链角色8、相对位置与端点位置编码2，与64维拼成106维。
3. `106 ->64 ->64`得到`P:[B,C,L,64]`。结构16项可固定为relative SASA、helix、strand、coil、contact density、pLDDT、mean PAE、disorder、disulfide flag、interface flag、Hbond count、salt-bridge degree、buried unsatisfied polar count、pKa shift、ensemble flexibility、structure coverage。不适用或未测需mask，模型不能把“无结构”解释成“pKa=0”。预测SASA/pKa要保留方法和版本。
4. 条件注意力：`q=Linear(c_exp32,64)`；`score_i=qᵀP_i/sqrt(64)+log(copy_number_i)`；mask后softmax；得到`attention_pool64`。
5. 同时取有效残基计量加权mean64与max64；拼192后`192 ->64`，得到`p:[B,64]`。

最终`[g128,p64,phi32,c_exp32]=256 ->128`为暴露后的候选表示；再接复测16形成144维，进入`144 ->32 -> endpoint parameters`。

这一路线约0.3–0.5M可训练参数（精确值由实际cat词表、mask、共享选项生成）；必须报告实际`sum(p.numel() for p in model.parameters() if p.requires_grad)`。不要只强调ESM冻结而忽略几十万新增监督参数对小端点仍可能过拟合。

## 5. 暴露和复测条件严格分离

### 5.1 暴露encoder：40→32→32

12项连续量，各配1个missing indicator，共24维；4个类别各4维embedding，共16维。合计40。

连续量建议为：报告pH、NaOH浓度变换、中心化1/T_K、log1p处理时间、离子强度、log蛋白浓度、log缓冲浓度、log循环数、log每周期接触时间、log累计接触时间、固定化负载、柱停留时间。

其中时间和循环变量有确定性冗余；普通回归应做正则/删列对照，动力学模型必须把实际时钟单独取出。缺失不填生理默认值。NaOH的stock/final状态保留；不以`pH=14+logC`替代原始条件。

4类建议为缓冲体系、溶液/固定化/裂解液、载体类型、添加剂/辅因子类别。不要将研究ID或供应商ID作为可记忆的输入embedding。可另设零均值研究随机效应，只在有数据的训练研究拟合，新来源积分掉。

### 5.2 恢复/复测encoder：28→16→16

8项数值+8项missing=16，加3类×4维embedding=12，合计28。

8项：复测pH、复测温度、从中和到读数的等待时间、底物浓度、结合对象浓度、稀释倍数、测定反应时间、复测离子强度。3类：读数方法、分母/归一化类型、中和/复性缓冲类型。

严格sequence+condition模式不输入y_pre；额外已知碱前活性模式作为单独实验，给独立字段/模型报告，避免用原始能力信息换取性能后宣称纯序列预测。

### 5.3 FiLM是候选归纳偏置，不是保证更好

concat+MLP具有学习交互的能力；FiLM的好处是用低成本显式表达“同一序列特征在不同pH/温度下影响不同”。例如Asn相关特征的有效权重随条件改变，而不是输出上加一个统一pH偏移。

可比较3项：加性`f(seq)+g(condition)`；concat-MLP；FiLM。

`g'=(1+0.1*tanh(gamma(c_exp)))*LayerNorm(g)+0.1*tanh(beta(c_exp))`。

global分别生成128维scale和shift；site生成64维scale和shift。gamma/beta末层零初始化，使第一步等于未调制的序列表征。复测条件不送入损伤/风险的FiLM，只送观察头；否则模型可能把“换了读数pH”解释成“改变了此前已发生的损伤”。

同一输入容量、同一调参预算比较concat与FiLM；如果同研究上升而新家族下降，删除FiLM。其思想源自FiLM论文，不能单独声称新方法。

## 6. 独立v1→低秩共享v2

v2保留每端点独立的链接函数和测量噪声。共同表示`h:[B,d]`，d建议64或128，任务权重矩阵`W:[E,d]`用`W=U Vᵀ`，其中`U:[E,r]`、`V:[d,r]`、r=2或4；预测变换尺度均值`mu=h V Uᵀ+b`。

可选加入独立残差`W_res:[E,d]`，强L2收缩。若使用该版本，报告它恢复了多少独立自由度；U/V不是唯一可识别分解，不能把某一列直接命名为“化学机理”。端点变换尺度按训练折标准化，训练后还原原单位。

每端点方差先用标量，数据充分后再做独立小方差头。共享只在真正观察到的标签上更新。先按研究、再按构建、再按端点归一loss，避免大面板支配共享层。

v2启动条件：已有同构建/同批样品的实测端点桥接，或开发折明确显示可迁移的任务相关性。对照为同一编码器容量的独立头；关键消融为真实辅助标签、来源内置换辅助标签、完全不共享。若真实标签与置换标签收益相同，应怀疑仅正则化或来源代理；不能解释成学到端点生物联系。

## 7. 按端点选择分布，不统一一个MSE

| 端点 | 建议第一版观测分布 | 注意点 |
|---|---|---|
| 严格位于(0,1)的分子比例/组分率 | Beta(mu,precision)，或logit-normal | 真实0/1用zero/one inflation或检测界限删失；不要随意clip |
| 相对残活/荧光/SPR响应比，可>1 | lognormal（严格正）或原尺度Student-t/Gaussian | 若有0/检测下限，用删失；若校正后可负，用原尺度robust分布 |
| EC50_post/EC50_pre、KD倍数变化 | 对数尺度Gaussian/Student-t | 方向与保留率相反；EC50不是活性分子比例 |
| 速率k、t_half、绝对浓度/容量 | lognormal/Gamma视拟合检验选择 | 只在目标严格正时；单位固定，0为检测限应删失 |
| 百分点变化、校正后可正可负差值 | Gaussian/Student-t | 不强制0–1 |
| 峰/位点多种组分和为1 | 多项logistic-normal/Dirichlet（有成分闭合实测时） | 化学、物理、功能三个维度本身不构成和为1的组成 |
| 已知区间[L,U]或单侧阈值 | 使用同一分布CDF的区间/尾概率 | 与point loss共享同一预测分布，不把区间中点当真值 |
| 同协议同工况明确排序 | logistic pairwise/Bradley–Terry辅助损失 | 多对共享原读数，按面板总权重归一，不能当独立n |

区间loss稳定实现：`−logdiffexp(logcdf(U),logcdf(L))`；右删失使用`logsf(L)`，避免数值取消。Student-t/CDF路径可在FP32/FP64算，PLM编码可混合精度。不同似然的数值不能未经尺度/任务权重处理直接相加。

初始总损失：`L = L_real + lambda_rank L_rank + lambda_aux L_aux + lambda_reg ||theta||²`；lambda_rank网格0/0.1/0.3，lambda_aux先0，单一辅助源分别0.05/0.1。每条原始实验衍生多条rank/mixup视图不改变该实验总权重。

## 8. 位点→整蛋白不能独立相乘

位点层可在有MS真实位点标签时预测损伤概率p_i或占有率。`E[受损位点数]=sum_i p_i`不需要独立性；但“整蛋白完全未受损概率=product_i(1−p_i)”需要位点独立，蛋白解折叠、共同pH和相关位点反应常破坏该假设。

默认用attention/mean/max、结构环境和构建级监督训练whole-protein头，位点概率只是辅助解释。只有明确假定独立竞争风险并经过外验时才使用风险求和；不能把可解释聚合公式直接当真实机制。缺少MS时位点注意力不等于位点损伤概率。

## 9. 动力学与恢复层：逐级可识别

### 9.1 起始动力学

对确实描述不可逆损伤的latent quantity：`H=k(x,c_without_time)*t`，k=softplus(rate_head)，`S=exp(−H)`。不把logt送入rate_head，否则“一阶模型”名义下其实偷偷学习任意时间形状。若循环中条件变化，按阶段累加`H=sum_j k(x,c_j)*delta_t_j`，仅在无记忆的一阶假设下成立；逐周期恢复/吸附历史可能破坏等效累计时间，需独立验证。

同蛋白真实多时点曲线支持后，再升级Weibull或非负单调样条。温度项可比较`log k=a(x,pH)+E_a/R*(1/T_ref−1/T)`；Ea仅在同蛋白、多温度、多时间资料支持时估计，不从单一温度训练中虚构。

### 9.2 为什么恢复层需要额外测量

暴露造成的状态变化与中和后可逆恢复分开。在一个仅作说明的二因子模型`y=s(t)*r(t_recovery)`中，如果只测一次最终读数，s与r只以乘积出现，任意多种分解都一样拟合；加入两个网络不会使它们可识别。真实蛋白中化学改变的分子仍可能有活性，因此此乘积不是通用物理公式。

第一版只预测“明确恢复/复测协议下的可观测残余读数”。有同样品LC–MS、SEC/绝对回收和不同恢复时间的功能测量后，再建立受约束状态模型。损伤和恢复子网的信息输入、输出锚点、参数先验需显式登记；恢复时间依赖若无实测，禁止预测“24h恢复后会回升”。

## 10. 训练参数、消融顺序和算力

### 10.1 每阶段训练配置

| 阶段 | 推荐配置 | 必做消融 |
|---|---|---|
| B0/冻结表示 | Ridge alpha 1e−4…1e4；核ridge/GP按小网格；训练折拟合scaler/PCA | condition-only、理化、ESM35M/150M/650M、全向量vsPCA |
| v1 | AdamW；head lr3e−4，候选1e−4/1e−3；weight_decay0.01；≤200epochs；patience20；3seeds | 线性vs32隐藏元；同方差vs异方差；concatvs加性 |
| v1b | lr1e−4/3e−4；dropout0.1/0.2；struct modality dropout0/0.1 | global only→加site→加结构→FiLM；每次只增1模块 |
| v2 | r2/4；task loss研究/构建等权；端点独立噪声 | 独立头vs低秩；辅助标签置换；最差家族风险 |
| v3 | ESM最后4层Q/V LoRA；r4/8，alpha=2r，dropout0.05；lrLoRA1e−5/3e−5，lrhead1e−4；warmup5%；最多30epochs；patience5 | 冻结同架构、LoRA同预算；不可用测试结果决定rank/epoch |

Batch先按研究/家族采样、再选构建和条件；有效batch目标16–64个构建，长链用token budget与梯度累积。对于只有少数来源的端点，可full-batch优化或解析岭，没必要硬凑大batch。早停依据内层研究宏平均NLL/MAE，主指标事先锁定。

LoRA最后4层Q/V的参数量计算：每个1280×1280投影的LoRA为`2*1280*r`，两投影×四层，因此r8为163,840，r4为81,920；这是计算值，不含bias/其他可训练层。不要打开所有layernorm/bias后仍报告这个数字。

### 10.2 A100/H100/T4分工

- **CPU**：QC、组划分、统计bootstrap、Ridge/核、PCA、报表、稀疏任务模型。
- **T4**：35M/150M冻结embedding、缓存后的小头、多折多种子任务阵列；650M短链也可试用，小batch。用FP16或FP32，数值敏感loss为FP32。
- **A100**：主力650M全长/逐位点缓存，LoRA，AF3/Boltz批量结构；支持BF16，先单卡测真实显存。
- **H100**：最长链/多链结构、大批650M缓存或所选LoRA配置；用于能吃满卡的任务，不用来等待小样本Ridge。BF16基准即可，不为性能未经验证地切FP8。

A100存在40/80GB版本，H100也有不同显存/互联配置；任务按nvidia-smi实际资源分桶。结构和语言模型分开调度，若集群使用Slurm，可用array分发独立fold/seed/model；否则使用现有调度器的等价批任务，当前规模通常不需DDP/FSDP。以卡的真实吞吐和显存决定microbatch，不能只按总token忽略attention对最长长度的平方成本。

缓存预算示例：10,000条、平均300aa、650M逐位点FP16表示为`10000*300*1280*2 ≈7.68GB`，单个mean向量约25.6MB，mean+max约51.2MB，不含元数据/压缩。只冻结时可全局缓存“纯序列产生的表示”；PCA和监督投影必须各训练折拟合。LoRA之后必须重新编码，cache key包含fold及权重hash，不能重复使用冻结embedding冒充微调。

计划只预留固定试跑预算：每类卡按短/中/长、单/多链20–30个例子量tokens/s、maxVRAM、失败率；之后总耗时用实际长度分布与任务数估算。GPU齐全意味着能做强对照，不意味着该立即训练15B模型。

## 11. 最小伪代码（展示信息流，非可运行工程）

```python
# Within each outer split: preprocessing, tuning, early stop and calibration
# use development groups only. Frozen per-sequence H may be cached globally.
H, mask = encode_complete_chains_or_windows(chains, frozen_esm)
global_z = construct_pool(H, mask, role, copies)  # fixed v1 or DeepSet v1b
exp_z = exposure_encoder(exposure, exp_missing) # 32
assay_z = assay_encoder(recovery_assay, missing) # 16
if use_local:
    local_z = site_pool(H, structure, structure_mask, exp_z, copies) # 64
if use_film:
    global_z = film(global_z, exp_z)             # no assay input here
z = fuse(global_z, optional_local_z, physchem, exp_z)
for endpoint in available_heads:
    params = heads[endpoint](concat(z, assay_z))
    loss[endpoint] = point_or_censored_nll(params, raw_measurements)
loss = study_construct_task_balanced_reduce(loss, observed_mask)
loss += within_panel_ranking_loss(...)  # no extra independent sample count
```

若用一阶风险模型，`exposure_encoder`的rate路径移除time，显式`H=softplus(k_head(z))*t`；普通direct头则可使用time。不要把两种路径无区别混用。

## 12. 前瞻面板必须将开发家族与盲测家族分开

此前“12构建、6家族”的桥接示例若全部纳入训练，就只能证明桥接和已见家族工况泛化，不能再称对这6家族的zero-shot外验。

可实施分两组：

- **开发桥接组D**：12构建、6个开发家族，用于拟合曲线、观察层、选择超参和主动选点策略。其所有派生变体、同源组件和对应来源均标开发。
- **独立盲测组T**：另外至少3个家族（示例每家族2个独立亲本），在任何本项目辅助监督、LoRA、调参和主动学习前排除其家族/组件；训练冻结后提交带hash的预测，再测量。家族数量是项目预算示例，需按预期效应和测量方差做功效模拟。

如果首轮总预算只能12构建6家族，可以先预定4家族开发、2家族严格盲测；但盲测组太少，只作探索，不能再回收其结果调参后保留“盲测”名称。若使用测试家族少量已知标签校准，另列few-shot adaptation轨道，其剩余测试读数不能与zero-shot结果合并。

为避免研究source留出与family留出互相替代，最终分开报告：(a)新研究、已见家族；(b)新家族、匹配协议；(c)新家族+新协议。冻结预训练PLM可能历史见过某天然序列不等同见过耐碱标签，但论文须披露预训练污染审计边界，不能宣称完全未见序列。

## 13. 本规格使用的官方/原始来源

- ESM官方表： https://github.com/facebookresearch/esm （当前重定向至Biohub/esm-archive）；明确650M=1280，150M=640，35M=480。
- ESM2-650M官方配置： https://huggingface.co/facebook/esm2_t33_650M_UR50D/blob/main/config.json （当前重定向至biohub）；hidden_size1280、33层、20heads、rotary、max_position_embeddings1026。
- FiLM原论文： https://aaai.org/papers/11671-film-visual-reasoning-with-a-general-conditioning-layer/ ；arXiv https://arxiv.org/abs/1709.07871 。
- NVIDIA T4官方： https://www.nvidia.com/en-sg/data-center/tesla-t4/ 。
- NVIDIA A100官方： https://www.nvidia.com/en-us/data-center/a100/ ，架构 https://developer.nvidia.com/blog/nvidia-ampere-architecture-in-depth/ 。
- NVIDIA H100官方： https://www.nvidia.com/en-au/data-center/h100/ 。

维度、LoRA参数量和缓存字节为本规格的实现选择/直接算术，性能与门控需真实训练评估。
