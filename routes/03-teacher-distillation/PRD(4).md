# Route 03 PRD — Adaptive Heterogeneous Protein Foundation Model

> **历史长版研究稿：不是当前执行 PRD。请以同目录 [PRD.md](PRD.md) 和项目 [Route 03–10 路线图](../../prd/09-Route03至10创新项目路线图.md) 为准；其中 Route 00–02 依赖已取消。**

> 原路线：异构多教师能力蒸馏（Heterogeneous Teacher Distillation）  
> 升级定位：以异构教师蒸馏为底座，引入 **Competence Routing、Adaptive Compute、Adaptive Verification、Process Supervision**，构建一个能够在不同蛋白设计任务、不同空间区域和不同推理阶段动态分配知识与计算预算的统一模型。

## 0. 一句话结论

Route 03 不再只是“把多个 specialist 蒸馏进一个 generalist”，而是研究一个更一般的问题：**能否让统一蛋白模型同时学会“该相信哪个 teacher、哪里值得多算、什么时候值得调用更贵的 verifier、一个中间设计状态是否值得继续搜索”，从而在相同 GPU/实验预算下获得更高的设计成功率。**

这条路线的核心评价不应只看 sequence recovery、RMSD 或单项 benchmark，而应同时优化三个维度：**Capability × Compute × Experimental/Oracle Success**。最终希望形成一套类似 LLM post-training + test-time scaling、MoE/adaptive computation 和科学计算 multi-fidelity optimization 的蛋白质设计训练范式。

---

## 1. 研究问题

### 1.1 核心问题

一个容量充足的统一 student，能否在同一模型内保留 sequence design、geometry generation、folding/verification 和 property ranking 的主要能力，并通过动态知识路由和动态计算，在跨任务 Pareto 前沿上接近或超过单个 specialist？

进一步拆成四个方法学问题：

1. **Knowledge routing：** 不同 teacher 的 competence boundary 是否可以显式建模，而不是对所有样本做 uniform distillation？
2. **Compute routing：** 模型是否可以把更多算力集中在 ligand pocket、motif、interface、高不确定区域和困难 diffusion states，而不是均匀处理所有 residue/atom？
3. **Verification routing：** 是否可以只在“昂贵 oracle 很可能改变最终决策”时调用 RF3/AF3/MD/实验，从而显著减少 teacher/oracle cost？
4. **Process supervision：** 是否可以学习中间生成状态的成功概率，在 trajectory 尚未结束时提前终止坏设计并把计算预算转移给高潜力 trajectory？

### 1.2 核心假设

**H1：异构 teacher 的最优权重不是 sample-level 常数，而取决于 task、residue/atom、结构区域、chemistry 和 generation timestep。**

**H2：蛋白设计中的有效计算高度非均匀。功能位点、界面、几何约束区域和不确定区域应获得显著更多计算预算。**

**H3：昂贵 oracle 的边际信息增益高度稀疏，因此 adaptive escalation 可以在接近全量 oracle 质量的同时显著降低 verifier GPU-hours。**

**H4：中间 trajectory quality 是可预测的。Process critic 可以提前识别最终会失败的生成轨迹，提高 success/GPU-hour。**

**H5：这些机制组合后，模型优势主要体现为“单位计算预算的成功率”和 OOD/generalist 能力，而不一定是每个单任务都全面击败最强 specialist。**

---

## 2. 技术创新定位

Route 03 的创新不是简单复制其他领域模块，而是把已经被证明有效的通用计算原则映射到蛋白设计特有的空间、几何和多保真验证结构中。

| 技术创新 | 其他领域中对应思想 | 蛋白设计中的映射 | v0 优先级 |
|---|---|---|---|
| Competence-Routed Distillation | MoE、multi-teacher learning、expert routing | 按 task/residue/region/timestep 动态选择 teacher | P0 |
| Adaptive Protein Compute | Mixture-of-Depths、dynamic token pruning、adaptive mesh refinement | 对关键 residue/atom 使用高分辨率/深层计算 | P0 |
| Multi-Fidelity Oracle Routing | Bayesian optimization、multi-fidelity simulation、cascade systems | cheap critic → fold verifier → expensive simulation/experiment | P0 |
| Protein Process Supervision | process reward model、search/value model | 评估中间 diffusion/refinement 状态是否值得继续 | P0 |
| Few-Step Geometry Distillation | consistency/distillation in diffusion/flow models | 将几十步生成压缩到 2–8 步 | P1 |
| Adaptive Test-Time Compute | reasoning model test-time scaling | 困难任务多采样/搜索，简单任务快速退出 | P1 |
| Disagreement-Driven Curriculum | active learning、self-paced curriculum | 优先训练 student 不会且 teachers 有信息性分歧的样本 | P1 |
| Conditional Pareto Preference | DPO/RLHF、多目标优化 | 条件化优化 stability/binding/specificity/expression 等 | P1 |
| Retrieval-Augmented Design | RAG/external memory | homolog/motif/structure/fitness memory | v1 |
| Wet-lab Self-Improvement | active learning、RL from feedback | 实验结果持续转为 preference/reward 数据 | v1/v2 |

### 2.1 论文层面的核心 claim

第一篇方法论文建议只围绕四个 claim 展开：

1. **Distill not only what each teacher knows, but when each teacher should be trusted.**
2. **Allocate expensive protein-model computation spatially and temporally rather than uniformly.**
3. **Escalate to expensive verifiers only when their expected decision value exceeds their cost.**
4. **Use process-level supervision to stop low-potential structural generation before full rollout.**

这样可以把“工程集成十几个模型”转化为清晰、可证伪、可做消融的方法学问题。

---

## 3. v0 范围

v0 只覆盖四类核心能力：

- **structure-conditioned sequence design**；
- **motif/backbone/all-atom geometry generation**；
- **sequence-to-structure consistency / folding verification**；
- **candidate ranking / uncertainty / design difficulty estimation**。

v0 暂不加入：

- 自然语言 instruction following；
- 完整 function ontology；
- 大规模 MSA/retrieval；
- 大规模 token-level MoE；
- 在线 wet-lab RL；
- 大规模 MD/FEP 作为常规训练 oracle。

原因不是这些方向价值低，而是第一阶段必须先验证：**routing、adaptive compute、adaptive verification 和 process critic 是否存在稳定增益。**

---

## 4. Teacher Factory

### 4.1 Teacher 组合

按“能力与归纳偏置”选 teacher，而不是按模型名气选 teacher。建议至少包含：

- **geometry teacher：** RFD3 + 一个归纳偏置不同的 backbone/all-atom generator；
- **inverse folding teacher：** ProteinMPNN / LigandMPNN；
- **folding/critic teacher：** RF3 + 一个独立 holdout verifier；
- **sequence prior：** 许可证允许训练蒸馏的 sequence PLM；
- **property/reward teacher：** stability、solubility、interface、binding、aggregation 等可用 predictors；
- **preference teacher：** Route 01 的 multi-oracle preference graph；
- **experimental teacher：** v1 后加入真实 assay 数据。

每个 teacher 单独记录：许可证、输入输出类型、训练域、长度范围、是否支持 ligand/NA/PTM、可访问的中间 trajectory、推理成本、历史 calibration、已知 failure modes。

### 4.2 Teacher Capability Card

为每个 teacher 建立 capability metadata：

```text
TeacherCapability = {
    task_family,
    molecule_type,
    length_range,
    ligand_support,
    interface_support,
    atom_resolution,
    confidence_type,
    calibration_curve,
    inference_cost,
    known_failure_modes,
    license_status
}
```

这不是文档管理，而是 competence router 的显式先验。

### 4.3 Teacher 数据生成原则

不建议对所有样本无差别运行全部 teacher。Teacher Factory 应支持三种模式：

1. **Anchor set：** 小规模全 teacher 覆盖，用于估计 teacher competence、agreement、calibration 和路由 supervision。
2. **Adaptive query set：** 根据 student uncertainty 和 teacher disagreement 动态决定需要调用哪些 teacher。
3. **Holdout oracle set：** 仅供评估/校准，绝不能参与路由器训练，防止 router 学会 exploit 同一个 verifier。

---

## 5. Student 总体架构

### 5.1 基础组件

Student 保留原 Route 03 的共享/私有混合结构：

- sequence encoder / trunk；
- SE(3)-aware geometry trunk；
- residue/pair/atom representations；
- shared latent workspace，用于 sequence ↔ geometry ↔ pair ↔ atom 信息交换；
- 少量 private blocks / experts；
- sequence head；
- geometry / denoising / flow head；
- fold/refinement consistency head；
- reward / ranking head；
- uncertainty head；
- process value head；
- competence router；
- compute router；
- oracle escalation policy。

### 5.2 参数规模

建议三档：

- **100–300M smoke model：** 验证数据管线、loss、routing 是否工作；
- **0.6–1.5B research model：** 主实验规模；
- **3B model：** 只有前两档出现清晰 scaling signal、router 不 collapse、generalist retention 达标后进入。

第一阶段不建议直接追求参数最大化。Route 03 的研究问题本身就是“是否能用更聪明的计算分配替代均匀扩大模型”。

---

## 6. Innovation A — Multi-Scale Competence-Routed Distillation

### 6.1 从 sample-level routing 升级为 multi-scale routing

原方案只对每个样本生成 teacher 权重。新版建议将权重扩展为：

\[
w_{i,t,k,s}=\operatorname{softmax}_t g_\phi(h_i, e_t, e_k, u_i, z_i, s, c)
\]

其中：

- \(i\)：residue/atom/spatial region；
- \(t\)：teacher；
- \(k\)：task；
- \(s\)：diffusion/refinement timestep；
- \(h_i\)：student 当前 representation；
- \(e_t\)：teacher capability embedding；
- \(e_k\)：task embedding；
- \(u_i\)：student uncertainty；
- \(z_i\)：motif/interface/ligand distance、secondary structure、surface/core、local chemistry 等；
- \(c\)：全局条件，例如 protein length、ligand class、oligomeric state。

总蒸馏 loss：

\[
L_{KD}=\sum_{k}\sum_i\sum_t w_{i,t,k,s}\,L_{t,k,i}.
\]

### 6.2 为什么需要 residue/region routing

同一蛋白不同区域需要的 teacher 不一样。例如 enzyme design：

- active-site / ligand-contact region：geometry 与 ligand-aware teacher 权重更高；
- interface：complex folding / interface teacher 更高；
- surface loop：sequence prior 和 inverse folding teacher 权重更高；
- core packing：geometry、torsion、side-chain packing teacher 更高；
- 高 uncertainty 区域：holdout verifier 的监督价值更高。

因此 uniform teacher averaging 会把明显不相关的监督强行混入局部结构中，可能增加 gradient conflict。

### 6.3 Router 训练方法

Router 不应只由 end-to-end loss 自由学习，否则可能出现 teacher collapse。建议三阶段：

**Stage A：competence prior pretraining。** 在 anchor set 上，用每个 teacher 相对独立 oracle 的误差构造软标签：

\[
q_t(x)=\operatorname{softmax}(-E_t(x)/\tau).
\]

先拟合 \(w_t\approx q_t\)。

**Stage B：joint distillation。** Router 与 student 联合训练，但加入 entropy/load-balance regularization，避免永远选同一个 teacher。

**Stage C：counterfactual routing calibration。** 随机遮掉当前 top teacher，观察第二优 teacher 是否仍能提供合理监督，降低对单 teacher 的依赖。

### 6.4 Router regularization

建议至少包含：

\[
L_{router}=\lambda_{prior}KL(w\|q)+\lambda_{ent}L_{entropy}+\lambda_{bal}L_{balance}+\lambda_{smooth}L_{spatial}.
\]

其中 spatial smoothness 只对合理的连续结构区域使用，避免邻接 residue 的 teacher 权重高频抖动；motif boundary、interface boundary 不应强制平滑。

### 6.5 核心 ablation

- single-best teacher；
- uniform multi-teacher；
- sample-level routing；
- residue-level routing；
- residue + timestep routing；
- 去掉 competence prior；
- 去掉 independent verifier calibration；
- hard routing vs soft routing。

核心指标不是仅看最终质量，还要观察：router entropy、teacher utilization、routing 与真实 teacher error 的相关性、OOD 下是否发生 collapse。

---

## 7. Innovation B — Adaptive Protein Compute

### 7.1 核心思想

不让所有 residue、pair 和 atom 获得相同深度和相同分辨率的计算。模型首先以低成本获得全局 coarse representation，再将高成本 all-atom / deep pair computation 分配给功能关键或高不确定区域。

### 7.2 两级表示

**Fast global path：**

- residue token；
- Cα/frame；
- secondary structure；
- coarse pair representation；
- lightweight global attention / message passing。

**Slow high-resolution path：**

只对被 compute router 选中的区域运行：

- full atom representation；
- side-chain geometry；
- ligand-aware features；
- deeper SE(3)-equivariant blocks；
- expensive pair update / local all-atom attention。

### 7.3 Compute score

对 residue/region 定义：

\[
p_i=\sigma(g_\psi(h_i,u_i,d_i^{motif},d_i^{ligand},e_i^{strain},a_i^{interface},s)).
\]

可以采用：

- top-k routing；
- differentiable soft mask；
- Gumbel-Softmax / straight-through estimator；
- 固定 FLOPs budget 下的 constrained routing。

### 7.4 Budget-aware objective

\[
L=L_{design}+\lambda_{compute}\,C_{activated}
\]

其中 \(C_{activated}\) 不能简单用 token 数代替，最好使用不同 block 的估算 FLOPs 或 wall-clock calibrated cost。

也可以做显式约束：

\[
\max Q(\theta)\quad \text{s.t.}\quad \mathbb{E}[C(x)]\le B.
\]

### 7.5 推荐实现

v0 不建议做完全自由的 all-atom token pruning，风险太高。更稳妥的是：

1. 所有 residue 都经过 shared global trunk；
2. 每 2–4 个 blocks 运行一次 compute router；
3. 选 top 15–30% residue 进入 high-resolution private block；
4. ligand/motif 指定区域设置 minimum activation guarantee，防止路由错误把核心区域剪掉；
5. high-resolution 结果通过 cross-attention / scatter update 回写 global trunk。

### 7.6 成功标准

至少得到一条清晰 Pareto：

- 同质量下 FLOPs / wall-clock 下降；或
- 同 FLOPs 下 geometry/design success 提升。

优先目标：research model 在主要任务上相对 dense baseline 减少 **30–50% activated high-resolution compute**，核心质量下降不超过 2–3%；更理想的结果是在同等 compute 下提升困难任务质量。

---

## 8. Innovation C — Multi-Fidelity Oracle Routing / Adaptive Verification

### 8.1 核心思想

蛋白设计天然存在多保真验证层级。没有必要让每个 candidate 都进入最昂贵 verifier。

建议建立：

**Fidelity 0 — near-free internal critics**

- student sequence likelihood；
- cheap geometry constraints；
- clash/chirality/torsion violations；
- internal reward head；
- uncertainty；
- novelty / motif satisfaction。

**Fidelity 1 — cheap learned surrogate**

- distilled foldability；
- distilled confidence / pTM-like score；
- fast inverse-fold consistency；
- lightweight interface critic。

**Fidelity 2 — specialist model**

- RF3 / independent structure predictor；
- stronger docking / geometry verifier。

**Fidelity 3 — expensive physics or ensemble**

- multi-seed/multi-model structural verification；
- Rosetta-like refinement；
- selective docking / MD；
- task-specific physics model。

**Fidelity 4 — wet lab**

- expression；
- stability；
- binding；
- activity；
- specificity；
- other real assay endpoints。

### 8.2 Escalation policy

不要只训练“candidate 好不好”，还要训练：

\[
P(\text{expensive oracle changes final decision}\mid x).
\]

或者估计 value of information：

\[
VOI(a\mid x)=\frac{\mathbb{E}[\Delta U\mid O_a,x]}{C(O_a)}.
\]

当 VOI 高于阈值时才 escalation。

### 8.3 v0 可实现的简化版本

不需要直接做复杂强化学习。第一版可以把问题转成监督学习：

1. 在 anchor set 上，对同一候选运行 cheap oracle 和 expensive oracle；
2. 定义 expensive oracle 是否改变 top-k / pass-fail decision；
3. 训练 binary/change-probability head；
4. 设定不同 budget，测量 quality-cost curve；
5. 再升级为 contextual bandit 或 cost-sensitive policy learning。

### 8.4 关键 metric

- success / RF3 call；
- success / expensive oracle GPU-hour；
- expensive oracle recall：真正需要升级的样本有多少被成功抓住；
- false escalation rate；
- top-k preservation；
- oracle cost reduction at fixed downstream success。

如果 adaptive cascade 能在保持 95–98% top-k quality 的情况下减少 50% 以上 expensive verifier calls，就已经具有很强的工程和方法学价值。

---

## 9. Innovation D — Protein Process Supervision

### 9.1 核心思想

目前大量蛋白生成模型只关心最终结构 \(x_0\)，但 diffusion / flow / iterative refinement 中间状态包含“这个轨迹是否正在走向可行设计”的信息。

训练一个 process value model：

\[
V_\omega(s_t)=P(\text{final success}\mid s_t).
\]

其中 \(s_t\) 可以包含：

- noisy/intermediate coordinates；
- sequence logits；
- pair representation；
- motif constraint satisfaction；
- clash / chirality / bond geometry；
- student uncertainty；
- teacher/process embeddings。

### 9.2 如何自动构造 process label

不需要人工标注中间状态。对某个 \(s_t\) 做 K 个 continuation rollouts：

\[
\hat V(s_t)=\frac{1}{K}\sum_{k=1}^{K}\mathbf{1}(y_k\in Success).
\]

Success 可以由多 oracle 组合定义，而不依赖单一 verifier。

为了减少 rollout cost，可以：

- 只在少量 timesteps 建 label；
- 对容易判断的极好/极坏状态只 rollout 1–2 次；
- 对 value model 不确定区域增加 K；
- 用 teacher trajectory 或缓存 trajectory 离线构造数据。

### 9.3 Inference 使用方式

Process critic 可用于：

1. **early termination：** 低于阈值的 trajectory 直接停止；
2. **beam allocation：** 高潜力 trajectory 分配更多 rollouts；
3. **restart：** 在某一步回退并更换 noise/conditioning；
4. **adaptive denoising depth：** 简单 trajectory 提前结束，困难 trajectory 多走几步；
5. **test-time search：** 作为 beam search/MCTS-like search 的 value function。

### 9.4 防止 critic hacking

Process critic 不能成为唯一训练目标，否则 generator 可能利用 critic 偏差。建议：

- 使用 independent holdout verifier；
- process reward 只作为辅助，不覆盖 geometry ground truth；
- 定期刷新 critic 数据；
- 评估 critic score 与真正最终 success 的 calibration；
- OOD task 上单独测 process calibration。

---

## 10. 蒸馏层级

保留原 Route 03 的六层蒸馏，并扩展为七层：

### L1 — Output distillation

- sequence logits；
- amino-acid distributions；
- distogram；
- property distribution；
- confidence distribution。

### L2 — Geometry distillation

- residue-residue distance；
- orientations；
- torsions；
- local frames；
- chirality；
- bond geometry；
- steric clash；
- interface / ligand contacts。

### L3 — Trajectory distillation

- diffusion score；
- flow velocity；
- denoising direction；
- iterative refinement state；
- teacher correction vector。

若 teacher 不开放中间 trajectory，则用 sampled perturbation → teacher denoise 构造伪 trajectory supervision。

### L4 — Relational distillation

- pairwise neighborhood；
- intra-batch similarity；
- representation CKA；
- contrastive relation；
- local structural neighborhoods。

L4 不建议全量做，只在小 anchor set 约束，避免过度限制 student 表示空间。

### L5 — Cycle consistency

- structure → sequence → structure；
- sequence → structure → sequence；
- motif/backbone → sequence → foldback；
- ligand-conditioned geometry → sequence → complex verification。

### L6 — Preference and uncertainty

- pairwise/listwise ranking；
- teacher disagreement；
- calibrated uncertainty；
- OOD / abstention；
- conditional Pareto preference。

### L7 — Process/value distillation

- intermediate state value；
- expected final success；
- expected verifier disagreement；
- expected additional-compute value。

v0：L1/L2/L5/L6/L7 为必做；L3 在 trajectory 可得时做；L4 只在 anchor set 做。

---

## 11. Few-Step Geometry Distillation（P1）

如果基础 diffusion/flow 模型需要较多生成步数，建议单独研究 teacher-to-few-step student。

目标不是只拟合相邻一步：

\[
x_t\rightarrow x_{t-\Delta}
\]

而是让 student 学习更大跨度：

\[
F_\theta(x_t,t,s,c)\approx x_s,\quad s\ll t.
\]

逐级训练建议：

```text
teacher full steps
→ 16 steps
→ 8 steps
→ 4 steps
→ 2 steps（仅在质量稳定后）
```

loss 不能只用 coordinate MSE：

\[
L_{fewstep}=\lambda_{coord}L_{coord}+\lambda_{dist}L_{dist}+\lambda_{torsion}L_{torsion}+\lambda_{chiral}L_{chiral}+\lambda_{clash}L_{clash}+\lambda_{interface}L_{interface}.
\]

重点看 success/wall-clock，而不是仅看单步误差。

---

## 12. Adaptive Test-Time Compute（P1）

### 12.1 Difficulty estimator

为每个 design problem 估计难度：

\[
D(x)=f(U_{student},D_{teacher},N_{sequence},N_{geometry},motif\ rarity,ligand\ novelty,foldback\ uncertainty).
\]

### 12.2 动态推理预算

例如：

- easy：16–32 candidates，cheap verifier；
- medium：64–256 candidates，多 trajectory refinement；
- hard：512–2048 candidates，process-guided search + stronger verifier；
- very hard / OOD：允许 abstain，升级到 Route 01 multi-model system。

关键是计算统一在 **GPU budget** 下比较，而不是固定每个问题生成同样数量的 candidate。

### 12.3 Product fallback

Route 03 不需要强迫 student 永远独立完成所有任务。对于极低置信、极 OOD、复杂 chemistry，student 可以显式触发 Route 01 upper-bound pipeline。长期目标是让 fallback rate 随 student 变强而下降。

---

## 13. Disagreement-Driven Curriculum（P1）

### 13.1 样本优先级

定义训练信息价值：

\[
I(x)=\alpha U_{student}+\beta D_{teacher}+\gamma Novelty(x)+\delta LearningProgress(x)-\eta NoiseRisk(x).
\]

优先选择：

- student 不确定；
- teacher 之间存在信息性分歧；
- 独立 verifier 能给出明确判别；
- 新 chemistry / 新 topology；
- learning progress 高的样本。

避免无限采样：

- 所有 teacher 都一致且 student 已经学会的简单样本；
- teacher disagreement 其实来自输入错误/不可判定的噪声样本。

### 13.2 Teacher query budget

Teacher Factory 可以进一步把 query 也视作决策问题：

- high-confidence easy case：只调用 1 个 teacher；
- uncertain case：调用 2–3 个；
- strong disagreement：调用 holdout verifier；
- high-value OOD：允许全 teacher ensemble。

最终记录每次 student capability gain / teacher GPU-hour。

---

## 14. Conditional Pareto Preference Optimization（P1）

普通单目标 preference 很难对应真实蛋白工程。长期建议把 preference vector 作为条件：

\[
c=[w_{stability},w_{binding},w_{specificity},w_{expression},w_{solubility},w_{novelty},...]
\]

训练：

\[
p_\theta(y\mid x,c).
\]

这样同一个模型可以根据任务切换 operating point，而不是固定一个 scalar reward。

v0 只需支持 2–4 个最可靠 objective，避免 reward model 质量不足导致多目标优化失真。

需要报告：

- Pareto hypervolume；
- domination rate；
- per-objective calibration；
- preference controllability；
- unseen preference weights interpolation。

---

## 15. Retrieval 与 External Protein Memory（v1）

v0 保持不做大规模 retrieval，但架构上预留接口。未来 memory 可以包含：

- homolog sequences；
- structural neighbors；
- catalytic motifs；
- known binding pockets；
- mutation fitness data；
- experimentally validated positives/negatives；
- task-specific design history。

原则是：**让知识留在外部 memory，而不是无限扩大参数量。**

retrieval 必须与 de novo 能力做 ablation，避免模型只是复制模板。

---

## 16. Wet-Lab Self-Improvement（v1/v2）

最终模型的长期壁垒不是单个 backbone architecture，而是 design → experiment → feedback → training 的闭环。

湿实验数据建议统一转成三种训练信号：

1. **Outcome labels：** assay raw/normalized values；
2. **Preference pairs/list：** 同 batch 中谁更优；
3. **Calibration labels：** 模型预测 confidence 与真实成功概率。

第一阶段优先 offline preference optimization，不建议一上来做高方差 online RL。

Active learning 目标应显式考虑信息增益与实验成本：

\[
a^*=\arg\max_a \frac{Expected\ Information\ Gain(a)+Expected\ Utility(a)}{Experimental\ Cost(a)}.
\]

---

## 17. 总损失函数

整体 objective 建议写为：

\[
\begin{aligned}
L=&\lambda_{out}L_{output}
+\lambda_{geo}L_{geometry}
+\lambda_{traj}L_{trajectory}
+\lambda_{rel}L_{relational}\\
&+\lambda_{cyc}L_{cycle}
+\lambda_{pref}L_{preference}
+\lambda_{proc}L_{process}
+\lambda_{unc}L_{uncertainty}\\
&+\lambda_{retain}L_{replay}
+\lambda_{router}L_{router}
+\lambda_{compute}C_{activated}.
\end{aligned}
\]

关键不是 loss 项越多越好，而是按阶段加入并冻结 checkpoint，防止无法判断收益来自哪里。

### 17.1 多任务 gradient conflict

必须持续记录 task interference matrix：

\[
G_{ij}=\cos(\nabla L_i,\nabla L_j).
\]

若出现持续负迁移，可比较：

- uncertainty weighting；
- GradNorm；
- PCGrad；
- CAGrad；
- private blocks；
- alternating task batches；
- task-specific adapters。

不建议默认采用最复杂 gradient surgery，先通过 interference matrix 找到真实冲突。

---

## 18. 训练阶段

### Stage 0 — Data/Teacher calibration

- Natural sequence/structure data 清洗；
- 建立 Teacher Capability Card；
- 构造 anchor set；
- 跑 teacher competence matrix；
- 建立 holdout verifier；
- 建立 baseline generalist。

### Stage 1 — General sequence/structure replay

目标：建立 student 基础表示，并形成 generalist retention baseline。

只使用自然数据和低风险 supervised objectives，不开启复杂 routing。

### Stage 2 — Output + Geometry distillation

- L1/L2；
- sample-level competence routing；
- 先冻结/弱训练 router；
- 建立 uniform multi-teacher baseline。

### Stage 3 — Multi-scale competence routing

- residue/region routing；
- timestep routing；
- router calibration；
- task interference monitoring；
- private capacity ablation。

### Stage 4 — Adaptive compute

- 加入 compute router；
- 从固定 top-k budget 开始；
- 再训练 budget-aware dynamic routing；
- 扫描 quality-compute Pareto。

### Stage 5 — Cycle + process supervision

- L5 cycle consistency；
- 构造 trajectory rollout data；
- 训练 process value head；
- early-stop / beam allocation inference。

### Stage 6 — Preference + uncertainty

- pairwise/listwise ranking；
- conditional Pareto preference（若 reward 质量足够）；
- calibration / abstention；
- OOD detection。

### Stage 7 — Adaptive oracle cascade

先离线训练 escalation policy，再接入真实 Teacher Factory / verifier budget。

### Stage 8 — Optional experimental post-training

仅在真实 assay 数据达到足够规模、标签定义稳定后进入。

每个 stage 必须冻结 checkpoint，并跑完整 retention suite；任何新能力都不能只看增益而忽略旧能力损失。

---

## 19. 数据设计

### 19.1 数据池

建议至少分成：

- natural proteins；
- synthetic teacher-generated designs；
- teacher disagreement set；
- hard-negative set；
- OOD topology set；
- ligand/interface set；
- motif scaffolding set；
- cycle-consistency set；
- process trajectory set；
- experimental set（后期）。

### 19.2 数据去泄漏

因为 teacher 可能训练过大量 PDB/sequence 数据，不能只做随机 split。至少建立：

- sequence identity split；
- structure similarity split；
- topology/fold split；
- ligand/chemistry split；
- temporal split（若数据允许）；
- teacher-known vs teacher-unknown 尽可能近似的评估集。

### 19.3 Anchor set

Anchor set 是 Route 03 最关键的数据资产之一，用于：

- teacher competence estimation；
- routing supervision；
- agreement/disagreement analysis；
- verifier calibration；
- longitudinal model comparison。

建议 anchor set 不追求最大，而追求覆盖任务 × 长度 × chemistry × topology × difficulty 的均匀网格。

---

## 20. Benchmark 与评估框架

### 20.1 Capability metrics

**Sequence design：**

- sequence recovery；
- perplexity / likelihood；
- diversity；
- foldback success；
- interface recovery；
- ligand-contact recovery。

**Geometry generation：**

- RMSD / TM-like structural similarity；
- motif RMSD；
- bond/torsion/chirality validity；
- clash rate；
- interface geometry；
- designability / foldback consistency。

**Ranking：**

- AUROC / AUPRC；
- Spearman；
- top-k enrichment；
- NDCG；
- Pareto hypervolume。

**Uncertainty：**

- ECE；
- Brier score；
- risk-coverage curve；
- OOD detection；
- abstention quality。

### 20.2 Efficiency metrics

必须新增：

- success / generated candidate；
- success / GPU-hour；
- success / activated FLOPs；
- success / teacher call；
- success / RF3 call；
- success / expensive verifier call；
- success / wet-lab sample；
- wall-clock to first successful candidate；
- teacher-data-generation GPU-hours。

### 20.3 Generalist retention

定义 Generalist Retention Score：

\[
GRS=\operatorname{GeoMean}_k\left(\frac{S_k^{student}}{S_k^{reference}}\right)
\]

同时设置 per-task floor，避免几何平均掩盖某个任务彻底崩溃。

---

## 21. 关键实验矩阵

### 21.1 Distillation ablation

1. single teacher；
2. uniform multi-teacher；
3. sample competence routing；
4. residue/region competence routing；
5. residue + timestep routing；
6. + competence prior；
7. + independent verifier calibration。

### 21.2 Supervision ablation

1. endpoint only；
2. + geometry；
3. + trajectory；
4. + cycle；
5. + process；
6. + preference；
7. full model。

### 21.3 Architecture ablation

1. shared trunk；
2. shared + private heads；
3. shared + private blocks；
4. dense compute；
5. fixed sparse compute；
6. adaptive compute。

### 21.4 Verification ablation

1. no verifier；
2. all candidates run expensive verifier；
3. fixed threshold cascade；
4. learned escalation；
5. value-of-information routing。

### 21.5 Search ablation

1. fixed-N sampling；
2. uncertainty-weighted sampling；
3. process early-stop；
4. process beam allocation；
5. adaptive test-time budget。

### 21.6 Replay ablation

1. no natural replay；
2. fixed replay ratio；
3. task-balanced replay；
4. forgetting-triggered replay。

所有比较优先在 **同参数、同训练 FLOPs、同 inference budget** 下进行。

---

## 22. v0 成功标准

### 22.1 Capability

- 四个 v0 任务中至少三个达到对应 specialist 的 **≥90%**；
- GRS ≥ 0.90；
- 任一核心任务 retention ≥ 0.80；
- 至少一个 OOD/组合任务超过所有单 teacher 或其简单平均；
- calibration 优于未蒸馏 student。

### 22.2 Routing

- competence router 的预测与真实 teacher relative error 显著相关；
- 不发生长期 single-teacher collapse；
- OOD 下能够提高 uncertainty / abstain，而不是过度自信。

### 22.3 Compute

满足以下之一即可认为 adaptive compute 成功：

- 固定质量下 high-resolution activated compute 降低 ≥30%；或
- 固定 FLOPs 下设计 success 显著提高；
- wall-clock 明显下降且 geometry validity 无明显退化。

### 22.4 Verification

- 在保持 ≥95% full-oracle top-k quality 的前提下，expensive verifier calls 降低 ≥40–50%；
- escalation recall 足够高，不系统性漏掉“cheap oracle 看错”的候选。

### 22.5 Process supervision

- process critic 对 final success 有稳定预测能力；
- early termination 提升 success/GPU-hour；
- 同等 budget 下，process-guided search 超过 naive best-of-N。

---

## 23. 主要风险与对策

### 23.1 Generalist tax

**风险：** 统一 student 在所有任务都略弱于 specialist。  
**对策：** private blocks、task adapters、分阶段训练、natural replay、capacity scaling。

### 23.2 Teacher bias / error propagation

**风险：** student 学会 teacher 的系统性错误。  
**对策：** 多 teacher、independent verifier、teacher competence matrix、真实 natural data replay、实验数据后训练。

### 23.3 Router collapse

**风险：** 所有样本都选择同一个强 teacher。  
**对策：** competence prior、load balance、entropy regularization、counterfactual masking、teacher dropout。

### 23.4 Router 学会 verifier artifact

**风险：** router 不是学 competence，而是在 exploit 某个 verifier。  
**对策：** holdout verifier、多 verifier 交叉校准、OOD set、periodic verifier swap。

### 23.5 Adaptive compute 剪掉关键区域

**风险：** compute router 误判 active site / long-range dependency。  
**对策：** motif/ligand/interface minimum compute guarantee；global path 永不删除 residue；只稀疏 expensive blocks。

### 23.6 Process critic reward hacking

**风险：** generator 学会骗 process critic。  
**对策：** independent outcome verifier、critic refresh、ensemble critic、限制 process reward 权重。

### 23.7 多任务梯度冲突

**风险：** geometry、sequence、ranking 目标互相干扰。  
**对策：** task interference matrix → 再决定 GradNorm/PCGrad/CAGrad/private blocks，而不是一开始堆复杂优化器。

### 23.8 Trajectory 不可得

**风险：** closed teacher 不开放中间状态。  
**对策：** endpoint + sampled perturbation distillation；teacher correction vector；只对开放 teacher 做真实 trajectory distillation。

### 23.9 Oracle 成本反而增加

**风险：** 为训练 escalation policy 需要大量 full-oracle data。  
**对策：** 小 anchor set 全量跑，其余 active query；先离线模拟，再逐步上线。

### 23.10 License

每个 teacher 的权重、输出和生成数据是否允许用于训练必须单独审计，不能默认“公开可调用 = 可蒸馏”。

---

## 24. 工程实现建议

### 24.1 模块化接口

建议统一 teacher API：

```text
TeacherOutput {
  sequence_logits,
  coordinates,
  pair_features,
  confidence,
  property_scores,
  trajectory,
  runtime,
  metadata
}
```

所有不存在的字段明确 null，不为追求统一接口强行伪造。

### 24.2 Offline cache

teacher outputs 尽量离线缓存，记录：

- teacher version/hash；
- input hash；
- sampling seed；
- inference config；
- runtime；
- hardware；
- license tag。

否则难以复现实验和计算 teacher cost。

### 24.3 Router 与主模型解耦

第一版 router 最好保持小：2–4 层 MLP / lightweight transformer + teacher embeddings。不要让 router 本身成为一个大模型，否则无法证明 gain 来自 routing principle。

### 24.4 Compute accounting

每个 batch 同时记录：

- theoretical FLOPs；
- activated expensive blocks；
- wall-clock；
- peak memory；
- teacher/verifier calls。

Route 03 的一半价值来自“效率”，没有严格 accounting 就无法建立 claim。

---

## 25. 推荐研究节奏

### Phase A — 证明 competence routing 有效

先用 100–300M student，只做：

- inverse folding；
- geometry；
- folding consistency；
- sample/residue routing。

如果 routing 相对 uniform KD 没有稳定提升，不进入复杂 adaptive compute。

### Phase B — 证明 compute Pareto

加入 fast/slow path，严格测：quality vs FLOPs vs wall-clock。

### Phase C — 证明 process/value model

用已有 trajectory 构造 process dataset，先做 offline value prediction，再做 early-stop。

### Phase D — 证明 adaptive verification

在固定 candidate pool 上离线模拟 oracle escalation，确认能减少 expensive calls 后再接入真实 pipeline。

### Phase E — 0.6–1.5B 综合模型

只有 A–D 单独有效后再组合，避免出现“full model 有效但不知道为什么”。

### Phase F — preference / few-step / experimental loop

作为下一篇或产品优化，不与第一篇方法论文强绑定。

---

## 26. 最小可发表版本

如果资源受限，最小方法论文不需要实现全部路线。推荐：

**模型：** 300M–1B unified sequence/geometry student。  
**Teacher：** geometry + inverse folding + folding verifier + sequence prior。  
**创新：**

1. sample/residue/timestep competence routing；
2. fast/slow adaptive compute；
3. process value head；
4. adaptive verifier escalation。

**任务：**

- structure-conditioned sequence；
- motif scaffolding / backbone generation；
- sequence-structure cycle；
- candidate ranking。

**核心图：**

- Figure 1：整体 architecture；
- Figure 2：teacher competence map 与 routing；
- Figure 3：quality-compute Pareto；
- Figure 4：process value 与 early-stop；
- Figure 5：adaptive oracle cascade；
- Figure 6：OOD/generalist retention。

如果这些结果都成立，论文故事已经完整，不需要第一版再叠加 retrieval、wet-lab RL 或超大 MoE。

---

## 27. 与 Route 01 / Route 04 的关系

### Route 01

Route 01 应继续作为多模型 product upper bound 和 Teacher Factory。Route 03 的目标不是立刻替代它，而是逐渐把 Route 01 的能力压缩进更便宜、更统一的 student。

Route 01 同时承担：

- teacher ensemble；
- oracle graph；
- fallback system；
- hard-case generator；
- Route 03 的上界参考。

### Route 04

Route 04 如果代表更大的统一/原生 architecture，则必须在 **同参数或同 FLOPs** 下和 Route 03 比较。Route 03 的核心价值正是证明：合理利用异构已有模型和 adaptive compute，可能比从零训练一个巨大统一模型更高效。

---

## 28. 最终成功定义

最合理的目标不是让一个 checkpoint 在每个 benchmark 上全面击败所有 specialist，而是：

1. 一个模型覆盖主要 sequence、geometry、folding consistency、ranking 能力；
2. 在组合任务和 OOD 上获得 specialist 不具备的协同能力；
3. 对自己不知道的区域具有更好的 uncertainty 和 abstention；
4. 在相同设计成功率下显著减少 teacher/verifier/inference compute；
5. 在相同 GPU 与实验预算下产生更多真正值得进入实验的 candidate；
6. 随着 Route 01 和湿实验积累持续自我改进。

最终优化目标可以概括为：

\[
\boxed{\max \; \frac{Expected\ Design\ Success}{Training\ Cost + Inference\ Cost + Verification\ Cost + Experimental\ Cost}}
\]

但实际训练中不应把所有成本粗暴压成一个标量，而应同时报告 capability、compute、verification 和实验四条 Pareto 曲线。

---

## 29. 结论

Route 03 的真正创新不应停留在“heterogeneous teacher distillation”。更强的定位是：**将 teacher competence、model compute、verification budget 和 generation trajectory 全部变成可学习、可动态分配的资源。**

异构蒸馏是知识来源；Competence Routing 决定“相信谁”；Adaptive Compute 决定“哪里多算”；Process Supervision 决定“哪条生成轨迹值得继续”；Adaptive Verification 决定“什么时候值得花更贵的验证成本”。这四者组合后，Route 03 才从一个蒸馏工程项目变成一套有独立方法学价值的蛋白质基础模型训练与推理框架。
