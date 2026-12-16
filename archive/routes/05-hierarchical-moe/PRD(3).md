# Route 05 PRD — Adaptive-Compute All-atom Hierarchical MoE Generalist

> **历史长版研究稿：不是当前执行 PRD。请以同目录 [PRD.md](PRD.md) 和项目 [Route 03–10 路线图](../../prd/09-Route03至10创新项目路线图.md) 为准。**

> 定位：长期质量优先的通用蛋白质设计终局路线。  
> 核心变化：在原有 **Sequence Trunk + Equivariant Atom Trunk + Shared Workspace + Hierarchical MoE** 基础上，引入 **Adaptive Resolution、Mixture-of-Depths、Process Verifier、Verifier-guided Test-time Search、Teacher Competence Routing、Experimental Memory / Active Learning**，把“固定计算的通用模型”升级为“会动态分配训练、推理和实验预算的通用蛋白质智能系统”。

---

## 1. 产品目标

构建一个统一的 protein foundation model / design engine，在同一共享工作空间中联合处理：

- sequence / evolutionary context；
- backbone 与 all-atom geometry；
- complex / interface / ligand；
- function / fitness / developability；
- retrieval / experimental memory；
- experimental phenotype / preference；
- conditional generation、folding、refinement 与 property prediction。

模型不应只追求“参数更大”或“teacher 更多”，而应学会动态回答四个资源分配问题：

1. **哪里值得多算？** —— 哪些 residue / atom / region 需要更高空间分辨率或更深网络；
2. **哪条生成路径值得继续？** —— 哪些 diffusion / flow trajectory 应继续、分支或提前终止；
3. **哪个 teacher 此时最可信？** —— 不同 task / domain / sample 下如何动态融合异构 teacher；
4. **哪个实验最值得做？** —— 在有限湿实验预算下最大化性能提升与信息增益。

长期技术命题：

> **Adaptive Compute Generalist for Protein Design**：通过动态分配模型容量、空间分辨率、推理计算和实验预算，在有限训练/推理/实验成本下持续提高蛋白质设计成功率与泛化能力。

---

## 2. 为什么不是简单的“大模型 + MoE”

单纯扩大 total parameters 并不能解决蛋白质建模中的主要瓶颈：

- all-atom token 数量远大于纯 sequence token，geometry 计算成本会迅速占主导；
- 不同任务之间存在明显 gradient interference 和 generalist tax；
- 不同 teacher 的优势分布高度非均匀，简单 ensemble / average 容易将错误知识一起蒸馏；
- protein generation 的计算多数平均分配给明显不同难度的区域和样本；
- 最昂贵的数据不是互联网文本，而是结构、高质量 teacher trajectory 和真实实验 phenotype；
- 最终设计目标通常是多目标 Pareto 优化，而不是单一 likelihood 最大化。

因此 Route 05 的核心不是“更大的 sparse model”，而是：

```text
Adaptive Resolution
        +
Adaptive Depth
        +
Adaptive Experts
        +
Adaptive Search
        +
Adaptive Experiment
        ↓
Search → Distill → Experiment → Learn
```

---

## 3. 启动前置条件

Route 05 只有在以下条件满足后才进入 full-scale 训练：

- Route 03 / Route 04 至少一条通过冻结 computational benchmark；
- 至少一个 sequence–structure joint model 在两个以上规模点出现稳定 scaling signal；
- 已量化 task × task gradient cosine / interference matrix；
- Teacher Factory 的输出、许可、版本、prompt / condition、checkpoint lineage 可审计；
- 已建立至少一个可持续增长的真实实验 feedback channel；
- process trajectory 可以被稳定记录与复现；
- all-atom baseline 的吞吐、显存、通信与 packing 已完成系统建模；
- dense baseline、shared/private baseline 与 sparse baseline 均可重复训练；
- benchmark 冻结，明确禁止使用 benchmark 对应的数据回流污染训练。

若上述条件不满足，继续强化 Route 03/04，而不是直接扩大 MoE total parameters。

---

# Part I — 核心架构

## 4. 多模态双主干与 Shared Protein Workspace

### 4.1 Sequence Trunk

负责：

- evolutionary / statistical protein prior；
- long-range sequence dependency；
- family / domain / motif context；
- mutation tolerance 与 sequence fitness；
- protein language representation。

基础状态：

\[
h_i^{seq} \in \mathbb{R}^{d}
\]

### 4.2 Equivariant Geometry Trunk

负责：

- residue frame；
- backbone geometry；
- all-atom local environment；
- chain / complex / interface；
- ligand / ion / cofactor geometry；
- equivariant coordinate update。

可使用 SE(3)-equivariant transformer、IPA-like block、equivariant message passing 或 flow transformer 作为底层模块，但必须保留标准接口，以便替换 geometry backbone。

### 4.3 Shared Protein Workspace

两条主干不直接做简单 late fusion，而通过 shared latent workspace 交换：

- sequence context；
- geometry context；
- task / instruction；
- retrieval context；
- teacher context；
- experimental memory；
- uncertainty state。

建议状态：

\[
H^{shared}=F(H^{seq},H^{geo},H^{task},H^{ret},H^{exp})
\]

Shared workspace 既是跨模态通信层，也是所有 adaptive router 的输入接口。

---

## 5. Hierarchical Capability MoE

### 5.1 专家按“能力”而非 teacher 命名

第一层能力组建议：

1. sequence / evolution；
2. local geometry；
3. global topology；
4. interface / interaction；
5. ligand / chemistry；
6. function / fitness；
7. stability / developability；
8. experimental adaptation。

不设置 `RFDiffusion Expert`、`MPNN Expert`、`Boltz Expert` 这类 teacher-specific expert，避免学生结构继承 teacher 历史偶然性。

### 5.2 三级 router

建议：

\[
r_g=P(g\mid task,context)
\]

先决定 capability group；再决定 group 内 expert：

\[
r_e=P(e\mid h_i,g)
\]

最终加入 token / residue / atom 层 routing：

\[
r_{i,e}=P(e\mid h_i,g,modality)
\]

### 5.3 Shared Experts + Routed Experts

保留若干 shared experts 承载：

- general protein grammar；
- common geometry prior；
- universal folding / packing prior；
- cross-task shared representation。

Routed experts 负责 specialized capability，避免所有知识都被稀释到 private experts。

### 5.4 跨模态容量隔离

sequence、residue、atom、ligand token 不能无约束竞争同一 capacity。

建议设置：

\[
C_{seq}, C_{res}, C_{atom}, C_{ligand}
\]

并记录：

- modality utilization；
- capacity overflow；
- expert starvation；
- router entropy；
- per-task expert allocation。

目标是防止 all-atom token 数量过大导致 sequence / task context 长期被挤出计算容量。

---

# Part II — 核心技术创新：Adaptive Computation

## 6. Adaptive Resolution：蛋白质版本的自适应网格

### 6.1 核心问题

传统 all-atom 模型默认大部分区域使用相同空间分辨率，但真实蛋白任务的信息密度高度不均匀：

- catalytic residues；
- ligand pocket；
- interface hotspot；
- motif / epitope 周围；
- high uncertainty / steric conflict region；
- conformational switch region；

通常比普通 solvent-exposed region 更值得计算。

### 6.2 三级空间表示

#### Level 1 — Residue / coarse

所有位置保留 residue token：

\[
h_i^{res}
\]

负责全局拓扑、远程依赖与 domain context。

#### Level 2 — Backbone / frame

重要区域展开 backbone：

\[
N,C_\alpha,C,O,C_\beta
\]

用于主链 geometry 与局部 fold refinement。

#### Level 3 — Full atom

只对高价值区域展开 full atom / atom14 / ligand atoms。

### 6.3 Resolution Router

定义：

\[
p_i^{atom}=\sigma(g(h_i,task,ligand,interface,U_i))
\]

根据固定预算选取：

\[
\mathcal{R}=TopK(p_i^{atom})
\]

也可使用 differentiable soft routing + hard budget projection。

### 6.4 Router 输入

至少包含：

- task embedding；
- residue identity / sequence representation；
- local geometry；
- ligand distance；
- predicted interface probability；
- clash / strain signal；
- model uncertainty；
- verifier score gradient；
- known motif / catalytic residue mask。

### 6.5 目标

在保持关键任务质量的情况下：

\[
FLOPs_{adaptive-resolution}
<
FLOPs_{uniform-all-atom}
\]

同时：

\[
Q_{adaptive-resolution}
\approx
Q_{uniform-all-atom}
\]

若相同 FLOPs 下 adaptive resolution 质量显著更高，则视为 architecture success。

---

## 7. Mixture-of-Depths：不同 residue 获得不同网络深度

### 7.1 动机

不是每个 residue 都需要经过全部 expensive geometry blocks。

对第 \(l\) 层：

\[
s_i^{(l)}=Router_{depth}(h_i^{(l)},task,U_i)
\]

仅 top-K token / residue 进入 expensive block，其余：

- skip；
- identity residual；
- 或 cheap shared block。

### 7.2 期望行为

典型预算目标：

- easy surface residue：effective depth 8–16；
- core / long-range coupling：16–32；
- interface / active-site / ligand neighborhood：32–48+。

### 7.3 与 MoE 的区别

- MoE：决定“调用哪个计算模块”；
- Mixture-of-Depths：决定“这一层是否值得计算”；
- Adaptive Resolution：决定“以什么空间分辨率计算”。

三者组合：

\[
\boxed{
Mixture\text{-}of\text{-}Resolution
+
Mixture\text{-}of\text{-}Depths
+
Mixture\text{-}of\text{-}Experts
}
\]

这是 Route 05 的核心 architecture differentiation。

---

## 8. Adaptive Compute Controller

建立统一 controller：

\[
A_t = C(H_t,task,U_t,budget)
\]

其动作空间包括：

- refine region；
- increase depth；
- activate expert；
- branch trajectory；
- run expensive verifier；
- terminate low-value branch；
- request retrieval；
- allocate experiment candidate quota。

Controller 的优化目标不是单纯 accuracy，而是：

\[
J = Quality - \lambda_1 FLOPs - \lambda_2 Latency - \lambda_3 ExperimentalCost
\]

长期可扩展到 constrained optimization / RL controller，但第一版优先使用 supervised routing + differentiable cost regularization，避免训练不稳定。

---

# Part III — Protein Process Verifier 与 Test-time Scaling

## 9. Protein Process Reward / Verifier Model

### 9.1 核心思想

传统蛋白设计多使用 endpoint reward：生成完整蛋白后，再计算 folding / binding / stability / property。

Route 05 应训练一个过程级 verifier：

\[
V_\phi(z_t,c)=
P(success\mid z_t,c)
\]

其中：

\[
z_t=(X_t,S_t,H_t,c)
\]

表示当前 sequence–structure generation 中间状态。

### 9.2 多头 verifier

建议输出：

\[
V(z_t)=
[
V_{fold},
V_{constraint},
V_{interface},
V_{stability},
V_{function},
V_{developability}
]
\]

同时输出 calibrated uncertainty。

### 9.3 Process Advantage

定义：

\[
A_t=V(z_{t+\Delta})-V(z_t)
\]

用于回答：

> 当前去噪 / flow step 是否真正把设计向更高成功概率推进？

### 9.4 监督数据

Teacher Factory 保存：

- full trajectory；
- intermediate noisy states；
- teacher denoising direction；
- branching rollout；
- endpoint oracle scores；
- refolding result；
- constraint satisfaction；
- failure reason；
- experimental phenotype（若存在）。

对中间状态 \(z_t\) 执行 \(K\) 次后续 rollout：

\[
\hat{V}(z_t)=\frac{1}{K}\sum_{k=1}^{K}\mathbb{1}(success_k)
\]

或训练 vector-valued outcome model。

### 9.5 第一版不要做什么

第一版不建议直接上复杂 RL。

优先：

1. offline trajectory dataset；
2. supervised process-value learning；
3. calibrated binary / multi-objective verifier；
4. verifier-guided search；
5. 成功后再尝试 policy optimization。

---

## 10. Verifier-guided Protein Tree Search

### 10.1 从固定 trajectory 到 branch–evaluate–prune

传统：

```text
noise → step → step → step → final protein
```

升级：

```text
noise
  ├─ branch A
  ├─ branch B
  ├─ branch C
  └─ branch D
        ↓
     verifier
        ↓
   keep top branches
        ↓
     branch again
```

### 10.2 搜索状态

节点保存：

- current sequence logits；
- coordinates；
- timestep；
- condition；
- verifier vector；
- uncertainty；
- compute used；
- teacher/oracle history。

### 10.3 Search Score

建议：

\[
Score(z)=
\sum_j \alpha_j V_j(z)
+
\beta U_{explore}(z)
-
\gamma Cost(z)
\]

多目标任务可使用 Pareto dominance 而非固定 scalarization。

### 10.4 Adaptive Search Budget

定义综合不确定性：

\[
U_t=
\alpha H(V_t)
+
\beta D_{teacher}
+
\gamma D_{ensemble}
+
\delta U_{geometry}
\]

策略示例：

- \(U_t<\tau_1\)：直接继续；
- \(\tau_1\le U_t<\tau_2\)：branch 4；
- \(U_t\ge \tau_2\)：branch 8–16，并调用 expensive oracle。

### 10.5 关键验收

必须证明：

**固定计算量：**

\[
Success_{adaptive-search} > Success_{best-of-N}
\]

或者固定成功率：

\[
Compute_{adaptive-search} < Compute_{best-of-N}
\]

否则 search 只是增加系统复杂度，不应进入主线。

---

# Part IV — 更高效的生成模型

## 11. Joint Sequence–Structure Flow

主生成器同时维护：

- discrete / masked sequence state；
- continuous SE(3) geometry state；
- optional atom / ligand state。

目标是在一个 coupled generative process 中减少：

```text
backbone → sequence → refold → reject → redesign
```

这种串联误差积累。

### 11.1 Cycle Consistency

至少加入：

- sequence → structure → sequence；
- structure → sequence → structure；
- condition → generated structure → property consistency。

### 11.2 Failed Branch 学习

Teacher Factory 不应只保存成功样本。

显式保存：

- collapse trajectory；
- clash trajectory；
- motif drift；
- broken interface；
- sequence–structure inconsistency；
- refolding disagreement。

用于 verifier、preference model 与 negative distillation。

---

## 12. Progressive / Consistency Distillation

### 12.1 目标

将高质量 flow/diffusion 的 64–200 step sampling 压缩至 8–16 step；在成熟阶段尝试 2–4 step。

### 12.2 Progressive Distillation

Teacher 两步：

\[
x_t \rightarrow x_{t-\Delta} \rightarrow x_{t-2\Delta}
\]

Student 学习：

\[
x_t \rightarrow x_{t-2\Delta}
\]

递归压缩：

```text
64 → 32 → 16 → 8
```

### 12.3 接受条件

- 8–16 step 的 design quality ≥ full-step baseline 的 95%；
- motif / geometry constraint violation 不显著恶化；
- diversity 不发生明显 mode collapse；
- 每成功设计 GPU cost 有实质下降。

少步生成的价值不仅是 latency，而是把节省的算力重新投入 verifier-guided search。

---

# Part V — 异构 Teacher 的可靠蒸馏

## 13. Teacher Factory

Teacher Factory 不是静态 dataset，而是持续运行的模型能力工厂。

统一保存：

- input / condition；
- teacher ID / version / checkpoint hash；
- output；
- confidence；
- trajectory；
- intermediate representation（许可允许时）；
- external oracle score；
- experimental result；
- failure category；
- task / domain metadata。

---

## 14. Sample-dependent Teacher Competence Router

### 14.1 问题

不同 teacher 的能力不是全局常数：

\[
TeacherA > TeacherB
\]

通常只在某一 task/domain 成立。

因此训练：

\[
w_k(x,t)=P(Teacher_k\ correct\mid x,t)
\]

### 14.2 输入特征

包括：

- sequence length；
- chain count；
- protein class；
- ligand class；
- MSA depth；
- symmetry；
- disorder；
- motif constraint；
- target novelty；
- teacher self-confidence；
- teacher agreement；
- historical calibration；
- domain-specific benchmark performance。

### 14.3 蒸馏权重

\[
L_{KD}=\sum_k w_k(x,t)L_k
\]

并限制：

\[
\sum_k w_k=1
\]

### 14.4 Competence Map

长期维护：

\[
Teacher \times Task \times Domain \times Condition
\]

能力矩阵。

该矩阵既服务训练，也可直接成为 BDA 多模型横评平台的 routing / recommendation layer。

---

# Part VI — Retrieval 与实验持续学习

## 15. Dual Memory：Evolutionary Memory + Experimental Memory

### 15.1 Evolutionary / Structural Retrieval

用于检索：

- homolog；
- MSA context；
- structural neighbor；
- domain / motif；
- known complex / ligand interaction。

### 15.2 Experimental Episodic Memory

每条实验记录建议标准化为：

```text
sequence
structure / predicted structure
condition / target
assay type
assay protocol
batch
phenotype
measurement uncertainty
pass/fail
failure mode
model version
```

### 15.3 Retrieval Integration

查询：

\[
q=(task,target,sequence,structure,condition)
\]

检索：

\[
M_q=TopK(M,q)
\]

模型通过 cross-attention / memory token / adapter 使用：

\[
H'=CrossAttention(H,M_q)
\]

### 15.4 目标

新实验数据可以先通过 memory 立即参与新任务，而不需要每 96 / 384 个实验结果都 full fine-tune 主模型。

周期性 consolidation 再把高价值 experimental memory 蒸馏回参数。

---

# Part VII — 实验 Active Learning

## 16. Experimental Acquisition Model

实验候选选择不是简单取 top predicted score。

定义 acquisition：

\[
a(x)=
\alpha EI(x)
+
\beta U_{epi}(x)
+
\gamma Diversity(x)
+
\delta TeacherDisagreement(x)
+
\epsilon EHVI(x)
-
\eta Cost(x)
\]

其中：

- EI：expected improvement；
- epistemic uncertainty：模型知识缺口；
- Diversity：覆盖新的 representation / sequence / structure 区域；
- Teacher disagreement：用于校准异构 teacher；
- EHVI：多目标 Pareto hypervolume improvement；
- Cost：实验成本与周期。

### 16.1 每轮实验建议分层

例如 96 个候选：

- 40% exploitation：当前最可能成功；
- 25% uncertainty：高 epistemic uncertainty；
- 20% teacher disagreement；
- 15% diversity / frontier exploration。

比例不固定，应通过历史 ROI 学习。

### 16.2 核心指标

不要只看 best hit。

同时看：

- success / 96 constructs；
- information gain / experiment；
- model calibration improvement；
- Pareto frontier expansion；
- teacher competence calibration；
- cost / validated design。

---

# Part VIII — Search → Distill → Experiment → Learn 飞轮

## 17. Protein Reasoning Factory

系统形成长期闭环：

```text
Base Model
    ↓
Adaptive Test-time Search
    ↓
High-quality trajectories
    ↓
Verifier / Oracle / Experiment
    ↓
Preference + Process Data
    ↓
Distillation / Consolidation
    ↓
Better Base Model
    ↓
Less search required for same quality
```

即：

\[
Model_n
\rightarrow Search
\rightarrow D_{search}
\rightarrow Experiment
\rightarrow D_{exp}
\rightarrow Distill
\rightarrow Model_{n+1}
\]

目标是让昂贵 inference 产生更高质量训练数据，再把 search 获得的能力蒸回模型参数。

### 17.1 长期效率指标

同等质量下，希望随着迭代：

\[
SearchDepth_{n+1}<SearchDepth_n
\]

同时：

\[
ExperimentalHitRate_{n+1}>ExperimentalHitRate_n
\]

这比单次 benchmark 增长更能证明平台形成 learning flywheel。

---

# Part IX — 输出头

## 18. Unified Outputs

模型需要支持：

### Generative

- masked / autoregressive sequence generation；
- backbone generation；
- all-atom flow / diffusion；
- complex / interface generation；
- ligand-conditioned generation；
- constrained motif scaffolding；
- sequence–structure co-design。

### Predictive

- folding / refinement；
- stability；
- binding / interface quality；
- function / fitness；
- developability；
- phenotype；
- uncertainty。

### Meta / Control

- teacher competence；
- process verifier；
- compute allocation；
- acquisition score；
- calibrated confidence。

---

# Part X — 训练阶段

## 19. Stage Plan

### P0 — Dense Baseline + Systems Model

- 100M–500M research baseline；
- 1–3B dense baseline；
- profile sequence / residue / atom FLOPs；
- establish throughput model；
- frozen benchmark；
- task interference matrix。

**Gate:** baseline 可重复且系统瓶颈明确。

### P1 — Natural Multimodal Pretraining

- sequence；
- structure；
- complex；
- ligand；
- function annotation；
- retrieval objective。

**Gate:** representation/folding/function 基线达到预定水平。

### P2 — Representation + Geometry Capability Distillation

Teacher 只提供自己强项；引入 teacher competence weighting。

**Gate:** heterogeneous KD > uniform KD。

### P3 — Joint Generative KD + Cycle Consistency

- sequence–structure flow；
- trajectory KD；
- failed branch negative data；
- consistency loss。

**Gate:** joint model 对串联 pipeline 在质量或成本上有明确优势。

### P4 — Process Verifier

- intermediate-state dataset；
- endpoint rollout；
- multi-head value model；
- calibration。

**Gate:** verifier ranking 能预测最终 success，并优于简单 geometry score。

### P5 — Adaptive Test-time Search

- branch/prune；
- adaptive budget；
- verifier-guided rollout。

**Gate:** same FLOPs 优于 best-of-N，或 same success 显著降低 FLOPs。

### P6 — Adaptive Resolution + Mixture-of-Depths

先在 100M–500M 实验模型上完成。

**Gate:** 相同 quality 下 compute 明显下降，或相同 compute 下质量明显提升。

### P7 — Hierarchical Capability MoE

仅在前述方法证明有效后扩大 total parameters。

建议：

- 3B dense baseline；
- 8–15B dense-equivalent development model；
- 30–80B total sparse MoE 仅作为后续 scaling exploration；
- active parameters 初步控制在 6–15B 范围，最终由 scaling law 决定。

**Gate:** 等 active parameters 下显著优于 dense。

### P8 — Few-step Flow / Consistency Distillation

目标 8–16 sampling steps。

**Gate:** ≥95% full-step quality 且 generation cost 明显下降。

### P9 — Computational Preference Alignment

结合：

- oracle；
- verifier；
- teacher disagreement；
- physical plausibility；
- design diversity。

### P10 — Experimental Alignment + Active Learning

- pairwise preference；
- measured phenotype；
- acquisition model；
- experimental memory。

### P11 — Continual Capability Consolidation

- memory replay；
- general replay；
- capability regression；
- search trajectory consolidation；
- experimental dataset consolidation。

每个阶段默认使用 20–40% general replay 或等效 anchor；具体比例通过 retention ablation 决定，而不是固定教条值。

---

# Part XI — Loss 设计

## 20. Multi-objective Objective

总损失形式：

\[
L=
\lambda_{seq}L_{seq}
+\lambda_{geo}L_{geo}
+\lambda_{flow}L_{flow}
+\lambda_{KD}L_{KD}
+\lambda_{cycle}L_{cycle}
+\lambda_{proc}L_{process}
+\lambda_{pref}L_{preference}
+\lambda_{route}L_{routing}
+\lambda_{cost}L_{compute}
+\lambda_{ret}L_{retrieval}
\]

不建议长期使用完全静态 \(\lambda\)。

需要比较：

- static weighting；
- GradNorm；
- uncertainty weighting；
- PCGrad / gradient surgery；
- task-balanced batch；
- MoE isolation；
- shared/private layers。

### 20.1 Compute Regularization

对 adaptive compute controller：

\[
L_{compute}=\mathbb{E}[FLOPs(x)]/B_{target}
\]

或者 constrained optimization：

\[
\min L_{task}
\quad s.t.\quad
\mathbb{E}[FLOPs]\le B
\]

避免 router 退化为“所有位置都多算”。

---

# Part XII — 关键 Ablation

## 21. Architecture Ablation

必须至少包含：

- dense vs shared+private vs hierarchical MoE；
- single router vs hierarchical router；
- shared experts 数量；
- token vs residue vs atom routing；
- task-aware vs task-agnostic routing；
- uniform resolution vs adaptive resolution；
- uniform depth vs Mixture-of-Depths；
- MoE only vs Depth only vs Resolution only vs combined；
- fixed all-atom vs hierarchical coarse→backbone→atom；
- independent trunks vs shared workspace。

## 22. Distillation Ablation

- uniform teacher averaging；
- hard teacher selection；
- task-level competence；
- sample-level competence；
- teacher confidence only；
- external oracle calibrated competence；
- trajectory KD vs endpoint KD；
- success-only data vs success + failed branch。

## 23. Search Ablation

- no search；
- best-of-N；
- fixed-width beam / branch；
- verifier-guided search；
- adaptive compute search；
- final reward only vs process verifier；
- fixed scalar score vs Pareto search。

## 24. Continual / Experimental Ablation

- full fine-tuning；
- LoRA / adapter；
- experimental RAG only；
- RAG + periodic consolidation；
- random experiment selection；
- top-score selection；
- uncertainty sampling；
- disagreement sampling；
- multi-objective acquisition。

---

# Part XIII — 评估体系

## 25. 不使用单一总分

建立多层评估：

### 25.1 Capability Matrix

至少覆盖：

- monomer folding；
- complex prediction；
- sequence design；
- motif scaffolding；
- binder design；
- enzyme / active-site design；
- ligand-conditioned design；
- stability；
- function prediction；
- OOD family；
- compositional constraints。

### 25.2 Generalist Retention Score

对每次后训练、实验 alignment、新 expert 接入，报告：

- old-task regression；
- mean retention；
- worst-task retention；
- Pareto improvement。

### 25.3 Compute Efficiency

报告：

- training FLOPs；
- active parameters；
- tokens / atoms per second；
- latency；
- peak memory；
- generation steps；
- verifier calls；
- FLOPs / successful design；
- GPU-hours / validated design。

### 25.4 Experimental Efficiency

报告：

- experimental hit rate；
- best hit；
- median hit quality；
- diversity；
- information gain；
- validated designs / 96 experiments；
- dollars / validated design；
- days / validated design。

---

# Part XIV — 成功标准

## 26. 核心成功门

### Model quality

- 至少五类核心任务达到强 specialist 的 ≥90%；
- 至少两类任务超过当前 internal specialist baseline；
- OOD 与 compositional task 有明确 generalist advantage；
- experimental alignment 后旧能力回归受控。

### Adaptive compute

- 相同 quality：总 FLOPs 显著低于 uniform-compute baseline；或
- 相同 FLOPs：质量显著高于 uniform-compute baseline；
- adaptive resolution / depth 的 routing 可解释且不 collapse。

### Search

- verifier-guided adaptive search 优于固定 best-of-N 的 compute-quality frontier；
- process verifier 对终局 success 有稳定预测与 calibration。

### MoE

- 等 active parameters 下优于 dense；
- expert utilization 健康；
- capability specialization 可解释；
- 新 expert 接入不会造成不可接受旧任务回归。

### Experimental loop

- active learning 相比 top-score / random selection 提高 validated-hit-per-experiment；
- experimental memory 能在不 full retrain 的情况下改善后续相似任务；
- 多轮闭环中 success rate 或 Pareto frontier 持续改善。

---

# Part XV — 风险与对策

## 27. 主要风险

### 27.1 模型规模大于数据支撑

对策：

- 先扩数据和 active parameters；
- 用 scaling ablation 决定 total parameters；
- 不因为 MoE 可以做大就盲目扩大。

### 27.2 Router collapse

对策：

- group router；
- load balance；
- capacity audit；
- router entropy monitor；
- routing dropout；
- shared experts；
- per-modality quota。

### 27.3 Adaptive compute 退化成“全部多算”

对策：

- hard compute budget；
- FLOPs regularization；
- top-K routing；
- compute-quality Pareto evaluation。

### 27.4 Process verifier 被 proxy hacking

模型可能学会优化 verifier，而非真实物理/实验成功。

对策：

- multi-oracle；
- held-out oracle；
- adversarial negative trajectories；
- experimental calibration；
- verifier ensemble；
- periodically refresh verifier。

### 27.5 Teacher error propagation

对策：

- sample-dependent competence；
- disagreement tracking；
- external oracle；
- experimental calibration；
- low-confidence teacher output 不进入 hard target。

### 27.6 Geometry 成本占主导

对策：

- adaptive resolution；
- local attention；
- hierarchical atom representation；
- length/atom-aware packing；
- sparse pair representation；
- atom block selective execution。

### 27.7 Generalist tax / catastrophic forgetting

对策：

- shared/private architecture；
- expert isolation；
- replay；
- frozen anchor set；
- parameter-efficient experimental adaptation；
- periodic consolidation。

### 27.8 Experimental bias

实验数据通常来自模型自己推荐的分布，容易形成 selection bias。

对策：

- 强制 exploration quota；
- propensity / acquisition logging；
- random controls；
- batch effects 建模；
- assay uncertainty 建模。

### 27.9 IP / License

所有 teacher output、checkpoint、数据来源必须维护：

- source；
- license；
- derivative restriction；
- model version；
- generation date；
- dataset lineage。

---

# Part XVI — 开发优先级

## 28. 推荐优先级

### Tier 1 — 先做，决定路线是否值得继续

1. **Protein Process Verifier**；
2. **Verifier-guided Adaptive Test-time Search**；
3. **Adaptive Atom Resolution**；
4. **Mixture-of-Depths**。

原因：这四项能在 100M–500M 规模验证，不需要先承担 30B MoE 成本，并且最能证明真正的方法学价值。

### Tier 2 — 与主模型并行

5. Sample-dependent Teacher Competence Router；
6. Few-step Flow / Consistency Distillation；
7. Experimental Episodic Memory；
8. Multi-objective Active Learning。

### Tier 3 — scaling 后期

9. Full Hierarchical Capability MoE；
10. 30–80B total sparse model；
11. search-to-distillation continual flywheel；
12. large-scale experimental RL / policy optimization。

---

# Part XVII — 建议研发里程碑

## 29. M0 — 方法学原型

规模：100M–500M。

目标：

- Route 04-style joint flow baseline；
- process verifier；
- best-of-N vs verifier search；
- adaptive resolution prototype；
- Mixture-of-Depths prototype。

核心问题：

> 不扩大模型，adaptive computation 是否已经改变 compute-quality frontier？

若答案是否，则暂缓 Route 05 full scaling。

## 30. M1 — Generalist Prototype

规模：1–3B dense。

加入：

- natural multimodal pretraining；
- heterogeneous KD；
- teacher competence；
- process search；
- retrieval；
- early experimental memory。

## 31. M2 — Sparse Generalist

规模：8–15B dense-equivalent / sparse development model。

加入 hierarchical capability MoE。

要求：

- active-parameter efficiency 成立；
- specialist retention 成立；
- router specialization 成立。

## 32. M3 — Experimental Generalist

加入：

- active learning；
- preference alignment；
- experimental retrieval；
- periodic consolidation。

重点 KPI 从 computational benchmark 转向：

> validated design / experiment / dollar / day。

## 33. M4 — Scaling Exploration

仅当 M0–M3 全部出现清晰收益时，再探索：

- 30–80B total MoE；
- 6–15B active parameters；
- 更高 atom resolution；
- long protein / large complex；
- persistent experimental learning flywheel。

---

# Part XVIII — 预计效果与战略判断

## 34. 预计效果

Route 05 仍是长期上限最高、但工程与数据要求最高的路线。

相较原始 Hierarchical MoE 方案，新增 Adaptive Compute 后，项目不再依赖单一 scaling 假设，而形成三个可独立验证的增益来源：

1. **模型容量效率**：MoE / shared-private routing；
2. **空间与推理效率**：adaptive resolution / depth / search；
3. **数据与实验效率**：teacher competence / retrieval / active learning。

即使最终 30–80B sparse model 不成立，前两阶段产生的：

- Process Verifier；
- Adaptive Search；
- Adaptive Resolution；
- Teacher Competence Model；
- Experimental Memory；

仍然可以独立部署到 Route 03/04 和 BDA 平台，避免 Route 05 成为 all-or-nothing 研发赌注。

---

## 35. 最终技术叙事

不建议将项目描述成：

> “将多个优秀蛋白质模型蒸馏成一个更大的通用模型。”

建议统一描述为：

> **构建一个能够动态分配模型容量、空间分辨率、推理计算和实验预算的通用蛋白质设计模型，并通过过程级监督、异构专家学习、检索式实验记忆和闭环主动学习，在有限算力与实验成本下持续提升设计成功率。**

核心公式化概念：

\[
\boxed{
Adaptive\ Resolution
+
Adaptive\ Depth
+
Adaptive\ Experts
+
Adaptive\ Search
+
Adaptive\ Experiment
}
\]

长期学习飞轮：

\[
\boxed{
Search
\rightarrow
Distill
\rightarrow
Experiment
\rightarrow
Learn
}
\]

这应作为 Route 05 的核心技术创新与后续专利 / 论文组织主线。
