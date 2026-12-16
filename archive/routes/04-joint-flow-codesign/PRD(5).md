# Route 04 PRD — Joint Sequence–Structure Flow + Adaptive Protein Reasoning

> **历史长版研究稿：不是当前执行 PRD。请以同目录 [PRD.md](PRD.md) 和项目 [Route 03–10 路线图](../../prd/09-Route03至10创新项目路线图.md) 为准。**

> 版本：v0.2  
> 更新：2026-08-30  
> 定位：以联合 sequence–structure flow 为生成核心，进一步引入异构专家路由蒸馏、动态计算分配、过程验证器、搜索摊销式自改进和少步生成，目标不是单纯扩大参数量，而是提高“每单位计算/每次实验得到成功蛋白”的效率。

---

## 0. Executive Summary

传统蛋白生成系统通常由 backbone generation → inverse folding → refolding/verifier 串联构成。各模块分别拟合不同条件分布，容易出现 backbone 本身可生成但难以找到可折叠序列、序列与目标结构不一致、功能约束在模块之间逐级损失等问题。Route 04 的基本假设仍然是：直接学习 sequence 与 structure 的联合分布，可以提高 sequence–structure consistency，并以一个模型支持 co-design、inverse folding、forward folding 与条件生成。

但仅仅实现 joint sequence–structure flow 已不足以构成强创新。MultiFlow 已经证明连续结构 flow 与离散 sequence flow 可以联合进行蛋白 co-design；FrameFlow 已经证明 SE(3) flow matching 可以用显著更少的采样步数完成 backbone generation。因此本路线的主要创新不应表述为“首次联合生成”或“首次使用 flow matching”，而应聚焦于以下四个核心问题：

1. **异构教师知识如何有效合并，而不是简单平均蒸馏。** RFD3/RFdiffusion、ProteinMPNN/LigandMPNN、folding model、PLM、energy/function predictor 对不同任务、不同残基、不同噪声时间点具有不同可靠性，应由模型学习何时相信哪个 teacher。
2. **计算量如何动态分配。** 当前蛋白 flow/diffusion 对不同蛋白、残基和时间步基本使用固定计算预算，但 rigid core、flexible loop、interface、active site 的困难程度完全不同。模型应学习对难区域多算、简单区域少算。
3. **昂贵 verifier/search 如何反哺 generator。** 当前通常是 generate → filter，generator 并没有真正吸收 verifier 的判断。应构建 generate → verify → search → distill 的闭环，让搜索得到的更优分布重新蒸馏回 generator。
4. **如何把高质量多步生成压缩成少步生成。** 借鉴 progressive/consistency distillation，把 50–100+ NFE 的 joint flow 压缩到 8–16 NFE，最终以“successful designs / GPU-hour”而不是只以单个 benchmark quality 衡量模型。

因此，本路线的目标模型暂称 **Protein Reasoning Flow (PRF)**：

```text
Condition
(sequence / motif / fixed residue / length / function / partner)
        │
        ▼
Condition Encoder
        │
        ▼
Residue + Pair Representation
        │
        ▼
Geometry-aware Router
        │
        ├── shared experts / geometry experts / interface experts / function experts
        │
        ▼
Shared multimodal trunk
        │
        ├── SE(3) geometry vector field
        └── discrete sequence CTMC / flow
        │
        ▼
Joint sequence–structure trajectory
        │
        ▼
Process Verifier / uncertainty estimator
        │
        ├── accept / early exit
        ├── allocate more compute
        └── branch / search / repair
        │
        ▼
Improved samples
        │
        ▼
Search / preference / consistency distillation
```

核心评价函数从传统的“模型质量”升级为：

\[
\text{Successful Design Efficiency}
=
\frac{\#\text{verified successful designs}}{\text{GPU hours}}
\]

最终商业/湿实验评价进一步使用：

\[
\text{Cost Per Hit}
=
\frac{\text{GPU cost}+\text{synthesis cost}+\text{assay cost}}
{\#\text{experimentally validated hits}}
\]

---

## 1. 产品/研究目标

### 1.1 Primary Goal

构建一个统一蛋白生成模型，在相同或更低推理成本下，相比传统 backbone generator + inverse folding + refold pipeline：

- 提高 sequence–structure consistency；
- 提高有效候选比例；
- 降低达到同等成功率所需的 NFE/GPU 时间；
- 能够接受 motif/fixed residue/length 等组合条件；
- 能够从多个 specialist teacher 吸收知识，而不出现明显 catastrophic interference；
- 能通过 verifier/search/post-training 持续改进，而不必每次重新预训练。

### 1.2 Secondary Goal

建立一个可扩展的生成核心，后续接入：

- complex/interface design；
- all-atom side-chain generation；
- ligand/enzyme active-site conditioning；
- binding/stability/developability preference alignment；
- active-learning + wet-lab DBTL 闭环。

### 1.3 Non-goals（v0）

v0 不追求：

- 替代 AlphaFold 类 predictor 并宣称 folding SOTA；
- 一次性支持所有 complex、ligand、enzyme、antibody、membrane protein；
- 直接从自然语言端到端生成功能蛋白；
- 用 verifier filtering 制造“表面成功率”；
- 单纯依靠参数规模扩张获得结果。

---

## 2. 现有技术边界：哪些不是本项目的创新

为了避免论文和 BP 过度 claim，本项目明确区分“已有基础”与“本项目创新”。

### 2.1 已有基础

**Joint sequence–structure flow 已有。** MultiFlow 将离散 sequence flow 与连续结构 flow 结合，用于蛋白 sequence–structure co-design。因此本项目不能把“联合序列结构生成”本身作为首要 novelty。

**SE(3) flow matching 已有且已证明效率优势。** FrameFlow 将 FrameDiff 改写为 SE(3) flow matching，并报告约 5× 更少 sampling timesteps 与更高 designability。说明“更直的生成路径 → 更少 NFE”在蛋白 backbone generation 中已有直接证据。

**Protein MoE 已有。** AIDO.Protein 证明 sparse MoE 可以用于大规模 protein language model；因此“使用 MoE”本身不是创新。

**Multi-teacher protein KD 已有。** MTDP 等工作已经证明 protein embedding 多教师蒸馏能够明显降低计算成本，因此“multi-teacher distillation”本身也不是创新。

**Protein preference optimization 已有。** ProteinDPO 已在 2026 年正式发表于 Nature Methods，证明实验 fitness preference 可以用于结构条件 protein LM 的 DPO。因此“第一次将 DPO 用于蛋白”不是可用 claim。

**Protein latent/all-atom generation 已有。** PLAID 等工作已经在 pretrained structure-predictor latent 中进行 sequence/all-atom generation。因此“latent diffusion”本身也不能作为主创新。

### 2.2 本项目真正应 claim 的 novelty

候选 claim 应聚焦：

1. **Heterogeneous Specialist Routed Distillation**：在 residue × task × diffusion/flow time 粒度动态选择不同 scientific teachers，而非固定权重融合。
2. **Protein-specific Adaptive Test-Time Compute**：同时在 protein、residue、layer、flow time/step 四个维度动态分配计算。
3. **Process Verifier for Protein Generative Trajectories**：在生成中间态预测最终 design success，并用于 early exit、trajectory pruning、branching 与 repair。
4. **Search-Amortized Self-Improvement**：将 verifier-guided search 产生的优质 trajectory/样本重新蒸馏进 generator，使昂贵搜索能力逐代 amortize 回单次推理。
5. **Joint Sequence–Structure Consistency Distillation**：同时压缩连续 SE(3) trajectory 与离散 sequence trajectory，并显式保持两模态 coupling。
6. **Functional-region Adaptive Resolution（v1/v2）**：全局 coarse、功能区域 fine-grained/all-atom 的 foveated generation，而不是全蛋白固定分辨率。

---

## 3. v0 范围

- 单链；
- 长度 50–400 aa；
- backbone residue frame + amino-acid sequence；
- unconditional co-design；
- inverse folding；
- forward folding 作为 auxiliary modality task，而不是主打 predictor；
- motif scaffolding 作为第一个条件生成任务；
- fixed residues / length / motif mask；
- routed multi-teacher KD；
- process verifier prototype；
- adaptive NFE / early exit prototype；
- 先做到 16–32 step 稳定采样，再挑战 8-step consistency-distilled student。

v0 不同时支持全原子 ligand/enzyme 和多链，避免验证变量过多。

---

## 4. 表示（Representation）

### 4.1 Structure

每个 residue 使用 local frame：

\[
F_i=(R_i,t_i),\quad R_i\in SO(3),\quad t_i\in\mathbb{R}^3
\]

结构状态：

\[
X=(F_1,\dots,F_L)
\]

主干网络显式维持 SE(3) equivariance/invariance。v0 不直接生成所有 side-chain atoms。

### 4.2 Sequence

\[
S=(s_1,\dots,s_L),\quad s_i\in\mathcal A\cup\{MASK/UNK\}
\]

其中 \(|\mathcal A|=20\)。使用 discrete CTMC / discrete flow 或等价 categorical flow。

### 4.3 Pair

Pair representation 至少包含：

- relative residue index；
- frame-relative translation；
- relative orientation；
- distance basis / RBF；
- motif/fixed residue pair flags；
- optional contact/interface prior；
- teacher disagreement / uncertainty summary（后期阶段）。

优先测试现代 PairFormer-like trunk 与轻量 IPA/SE(3)-equivariant block 的组合。

### 4.4 Condition

统一 condition schema：

```text
length
motif_mask
motif_frames
fixed_sequence_mask
fixed_residue_identity
observed_sequence_mask
observed_structure_mask
optional task token
```

v1 再加入：

```text
partner chain
ligand graph / coordinates
functional class
active-site constraints
surface/interface constraints
```

---

## 5. 基础生成模型

### 5.1 Joint Flow Objective

对结构：

\[
\frac{dX_t}{dt}=v_\theta(X_t,S_t,t,C)
\]

对 sequence：使用 discrete transition process：

\[
q_t(S_t|S_0)
\]

模型同时预测 sequence transition/logits 与 geometry vector field。

共享 trunk：

\[
H,Z=f_\theta(X_t,S_t,C,t)
\]

输出：

\[
v_X=g_X(H,Z),\qquad q_S=g_S(H,Z)
\]

核心要求是 sequence 和 structure 必须在共享 residue/pair representation 中双向交互，而不是两个几乎独立 head。

### 5.2 Modality Dropout / Task Unification

训练时随机选择 observed modality：

- none observed → co-design；
- structure observed → inverse folding；
- sequence observed → folding-like task；
- partial structure/sequence observed → inpainting / motif scaffolding。

避免从第一天同时混合所有任务。采用 curriculum：

1. unconditional joint generation；
2. inverse folding；
3. sequence-conditioned structure；
4. partial observation；
5. motif conditioning。

---

# 6. Innovation A — Heterogeneous Specialist Routed Distillation

## 6.1 问题

简单 multi-teacher distillation：

\[
\mathcal L_{KD}=\sum_j\lambda_j\mathcal L_j
\]

默认所有 teacher 对所有样本、所有 residue、所有 timestep 的价值固定。这对蛋白设计并不合理。

例如：

- ProteinMPNN 更适合固定 backbone 下的 sequence conditional；
- RFD3/RFdiffusion 类 teacher 更擅长 geometry/conditional generation；
- PLM 更擅长 sequence prior/evolutionary plausibility；
- folding teacher 更适合 sequence→structure consistency；
- ligand/interface specialist 只在局部 functional region 有明显价值。

因此需要学习：**当前状态应该向谁学习。**

## 6.2 Router

对 residue \(i\)、teacher \(j\)：

\[
w_{ij}=\operatorname{softmax}_j r_\phi(h_i,z_i,c,t,u_j)
\]

其中：

- \(h_i\)：residue hidden state；
- \(z_i\)：局部 pair/geometry summary；
- \(c\)：task/condition；
- \(t\)：flow time；
- \(u_j\)：teacher uncertainty/confidence。

满足：

\[
\sum_j w_{ij}=1
\]

KD：

\[
\mathcal L_{rKD}=
\sum_i\sum_jw_{ij}D(T_j(i),S_\theta(i))
\]

### 6.3 蒸馏层级

不只蒸最终 output，分四层：

1. **Output distillation**：amino-acid logits / geometry target；
2. **Representation distillation**：residue embeddings；
3. **Pair distillation**：contact/interface/pair representation；
4. **Trajectory distillation**：不同 \(t\) 上的 denoised state / vector field。

建议：

\[
\mathcal L_{KD}=
\lambda_oL_{out}
+\lambda_hL_{hidden}
+\lambda_zL_{pair}
+\lambda_tL_{traj}
\]

其中 hidden/pair KD 必须配 projection head，避免 teacher/student representation dimensionality 强绑定。

## 6.4 Teacher-on-Demand

为了降低 teacher inference 成本，训练不必对所有样本调用所有 teacher。

定义 disagreement/uncertainty：

\[
U(x)=\operatorname{Disagree}(T_1,\dots,T_k)
\]

策略：

```text
low U    -> cheap/default teacher only
medium U -> 2–3 relevant teachers
high U   -> full specialist ensemble / expensive teacher
```

这使 teacher compute 变成可学习/可预算的资源。

## 6.5 防止 router collapse

增加：

- load-balancing loss；
- router entropy regularization；
- teacher dropout；
- per-task minimum routing quota（训练早期）；
- stop-gradient teacher uncertainty；
- delayed router unfreezing。

\[
L_{balance}=\sum_j(\bar w_j-1/K)^2
\]

最终可以逐渐减少 balance 强度，让真正的 specialization 出现。

## 6.6 核心实验

对比：

1. no KD；
2. single best teacher；
3. fixed-weight multi-teacher；
4. sample-level router；
5. residue-level router；
6. residue + timestep router；
7. uncertainty-aware teacher-on-demand。

Primary：同 GPU budget 下的 designability / refold consistency / motif success。

Secondary：teacher query cost、router entropy、teacher specialization heatmap、gradient conflict。

---

# 7. Innovation B — Adaptive Protein Compute

## 7.1 核心假设

蛋白不同区域的计算难度高度异质：

- rigid core：低 entropy、低 uncertainty；
- flexible loop：高 conformational uncertainty；
- interface/active site：局部几何误差的功能代价高；
- motif-fixed region：约束强，但与 scaffold 的 compatibility 可能难。

固定深度、固定 NFE 是浪费。

## 7.2 Residue-level Mixture-of-Depths

每层预测 routing score：

\[
a_i^{(l)}=r_{depth}(h_i^{(l)},u_i,c,t)
\]

每层仅处理 top-k 或满足阈值的 residue，其余 residue bypass expensive attention/MLP/geometry block。

v0 建议使用 **fixed capacity top-k**，因为：

- GPU batch shape 可预测；
- 比完全动态 graph 更容易优化；
- 可以直接比较等 FLOPs baseline。

输入特征可包含：

- sequence entropy；
- geometry update norm；
- local clash score；
- motif distance；
- solvent exposure estimate；
- teacher disagreement；
- process verifier uncertainty。

## 7.3 Adaptive Flow Step / Early Exit

每步计算 clean-state estimate：

\[
\hat X_0^{(t)},\hat S_0^{(t)}
\]

定义收敛指标：

\[
\Delta_t=
\alpha d_{SE(3)}(\hat X_0^{(t)},\hat X_0^{(t-1)})
+\beta D_{KL}(\hat p_S^{(t)}||\hat p_S^{(t-1)})
\]

若：

\[
\Delta_t<\epsilon
\]

且 verifier confidence 高，则 early exit。

如果：

- \(\Delta_t\) 高；
- verifier uncertainty 高；
- constraint violation 高；

则继续更多步或降低 integration step size。

## 7.4 Compute Budget Controller

最终希望显式输入 compute budget：

\[
B\in\{low,medium,high\}
\]

模型学习：

\[
p(x|c,B)
\]

从而形成类似：

```text
screening mode: 8–16 NFE
standard mode: 24–32 NFE
high-quality mode: 48–64 NFE + search
```

用户可以在成本和质量之间交易，而不是每次固定走完整 pipeline。

## 7.5 成功标准

在 matched quality 下：

- wall-clock ↓ ≥25%；或
- NFE ↓ ≥30%；或
- successful designs / GPU-hour ↑ ≥30%。

如果只是理论 FLOPs 降低但 wall-clock 不降低，则不能视为成功。

---

# 8. Innovation C — Process Verifier

## 8.1 Final Verifier 的局限

传统 verifier 只计算：

\[
V(X_0,S_0)
\]

只能在整个 trajectory 完成后淘汰失败样本，前面算力已经浪费。

## 8.2 Process Verifier 定义

训练：

\[
V_\psi(X_t,S_t,t,C)
\rightarrow
P(\text{final success}|X_t,S_t,t,C)
\]

目标 success 可根据任务定义：

- co-design：independent refold scRMSD < threshold；
- motif：motif RMSD + global designability；
- inverse folding：refold consistency；
- 后期：binding/stability/developability composite。

训练数据来自：

1. generator 的完整 trajectories；
2. 对每条 trajectory 保存中间 states；
3. 最终用 independent verifier 给 success label；
4. 将最终标签回传至中间状态。

可以进一步学习 expected reward：

\[
V_\psi(x_t)=\mathbb E[R(x_0)|x_t]
\]

而不是二分类。

## 8.3 用途

### Early pruning

低 success probability trajectory 提前停止。

### Dynamic compute

不确定但仍有潜力的 trajectory 增加计算。

### Branching

对高价值高不确定状态复制多个后续 trajectory。

### Local repair

若 verifier 能定位 residue-level risk：

\[
r_i=V_{residue}(h_i)
\]

只重采样局部区域，而不是全蛋白重新生成。

## 8.4 防止 verifier exploitation

必须：

- 使用 independent frozen refolding/evaluation model；
- hold-out verifier；
- verifier ensemble；
- 对高 verifier score 样本做人类/物理检查；
- benchmark 必须报告“生成器本身质量”与“filter 后质量”；
- 搜索时限制 reward model 与最终评估模型完全同源。

否则非常容易 reward hacking。

---

# 9. Innovation D — Generate → Verify → Search → Distill

## 9.1 核心思想

传统：

```text
Generator -> N samples -> verifier -> top K
```

本项目：

```text
Generator G_k
    -> adaptive sampling/search
    -> verifier
    -> improved distribution q_k
    -> distill / preference train
    -> Generator G_{k+1}
```

使昂贵 search 的知识逐渐 amortize 回 generator。

## 9.2 Search Distribution

概念上：

\[
q(x|c)\propto p_G(x|c)\exp(\beta R(x,c))
\]

实际实现不要求显式归一化，可使用：

- best-of-N；
- beam-style trajectory branching；
- diverse verifier tree search；
- local repair；
- resampling hard residues；
- preference pair construction。

v0 先比较 best-of-N 与简单 branching，不立即实现复杂 MCTS。

## 9.3 Search Distillation

从搜索产生：

```text
(condition, original trajectory, improved trajectory, final reward)
```

有三种学习方式：

### SFT/behavior cloning

只训练 improved trajectory / top samples。

### Pairwise preference

构造：

\[
(x^+,x^-)
\]

让模型偏向搜索后的候选。

### Trajectory distillation

匹配搜索过程中更好的 denoising/vector-field direction。

长期目标：

\[
G_0\rightarrow G_1\rightarrow G_2\rightarrow G_3
\]

每代在固定 inference budget 下质量提高，或达到同质量所需 search budget 下降。

## 9.4 必须验证是否真的“学会了”

不能只证明 search 后结果更好。必须测试：

- G1 无 search 是否优于 G0；
- G2 无 search 是否优于 G1；
- 相同 compute budget 下是否逐代改善；
- OOD task 上是否保留改进；
- diversity 是否被 reward collapse 破坏。

---

# 10. Innovation E — Joint Sequence–Structure Consistency Distillation

## 10.1 目标

把高质量 teacher sampler：

```text
64/100 steps
```

逐级压缩为：

```text
32 -> 16 -> 8 steps
```

v0 不把 1–4 step 作为硬目标，先保证 8–16 step 的稳定性。

## 10.2 Geometry Consistency

对两个 trajectory time：

\[
t>t'
\]

要求两者预测一致 clean structure：

\[
L_{geom-cons}
=
d_{SE(3)}(\hat X_0^{t},\operatorname{sg}(\hat X_0^{t'}))
\]

平移与旋转分开加权，rotation 使用 geodesic distance，而不是直接欧氏坐标 MSE。

## 10.3 Sequence Consistency

\[
L_{seq-cons}
=
D_{KL}
\left(
\hat p(S_0|S_t)
\parallel
\operatorname{sg}(\hat p(S_0|S_{t'}))
\right)
\]

## 10.4 Cross-modal Coupling

只做两个 consistency loss 可能导致 sequence 和 structure 各自收敛但互不一致。因此增加：

\[
L_{coupling}
=
L_{refold}
+L_{inverse-fold}
+L_{pair-consistency}
\]

其中 independent refold loss 仅在部分 batch/后期阶段调用，控制成本。

总 consistency loss：

\[
L_{cons}
=
\lambda_gL_{geom-cons}
+\lambda_sL_{seq-cons}
+\lambda_cL_{coupling}
\]

## 10.5 Go/No-Go

8–16 step student 必须满足：

- designability 相对 full-step teacher 下降 <5–10% relative；
- motif success 无灾难性下降；
- diversity/novelty 不明显 collapse；
- wall-clock speedup ≥2×；
- 每 GPU-hour verified success 明显提高。

否则保持 16–32 steps，不为了 headline 强行做 4-step。

---

# 11. Innovation F — Geometry-aware / Physical-Regime MoE（可选 v1）

普通 MoE 不是 novelty。本项目如果使用 MoE，必须体现 protein-specific specialization。

候选 experts：

```text
E_general
E_core
E_loop
E_interface
E_motif
E_functional-site
```

Router：

\[
p(E_j|h_i,z_{ij},t,c)
\]

早期可以用弱监督引导 specialization：

- DSSP；
- SASA/core-surface；
- interface mask；
- motif mask；
- ligand distance（v1）。

后期逐步取消人工标签，让 router 自主形成 regime。

是否值得做取决于 Route 04 trunk scaling 结果；100–300M 阶段不一定需要 MoE，先证明 routed teacher/adaptive compute 的收益。

---

# 12. Innovation G — Functional-region Adaptive Resolution（v1/v2）

## 12.1 思路

借鉴 multigrid / coarse-to-fine 数值方法：蛋白不同尺度的问题不需要一直在最高分辨率解决。

层级：

```text
global topology
 -> secondary-structure packing
 -> residue frame
 -> backbone atom
 -> side-chain / all atom
 -> functional-site local refinement
```

v1 目标不是对整个 400 aa 蛋白全程 all-atom flow，而是：

- 全局使用 residue frame；
- active site / interface / motif neighborhood 升级 all-atom；
- 最后局部与全局 joint refinement。

称为 **Foveated Protein Generation**。

## 12.2 为什么值得做

功能高度局部化，但全蛋白 all-atom computation 非常贵。若 250 aa enzyme 只有 30–60 aa pocket/second shell 需要最高分辨率，则动态 resolution 有机会显著降低 attention/pair/all-atom update 的成本。

## 12.3 风险

- 局部和全局能量耦合不能完全拆开；
- active region 的定义可能依赖生成后的 structure；
- coarse stage 的错误可能无法通过 local refinement 修复。

因此该模块放到 backbone+sequence v0 稳定以后。

---

# 13. Preference / Experimental Post-training（v1）

ProteinDPO 已证明实验 fitness preference 对蛋白生成模型有价值，因此本项目不 claim DPO 首创，而是研究 **multi-objective multimodal flow alignment**。

目标 reward vector：

\[
R(x)=
[
R_{stability},
R_{binding},
R_{activity},
R_{solubility},
R_{aggregation},
R_{expression},
R_{novelty}
]
\]

不要仅固定 scalar：

\[
R=\sum_i\lambda_iR_i
\]

更推荐把 preference weight 作为 condition：

\[
p_\theta(x|c,w)
\]

让同一模型生成不同 Pareto trade-off。

Flow preference prototype 可考虑基于 trajectory error/ranking 的 pairwise objective，但需要单独方法学验证，不在 v0 主干中硬耦合。

---

# 14. Active Learning / Wet-lab 闭环（v2）

最终选实验候选不只选 top reward。使用 acquisition：

\[
A(x)=\mu(x)+\beta\sigma(x)+\gamma N(x)
\]

其中：

- \(\mu\)：predicted fitness；
- \(\sigma\)：uncertainty；
- \(N\)：novelty/diversity。

多目标可进一步用 Pareto/EHVI 类方法。

实验 batch 分为：

```text
60–70% exploit: high predicted fitness
20–30% explore: high uncertainty
10–20% novelty/control
```

实验结果进入 preference/verifier/reward model，再形成下一轮 DBTL。

---

# 15. 总损失函数

v0 full model：

\[
\mathcal L=
\mathcal L_{flow}^{geom}
+\lambda_s\mathcal L_{flow}^{seq}
+\lambda_{cycle}\mathcal L_{cycle}
+\lambda_{KD}\mathcal L_{routedKD}
+\lambda_{cons}\mathcal L_{consistency}
+\lambda_v\mathcal L_{verifier}
+\lambda_b\mathcal L_{balance}
\]

注意：不是从第一天全部打开。

建议 curriculum：

```text
Phase A: joint flow only
Phase B: cycle/refold
Phase C: fixed-weight KD
Phase D: routed KD
Phase E: process verifier
Phase F: adaptive compute
Phase G: search distillation
Phase H: consistency/few-step distillation
```

每个阶段都必须冻结上一阶段 benchmark，避免无法判断收益来源。

---

# 16. 数据

## 16.1 Core structure data

- PDB 单链结构；
- 时间切分；
- sequence identity clustering；
- structure similarity leakage 检查；
- 50–400 aa 为 v0 主区间。

## 16.2 Natural vs synthetic

分层标记：

```text
natural experimental
high-confidence predicted
teacher-generated
perturbed/hard negative
```

训练时保留 source token 或 sampling weight，避免 synthetic data 覆盖 natural distribution。

## 16.3 Multi-sequence / uncertainty

同一 backbone 不强制只存在一个 sequence label。可利用：

- homologs；
- MPNN samples；
- sequence ensembles；
- DMS/fitness data（后期）。

避免把 inverse folding 错误学成单标签分类。

## 16.4 Trajectory dataset

从 teacher/student sampler 保存：

```text
condition
x_t / s_t
t
teacher prediction
student prediction
final x_0 / s_0
final verifier score
success/failure
compute used
```

这是 process verifier 与 search distillation 的关键新数据资产。

---

# 17. 训练路线图

## Stage 0 — Reproduction

目标：复现 MultiFlow 或等价 joint baseline。

要求：

- frozen evaluation suite；
- 数据 split 固定；
- 能稳定复现 co-design；
- 建立 NFE/wall-clock/VRAM profiling。

Go：质量与公开 baseline 同量级。

## Stage 1 — Modern trunk

替换/升级 residue/pair trunk。

只允许改变 architecture，不加 KD/search。

Go：至少一个 primary metric 提升且 wall-clock 不恶化 >20%。

## Stage 2 — Cycle / Independent Refold Consistency

加入 sequence↔structure cycle。

重点观察是否真正降低 sequence–structure mismatch。

## Stage 3 — Specialist KD

先 fixed teacher，再 routed teacher。

优先 teacher：

```text
structure generator teacher
ProteinMPNN/LigandMPNN-like sequence teacher
independent structure predictor
protein LM / sequence prior
```

不要一开始接十几个 teacher。

## Stage 4 — Process Verifier

收集完整 trajectory → final success 数据。

先做 offline classification/regression，再用于 early pruning。

## Stage 5 — Adaptive Compute

先 adaptive early exit，再 residue-level depth routing。

原因：early exit 工程风险低、收益容易量化。

## Stage 6 — Search + Search Distillation

先 best-of-N/branching；证明 G1 在无搜索下优于 G0。

## Stage 7 — Few-step Distillation

32 → 16 → 8 steps。

## Stage 8 — Motif / richer conditioning

在主生成器稳定后扩大条件任务。

## Stage 9 — Complex / all-atom / ligand

只有 v0 在效率和一致性上明确胜出才进入。

---

# 18. 关键对照实验

必须包含：

1. MultiFlow reproduction；
2. backbone generator + ProteinMPNN pipeline；
3. Route 03 同参数量 distilled student；
4. sequence-only specialist；
5. structure-only specialist；
6. joint model without KD；
7. fixed-weight KD；
8. routed KD；
9. fixed compute；
10. adaptive compute；
11. final verifier only；
12. process verifier；
13. search without distillation；
14. search + distillation；
15. full-step vs 32/16/8-step student。

不要一次只报“full model vs old baseline”，否则无法证明创新模块的因果贡献。

---

# 19. Evaluation

## 19.1 Quality

### Co-design

- designability；
- independent refold scRMSD；
- sequence–structure consistency；
- novelty；
- diversity；
- sequence recovery 仅作参考，不作为生成主目标。

### Inverse folding

- sequence recovery；
- independent refold consistency；
- structural preservation；
- sequence diversity。

### Motif scaffolding

- motif RMSD；
- whole-protein designability；
- motif placement success；
- successful scaffolds / compute。

## 19.2 Efficiency

必须新增：

### Successful Design Efficiency

\[
E_{success}=\frac{N_{verified\ success}}{GPU\ hours}
\]

### Compute@TargetSuccess

达到固定 success rate，例如 50%、70%，需要多少：

- NFE；
- GPU-seconds；
- sampled candidates。

### Teacher Cost

\[
C_{teacher}=\frac{\text{teacher GPU-hours}}{\text{student training examples}}
\]

比较 full ensemble 与 teacher-on-demand。

### Search Amortization Ratio

\[
A=\frac{\text{quality gain retained by }G_{k+1}\text{ without search}}
{\text{quality gain from search on }G_k}
\]

越高说明 search knowledge 越成功地被蒸馏回 generator。

### WetLabEfficiency（后期）

\[
\frac{\#experimental\ hits}{\#synthesized\ designs}
\]

### CostPerHit

\[
\frac{compute+synthesis+assay}{experimental\ hits}
\]

---

# 20. 规模实验

至少：

```text
100M
300M
~1B
```

两个以上 scale points 必须出现稳定趋势，才继续更大规模。

每个规模记录：

- training FLOPs；
- GPU-hours；
- tokens/residues processed；
- final validation loss；
- designability；
- successful designs/GPU-hour；
- scaling of inference NFE；
- router specialization。

核心问题不是“参数越大是否越好”，而是：

\[
\text{Quality}=f(\text{train compute},\text{test compute})
\]

需要画二维 frontier，而不是单独 scaling curve。

---

# 21. Go / No-Go

## 21.1 进入 routed KD 的条件

- joint baseline 稳定；
- frozen benchmark 可重复；
- teacher outputs 可缓存或按需产生；
- simple KD 有正收益或至少可解释。

## 21.2 进入 adaptive compute 的条件

- process uncertainty 与 final success 有可测相关性；
- 生成 trajectory 中存在可提前区分的失败样本；
- wall-clock profiling 显示 routing overhead 可控。

## 21.3 进入 search-distill 的条件

- verifier 在 held-out 数据上具有足够区分能力；
- search 确实能产生显著高于 base generator 的候选；
- diversity 不因 verifier 迅速 collapse。

## 21.4 进入 all-atom / complex 的条件

同时满足：

- co-design 在冻结测试上优于复现基线；
- 至少一个任务优于两阶段 pipeline；
- sequence/geometry 无灾难性模态失衡；
- adaptive/few-step 路径带来真实 wall-clock 或 cost-per-success 优势；
- 100M→300M→1B 中至少两个规模点显示稳定增益。

## 21.5 停止条件

以下任一长期出现即暂停该分支：

- 统一模型持续落后 specialists，且没有 OOD/成本优势；
- 所有收益只来自 verifier filtering；
- router collapse 到单一 teacher/expert；
- adaptive compute 只降 theoretical FLOPs，不降 wall-clock；
- search-distill 后 base generator 无提升；
- 8/16-step distillation 导致明显 mode collapse；
- all-atom 前 backbone/sequence baseline 仍不稳定。

---

# 22. 风险与缓解

## Risk 1：Gradient conflict

sequence、geometry、KD、verifier objective 相互冲突。

缓解：

- curriculum；
- gradient cosine monitoring；
- loss normalization；
- PCGrad/GradNorm 作为实验对照，而不是默认复杂化；
- 分阶段解冻。

## Risk 2：Teacher bias inheritance

student 继承 teacher 的盲点。

缓解：

- heterogeneous teachers；
- teacher dropout；
- independent evaluator；
- natural data anchor；
- OOD benchmark。

## Risk 3：Router collapse

缓解：balance loss + teacher dropout + warm-up + specialization diagnostics。

## Risk 4：Verifier hacking

缓解：独立 verifier / hold-out / ensemble / final external evaluation。

## Risk 5：Search destroys diversity

缓解：novelty/diversity term、Pareto selection、diverse branching、KL/reference regularization。

## Risk 6：Dynamic routing GPU 利用率差

缓解：优先 fixed-capacity top-k、bucketed NFE、batch 内相似 budget grouping。

## Risk 7：Few-step student 失去几何细节

缓解：先 32→16，再 8；rotation/translation 分开；保留 local refinement steps。

---

# 23. 推荐开发优先级

### Tier 1：必须做

1. 强 joint baseline；
2. cycle/refold consistency；
3. routed heterogeneous specialist KD；
4. process verifier；
5. adaptive early exit；
6. search → distill；
7. 16/8-step consistency distillation；
8. efficiency-first benchmark。

### Tier 2：在 Tier 1 有结果后做

- residue-level Mixture-of-Depths；
- physical-regime MoE；
- multi-objective preference alignment；
- richer motif/functional conditioning。

### Tier 3：中长期

- complex；
- all-atom；
- ligand/enzyme；
- foveated adaptive resolution；
- wet-lab active-learning loop。

---

# 24. 论文拆分建议

如果路线顺利，不必把所有创新塞进一篇。

### Paper A — Routed Specialist Distillation for Joint Protein Generation

主问题：多种异构 scientific teachers 能否被一个 joint generator 有效吸收？

核心：residue/timestep router + teacher-on-demand + multimodal KD。

### Paper B — Adaptive Test-Time Compute for Protein Flow Models

主问题：蛋白生成是否需要固定 NFE/固定深度？

核心：process verifier + early exit + residue compute routing。

### Paper C — Search-Amortized Self-Improving Protein Generators

主问题：昂贵 verifier/search 能否蒸馏回 generator？

核心：G0→search→G1→search→G2，比较无搜索 base generator 的逐代改善。

### Paper D — Few-Step Joint Sequence–Structure Flow

主问题：能否将 joint continuous/discrete trajectory 压缩到 8–16 steps，同时保持 coupling？

这样每个创新都能独立验证，而不是依赖一个庞大系统才能成立。

---

# 25. 预期效果与最小成功定义

短期不要求统一模型全面超过所有 top specialists。最小成功应定义为以下任意两项成立：

1. 相同 compute 下，joint model 在 co-design/motif 上优于两阶段 pipeline；
2. 相同质量下，adaptive/few-step 推理降低 ≥30–50% 实际生成成本；
3. routed KD 相比固定 multi-teacher KD 提高主要指标并降低 teacher query cost；
4. process verifier 能在早期 trajectory 上预测明显失败并减少浪费计算；
5. search-distilled G1 在**不搜索**时明显优于 G0；
6. 8–16 step student 保留大部分 full-step teacher 的质量；
7. 在 OOD length/motif/topology 上表现出比 specialist pipeline 更好的鲁棒性。

真正高价值成功则是：

> 同一个模型通过动态专家知识、动态 test-time compute 和搜索蒸馏，在固定 GPU/实验预算下持续提高 verified hit rate，并能够扩展到 motif、interface、ligand 与实验反馈。

这比“训练一个更大的蛋白 foundation model”更接近一个可持续扩展的技术平台。

---

# 26. 参考证据与外部技术来源

以下文献用于说明“相关技术在其他领域或蛋白领域已被证明可行”，并不意味着本项目直接复制这些方法：

1. Campbell et al. **Generative Flows on Discrete State-Spaces: Enabling Multimodal Flows with Applications to Protein Co-Design (MultiFlow)**, 2024. Joint discrete sequence + continuous structure flow。
2. Yim et al. **Fast protein backbone generation with SE(3) flow matching (FrameFlow)**, 2023/2024. 报告相对 FrameDiff 使用约 5× 更少 sampling timesteps，并提高 designability。
3. Raposo et al. **Mixture-of-Depths: Dynamically allocating compute in transformer-based language models**, 2024. 证明 token-level 动态计算分配可行，并报告 post-training sampling speed gain。
4. Snell et al. **Scaling LLM Test-Time Compute Optimally can be More Effective than Scaling Model Parameters**, 2024. 证明 compute-optimal test-time allocation 与 verifier/search 的价值。
5. Salimans & Ho. **Progressive Distillation for Fast Sampling of Diffusion Models**, ICLR 2022. 证明迭代 sampler 可以逐级压缩到 few-step generation。
6. Song et al. **Consistency Models**, ICML 2023. 证明 one/few-step consistency generation 的可行性。
7. Shang et al. **Accurate and efficient protein embedding using multi-teacher distillation learning**, 2024. 证明 protein multi-teacher KD 可显著降低 embedding 计算成本。
8. **AIDO.Protein / Mixture of Experts Enable Efficient and Effective Protein Understanding and Design**, bioRxiv 2024. 证明 sparse MoE 可用于大规模 protein LM。
9. Widatalla et al. **Aligning protein-generative models to experimental fitness with ProteinDPO**, Nature Methods, 2026. 证明蛋白生成模型可通过实验 preference 进行 post-training alignment。
10. **PLAID: All-Atom Protein Generation with Latent Diffusion**, 2024/2025. 证明在 pretrained predictor latent 中联合生成 sequence/all-atom structure 的路线可行。
11. Active-learning / DBTL 相关综述与自动化蛋白工程工作表明 uncertainty/acquisition-driven iterative experimentation 可减少实验浪费，因此适合作为 v2 wet-lab 闭环的依据。

---

# 27. 最终路线定义

Route 04 不再定义为单纯：

```text
Joint Sequence–Structure Flow
```

而定义为：

```text
Joint Multimodal Flow
+ Heterogeneous Specialist Routed Distillation
+ Adaptive Test-Time Compute
+ Process Verifier
+ Verifier-Guided Search
+ Search-Amortized Self-Improvement
+ Joint Consistency / Few-Step Distillation
+ Preference / Experimental Post-training (v1+)
```

核心研究命题：

> 现代大模型效率提升已经从单纯 parameter scaling 扩展到 sparse experts、post-training、verifier、test-time compute、search 和 self-improvement。蛋白质设计模型仍大量采用固定计算预算的一次性生成。Route 04 的目标，是针对 protein sequence × SE(3) geometry × physics/fitness 的特殊约束，把这些机制重新定义为可训练、可量化、可验证的蛋白生成范式，并最终优化真正重要的指标：**successful protein designs per unit compute and per experimental budget**。
