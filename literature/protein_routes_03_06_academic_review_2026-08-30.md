# 蛋白质生成模型路线 03–06 的现有工作、创新空间与顶刊潜力：方法学综述与研究路线评估

**版本：2026-08-30**  
**文档类型：学术综述 / 方法学路线评估 / 研究规划**  
**核心问题：** 对路线 03–06 逐项判断：哪些核心思想已在蛋白质领域发表，哪些仅存在邻近工作，哪些仍具有较干净的方法学空白；进一步分析剩余创新能否形成高水平论文，以及达到 Nature / Science 主刊级别需要什么证据。

---

## 摘要

蛋白质生成模型在 2023–2026 年经历了快速的范式迁移：研究重点已经从单纯的 backbone diffusion、inverse folding 和 sequence language modeling，扩展到 all-atom generation、sequence–structure joint modeling、flow matching、few-step generation、Mixture-of-Experts（MoE）、test-time scaling、preference alignment、reinforcement learning from wet-lab feedback 以及 active learning。由此产生一个现实问题：许多从大语言模型、视觉生成和强化学习领域迁移到蛋白质设计的“新想法”，到 2026 年已经不能再以“首次引入蛋白质领域”作为主要学术贡献。

本文围绕四条候选技术路线展开系统评估：**Route 03：异构多教师能力蒸馏；Route 04：joint sequence–structure flow 与 adaptive reasoning；Route 05：adaptive-compute all-atom hierarchical MoE；Route 06：experimental alignment、process verifier、test-time search 与 active learning。** 文献梳理表明：多教师蒸馏在蛋白表征学习中已有 MTDP；joint sequence–structure generation 已有 CoFlow、Protpardelle、Pallatom、La-Proteina 等；few-step protein generation 已有 Distilled Protein Backbone Generation 与 SE(3)-MeanFlow；test-time scaling 已被 AMix-1 和 Proteína-Complexa 正面提出；protein MoE 已有 AIDO.Protein；coarse-to-fine protein representation 已有 2026 年的 hierarchical discrete representation；实验偏好对齐已有 ProteinDPO；wet-lab reinforcement learning 已有 ORI/RLWF；few-shot active learning 已有 EVOLVEpro 和 ALDE。因此，如果沿用 03–06 的原始表述，四条路线中没有一条仍适合作为“概念首次提出”的旗舰论文。

然而，已有工作并没有完全关闭创新空间。本文认为最值得进一步发展的四个残余方向分别是：**(1) heterogeneous scientific specialist distillation：将结构、序列、几何、功能、实验和不确定性等异构教师的知识按 task × residue × generative timestep 动态路由；(2) learned protein process verifier：对生成过程的中间状态而非仅最终样本进行成功概率、失败类型和局部风险估计；(3) foveated adaptive multiresolution computation：根据功能区域、局部不确定性和生成阶段动态决定 residue/backbone/all-atom 分辨率和计算深度；(4) experiment-calibrated self-improving design：实验反馈不仅微调 generator，而是同时校准 verifier、search policy、compute allocator、teacher competence 和 acquisition policy，并将昂贵搜索产生的知识持续蒸馏回基础模型。**

从单篇论文潜力看，**Route 03 更适合作为底层训练基础设施；Route 04 若转向 process verifier，可形成较强的方法学论文；Route 05 的 adaptive multiresolution computation 是目前最干净的 architecture novelty；Route 06 若仅做 DPO/RL/active learning 已明显重复，但若升级为“实验校准的过程智能与自我改进系统”，其 Nature/Science 主刊潜力最高。** 真正的旗舰方向不是简单将 03–06 并列，而是形成一个统一闭环：**heterogeneous teachers → process verifier → adaptive resolution/depth → test-time search → wet-lab calibration → search distillation → improved base model。**

---

# 1. 问题定义：什么才算“已经有人做过”

在评价一个蛋白质 AI 方法是否仍值得投入时，需要区分四种不同程度的“重复”。

### 1.1 概念重复

如果已有工作已经明确提出同一核心概念，例如：

- multi-teacher distillation for protein models；
- protein Mixture-of-Experts；
- test-time scaling for protein generation；
- DPO with experimental protein fitness；
- reinforcement learning from wet-lab feedback；

那么继续以这些概念本身作为 headline，创新性已经很弱。

### 1.2 机制重复

有些论文虽然任务不同，但已经实现了同一算法机制。例如在 binder design 中已经有：

- Best-of-N；
- beam search；
- Monte Carlo tree search；
- Feynman–Kac steering；
- generative prior + inference-time optimization。

那么将相同机制简单迁移到 enzyme design，并不能自动形成高水平算法论文。

### 1.3 表面相似但问题定义不同

例如已有 protein MoE 的 routing 主要发生在 token 到 FFN expert；而我们若研究：

> “每个 residue 在每个生成时间步采用何种几何分辨率、计算深度和 specialist expert”

则问题本身明显不同。此类情况仍可能形成较强方法学创新。

### 1.4 系统组合创新

将多个已有组件组合到一起通常不等于科学创新。例如：

> RFD3 + ProteinMPNN + RF3 + DPO + active learning

本身更接近系统工程。

只有当组合产生新的可验证机制，例如：

> “实验反馈训练 process value model，而 process value model 学会改变局部计算分配；随后 search trajectory 被蒸馏回 generator，使下一轮在更少 inference compute 下获得更高 wet-lab hit rate”

才有机会从“pipeline integration”升级为“new learning paradigm”。

---

# 2. 总体文献景观：2023–2026 年蛋白质生成正在迅速吸收通用 AI 范式

过去三年，蛋白质设计领域已经依次吸收了多个原本主要在 NLP、视觉与通用生成模型领域发展的思想。

| 通用 AI 范式 | 蛋白质领域代表工作 | 到 2026 年的状态 |
|---|---|---|
| Knowledge distillation | DistilProtBert；MTDP | 已建立 |
| Multi-teacher distillation | MTDP, Bioinformatics 2024 | 已直接发表 |
| Joint multimodal generation | CoFlow、Protpardelle、Pallatom、La-Proteina | 已成为活跃主线 |
| All-atom generation | Protpardelle、Pallatom、La-Proteina、RFdiffusion3 | 已成熟到强竞争阶段 |
| Few-step diffusion/flow | Distilled Protein Backbone Generation；SE(3)-MeanFlow | 已出现明确工作 |
| MoE | AIDO.Protein | 已进入蛋白 foundation model |
| Coarse-to-fine hierarchy | Hierarchical Discrete Representations, Bioinformatics 2026 | 已直接出现 |
| Test-time scaling | AMix-1；Proteína-Complexa | 已明确提出 |
| Search over generative trajectories | Proteína-Complexa；TR2-D2 | 已出现 |
| DPO / preference alignment | ProteinDPO, Nature Methods 2026 | 已有强代表作 |
| Wet-lab feedback RL | ORI / RLWF, Nature Communications 2026 | 已直接发表 |
| Active learning | EVOLVEpro, Science 2025；ALDE, Nature Communications 2025 | 已有高影响力工作 |

因此，2026 年之后再设计新模型时，必须从“把 LLM 的方法搬过来”进一步升级到：

> **哪些通用 AI 原理在蛋白质问题上需要新的数学形式，且这种新形式能解决蛋白质特有的几何、物理、功能和实验反馈问题？**

这应当成为路线 03–06 重新设计的判断标准。

---

# 3. Route 03：异构多教师能力蒸馏

## 3.1 原始路线的核心逻辑

Route 03 的基本思想是将多个在不同子任务上表现优秀的模型作为 teachers，例如：

- backbone generation teacher；
- inverse folding teacher；
- structure prediction teacher；
- protein language model；
- all-atom geometry teacher；
- fitness/property teacher；
- binder/enzyme specialist；
- experimental preference model；

再训练一个统一 student，使其整合多模型能力。

从工程角度，这一方案非常合理。问题在于：**multi-teacher distillation 本身已经不是空白。**

---

## 3.2 已有直接先例：MTDP 已做蛋白多教师蒸馏

Shang 等人在 *Bioinformatics* 2024 发表 **“Accurate and efficient protein embedding using multi-teacher distillation learning”**。MTDP 使用 ESM 与 ProtTrans 系列模型作为多个 teacher，对更小的 student 进行蒸馏，并使用自适应机制为不同样本选择更有信息量的 teacher。该工作明确解决了两个问题：

1. 单一 teacher 可能只擅长某一类 protein representation；
2. student 需要在效率与能力之间取得平衡。

因此，以下 claim 已经不再安全：

> “首次将 multi-teacher distillation 引入蛋白质模型。”

同样，以下表述也不足以支撑新的旗舰工作：

> “对不同蛋白样本自动选择不同 teacher。”

因为 MTDP 已经实现了 sample-dependent teacher selection。

---

## 3.3 Route 03 仍存在的真正空白：从 homogeneous PLM teachers 到 heterogeneous scientific specialists

MTDP 的 teachers 本质上仍属于相对同质的 sequence representation models。它蒸馏的主要对象也是 embedding / representation。

我们更有价值的方向不是“更多 teacher”，而是将 teacher 定义扩大为不同的 scientific operators：

\[
T = \{
T_{\mathrm{backbone}},
T_{\mathrm{sequence}},
T_{\mathrm{structure}},
T_{\mathrm{atom}},
T_{\mathrm{fitness}},
T_{\mathrm{experiment}}
\}.
\]

这些 teacher 的输出空间甚至不同：

- sequence logits；
- residue embedding；
- pair representation；
- atomic coordinates；
- denoising vector field；
- confidence；
- ΔΔG / binding score；
- wet-lab activity；
- uncertainty。

因此 student 不可能仅通过普通 KL divergence 完成蒸馏。

### 3.3.1 可形成新方法的核心：competence-aware heterogeneous distillation

可以定义一个 teacher competence router：

\[
w_{k,i,t}^{(q)}
=
P(T_k\ \text{is reliable}\mid q, i, t, x_t, C),
\]

其中：

- \(k\)：teacher；
- \(q\)：任务类型；
- \(i\)：residue 或 atom region；
- \(t\)：generative timestep；
- \(C\)：condition，例如 motif、target、ligand、desired function。

与 MTDP 的 sample-level teacher weighting 相比，这里的 routing 发生在：

> **task × residue × generation timestep**

三个更细粒度的维度。

例如在 enzyme design 中：

- backbone 初期：RFD3/RF-style teacher 权重大；
- active-site 附近：all-atom geometry teacher 权重大；
- sequence refinement：ProteinMPNN/PLM teacher 权重大；
- final selection：experimental fitness teacher 权重大。

---

## 3.4 蒸馏对象不应只包括 output，而应包括“过程”

可以将 loss 写为：

\[
\mathcal{L}
=
\lambda_{\mathrm{seq}}\mathcal{L}_{seq}
+
\lambda_{\mathrm{geom}}\mathcal{L}_{geom}
+
\lambda_{\mathrm{pair}}\mathcal{L}_{pair}
+
\lambda_{\mathrm{traj}}\mathcal{L}_{traj}
+
\lambda_{\mathrm{pref}}\mathcal{L}_{pref}
+
\lambda_{\mathrm{unc}}\mathcal{L}_{unc}.
\]

其中最重要的新部分不是 conventional output distillation，而是：

### Trajectory distillation

让 student 学习 teacher 在 diffusion/flow trajectory 中的局部 vector field：

\[
\mathcal{L}_{traj}
=
\mathbb{E}_{t}
\left[
\left\|
v_\theta(x_t,t)
-
\sum_k w_{k,t}v_k(x_t,t)
\right\|^2
\right].
\]

### Relational distillation

蒸馏 residue–residue / atom–atom pair geometry，而不是仅蒸 embedding：

\[
\mathcal{L}_{pair}
=
D(
P^{student}_{ij},
P^{teacher}_{ij}
).
\]

### Uncertainty distillation

让 student 学会 teacher 在什么区域“不知道”：

\[
\mathcal{L}_{unc}
=
D(
U^{student}_{i,t},
U^{teacher}_{i,t}
).
\]

这一步尤其重要，因为后续 Route 05 的 adaptive computation 需要 uncertainty 作为 routing signal。

---

## 3.5 Route 03 最大的科学问题：能否超越 teacher，而不是压缩 teacher

传统 knowledge distillation 的评价通常是：

> student 接近 teacher，但更快。

如果目标是高水平蛋白设计论文，这不够。

更强的问题应当是：

> **多个 specialist teachers 的组合是否能产生任何单一 teacher 都不存在的跨任务能力？**

例如：

- teacher A 擅长 geometry；
- teacher B 擅长 sequence likelihood；
- teacher C 擅长 binding；
- teacher D 擅长 experimental stability；

如果 student 只取四者平均，其价值主要是部署。

但若 student 在新的 OOD task 上表现出：

\[
Performance(student)
>
\max_k Performance(T_k),
\]

尤其是在 “teacher disagreement” 样本上成立，才能证明多教师整合产生了新的 generalization。

---

## 3.6 Route 03 的创新评级

### 若按原始方案

“10–20 个模型蒸馏成一个统一模型”：

**方法学创新：2/5。**

可以形成工程论文或较好的应用论文，但不适合作为旗舰创新。

### 若升级为 heterogeneous scientific specialist distillation

包括：

- cross-modality distillation；
- task/residue/timestep competence routing；
- trajectory distillation；
- uncertainty distillation；
- OOD generalist retention；
- teacher disagreement learning；

则：

**方法学创新：3.5–4/5。**

适合冲击：

- ICLR / ICML / NeurIPS；
- Nature Machine Intelligence；
- Nature Methods（若有强生物应用）。

### Nature / Science 主刊判断

**单独做 Route 03，主刊潜力低。**

原因不是算法不够好，而是“模型压缩与知识整合”本身通常不足以构成 Nature/Science 的领域级发现。

除非证明：

1. 一个统一 student 超越所有 specialist teachers；
2. 其能力在完全新 protein family / function 上迁移；
3. prospective wet-lab 显示 student 能产生 teachers 全部漏掉的高功能蛋白。

---

# 4. Route 04：Joint Sequence–Structure Flow、Few-Step Generation 与 Adaptive Reasoning

Route 04 是最需要重新定义的一条，因为其原始多个核心组件已经被迅速发表。

---

## 4.1 Joint sequence–structure generation 已经不是新概念

### CoFlow

CoFlow 使用 joint discrete flow 在同一模型中协同生成 protein sequence 与 structure，并覆盖 unconditional generation、motif scaffolding、folding 和 inverse folding。

因此：

> “我们首次用 flow joint model sequence and structure”

已经不能作为 claim。

### Protpardelle

Protpardelle 在 PNAS 2024 中进行 all-atom protein generative modeling，并可结合 sequence design 完成 backbone、sequence、sidechain 的协同设计。

### Pallatom

Pallatom（ICML 2025）直接建模：

\[
P(\text{structure},\text{sequence})
\]

并使用 token-level / atom-level dual-track architecture 进行 all-atom generation。

### La-Proteina

La-Proteina 进一步通过 partially latent representation：

- 显式表示 coarse backbone；
- 用固定维度 per-residue latent 表示 sequence 与 atomistic detail；

再在 latent space 中进行 flow matching，支持 joint sequence/full-atom structure generation。

### RFdiffusion3

RFdiffusion3 将生成扩展至 all-atom biomolecular interaction context，可处理 ligand、nucleic acid 等外部原子条件，并已经进行了 experimental validation。

因此到 2026 年：

> **joint + all-atom + flow/diffusion 已经是一个拥挤领域。**

仅改变 backbone representation 或换一种 flow objective，一般不足以形成旗舰工作。

---

# 5. Route 04 的第二个被占据空间：Few-Step Protein Generation

Diffusion/flow protein generator 的一个显著问题是 inference 需要几十到数百次 network evaluation。

这个问题已经有人直接解决。

## 5.1 Distilled Protein Backbone Generation

2025 年的 **Distilled Protein Backbone Generation** 将视觉领域的 score distillation 适配到 protein backbone generation，报告了超过 20× 的 sampling speed improvement，并实现少步数生成。

因此：

> “我们把 protein diffusion 从 100–200 steps 降到 8–16 steps”

本身已经不能算新的 research question。

## 5.2 SE(3)-MeanFlow

2026 年的 SE(3)-MeanFlow 更进一步，直接针对：

\[
SE(3)^N
\]

蛋白 backbone geometry 设计 few-step flow framework，在 Lie algebra 上构造 MeanFlow，并在 matched compute budget 下比较。

因此，few-step / distillation / rectification 已经进入蛋白生成领域。

---

# 6. Route 04 的第三个被占据空间：Test-Time Scaling

这是路线评估中最重要的更新之一。

## 6.1 AMix-1

AMix-1 明确将自己定义为：

> **A Pathway to Test-Time Scalable Protein Foundation Model**

其 EvoAMix-1 通过多轮：

> generation → evaluation → selection → regeneration

进行 evolutionary test-time scaling，并显示随着 verification budget 增加，设计表现继续提高。

因此不能再 claim：

> “首次证明蛋白模型存在 test-time scaling。”

## 6.2 Proteína-Complexa

Proteína-Complexa 是更强的直接先例。其 ICLR 2026 Oral 工作将 pretrained atomistic generative prior 与 inference-time optimization 统一，并明确使用：

- Best-of-N；
- beam search；
- Feynman–Kac steering；
- Monte Carlo Tree Search；
- generate-and-hallucinate。

它甚至以 normalized compute budget 比较 inference-time optimization。

因此以下 claim 也已经不够：

> “把 reasoning/search 引入 protein diffusion。”

或者：

> “对困难 target 多花 test-time compute。”

这已经是公开研究方向。

---

# 7. Route 04 真正值得留下的核心：Protein Process Verifier

虽然 test-time search 已经有人做，但“search 使用什么 value function”仍然是关键问题。

当前多数方法主要依赖最终或近最终的 proxy：

- pLDDT；
- ipTM / ipAE；
- Rosetta energy；
- interface hydrogen bond；
- predicted fitness；
- other end-state scores。

而一个更深层的问题是：

> **模型能否在生成尚未完成时判断这条 trajectory 最终是否会成功？**

---

## 7.1 从 Outcome Verifier 到 Process Verifier

传统 outcome verifier：

\[
V(x_0)
=
P(\text{success}\mid final\ design).
\]

我们需要：

\[
V_\phi(x_t,t,C)
=
P(
\text{final experimental success}
\mid
x_t,t,C
).
\]

其中 \(x_t\) 是任意中间生成状态。

这使系统能在 diffusion/flow 尚未完成时进行：

- early rejection；
- branch；
- repair；
- local refinement；
- increased computation；
- change of resolution。

---

## 7.2 更重要的是 residue-level process value

一个 protein trajectory 不应该只有一个 global scalar：

\[
V_t.
\]

还需要：

\[
V_{i,t},
\]

表示 residue \(i\) 在 timestep \(t\) 的局部失败风险。

进一步可以预测 failure type：

\[
F_{i,t}
\in
\{
topology,
packing,
interface,
active\ site,
sequence,
steric,
uncertainty
\}.
\]

这样 process verifier 不仅回答：

> “这个 design 会不会失败？”

而是回答：

> “为什么会失败，失败发生在哪里，现在是否还能修复？”

这与一般 protein scoring model 有本质区别。

---

## 7.3 Process Verifier 的训练数据如何获得

这是该路线最关键的技术问题。

### 方法 A：从成功/失败终点反向标注 trajectory

对于完整 trajectory：

\[
x_T \rightarrow x_{T-1} \rightarrow ... \rightarrow x_0
\]

如果最终 design 的 score 为 \(y\)，可以将 \(y\) 作为 trajectory 中间态的 weak label：

\[
V(x_t)\rightarrow y.
\]

但这会导致 credit assignment 过粗。

### 方法 B：counterfactual branch

在同一中间态 \(x_t\) 产生多个 continuation：

\[
x_t
\rightarrow
\{
x_0^{(1)},x_0^{(2)},...,x_0^{(K)}
\}.
\]

定义：

\[
V(x_t)
=
\mathbb{E}_{k}[R(x_0^{(k)})].
\]

这样 value target 更接近 reinforcement learning 中的 state value。

### 方法 C：teacher disagreement as hard state

如果不同结构/功能模型对 \(x_t\) 或其 continuation 判断明显不一致，则作为重点训练样本。

### 方法 D：用 wet-lab outcome 进行 calibration

最终应当让：

\[
V_\phi
\]

预测的不是“RF3 会不会给高分”，而是：

\[
P(\text{wet-lab hit}).
\]

否则 verifier 只是另一个 proxy model。

---

## 7.4 与 Proteína-Complexa 的真正区别

Proteína-Complexa 已经证明生成 trajectory 可以被搜索。

因此我们的 novelty 不能是：

> search over denoising trajectory。

更合理的 claim 是：

> **learn a calibrated process value model over intermediate protein generative states, and use it to control branching, stopping, local repair, resolution and computation.**

在本次检索范围内，尚未发现一个成熟 full-protein generative framework 将这一问题作为核心并进行系统 prospective validation。

这里的措辞应保持谨慎：

> “we identify process-level value estimation for intermediate protein generative states as an underexplored direction”

比：

> “the first protein process verifier”

更稳妥。

---

## 7.5 Route 04 重新定义后的创新评级

原始：

> joint flow + few-step + test-time scaling

**创新：2–2.5/5。**

因为核心组件都有直接先例。

重新定义为：

> **learned protein process verifier + process-guided generation**

则：

**创新：4–4.5/5。**

如果进一步加入：

- residue-level failure localization；
- calibrated uncertainty；
- branch/stop/repair policy；
- prospective wet-lab calibration；

则很有机会形成高水平方法论文。

适合：

- ICLR / ICML / NeurIPS；
- Nature Machine Intelligence；
- Nature Methods。

---

# 8. Route 05：Adaptive-Compute All-Atom Hierarchical MoE

Route 05 的原始思想包括：

- MoE；
- hierarchical generation；
- coarse-to-fine；
- all-atom；
- adaptive compute。

这里同样必须拆开判断。

---

# 9. Protein MoE 已经存在：AIDO.Protein

AIDO.Protein 在 2024 年 bioRxiv 中明确提出 protein-domain MoE。

其模型：

- 16B total parameters；
- 每 token 激活约 4.5B 参数；
- 8 experts；
- top-2 activation；
- 预训练数据约 1.2 trillion amino-acid tokens。

该模型不仅用于 protein understanding，也进一步适配 structure-conditioned sequence generation。

因此：

> “首次把 Mixture-of-Experts 用于蛋白质模型”

已经完全不可用。

同样：

> “不同 residue 自动路由到不同 FFN experts”

也不是足够强的新意，因为这正是普通 token-level MoE 的自然形式。

---

# 10. Coarse-to-Fine Protein Generation 也已有直接工作

2026 年 *Bioinformatics* 发表 **Hierarchical Discrete Representations for Coarse-to-Fine Protein Conformation Generation**。

该方法使用 multi-level VQ representations：

1. 先生成 coarse global scaffold / topology；
2. 再逐步细化 local geometry。

因此：

> “先 coarse 再 fine”

本身也不再构成新思想。

---

# 11. Route 05 真正值得做的东西：Foveated Adaptive Multiresolution Computation

Route 05 最有价值的部分不是 MoE，也不是 hierarchy，而是：

> **不同蛋白区域并不应该以相同原子分辨率、相同 network depth、相同 sampling effort 被处理。**

这是一个非常 protein-specific 的计算问题。

---

## 11.1 生物物理上的理由

一个 300 aa enzyme 中，真正决定催化功能的区域可能只有：

- catalytic residues；
- ligand-contact residues；
- second-shell residues；
- key flexible loop；
- long-range allosteric couplings。

大量 solvent-exposed scaffold residues 并不需要始终维持完整 all-atom representation。

当前 all-atom generative model 往往采用接近均匀的计算：

\[
C
\approx
\sum_{i=1}^{N}
C_{\mathrm{atom}}.
\]

而理想方案应是：

\[
C
=
\sum_i
C(r_i,d_i),
\]

其中：

- \(r_i\)：representation resolution；
- \(d_i\)：computation depth。

---

## 11.2 动态分辨率变量

对每个 residue：

\[
r_{i,t}
\in
\{
\text{residue},
\text{backbone},
\text{all-atom}
\}.
\]

routing controller：

\[
p(r_{i,t})
=
C_\psi(
h_{i,t},
U_{i,t},
V_{i,t},
task,
condition,
budget
).
\]

例如：

- 普通 surface region：residue token；
- secondary structure core：backbone atoms；
- active site / interface：all atom；
- high uncertainty residue：临时升级为 all atom；
- 已收敛区域：从 all atom 降回 coarse representation。

因此不是固定的：

> coarse → fine

而是动态的：

> **coarse ↔ fine**

甚至每个区域独立发生。

---

## 11.3 与视觉 foveated computation 的类比

人类视觉并不是整个视野都使用相同分辨率。中央凹（fovea）承担高分辨率视觉，而周边视野保持低分辨率。

蛋白设计也具有类似结构：

> functional site 是“高信息密度区域”，scaffold 是“低信息密度区域”。

因此可以将该范式命名为：

> **Foveated Protein Generation**

或更正式：

> **Adaptive Multiresolution Computation for All-Atom Protein Generation**

这个概念比普通 MoE 更适合成为论文的主 innovation。

---

# 12. 再增加一个维度：Mixture-of-Depths

除了分辨率，每个 residue 是否需要经过同样数量的 transformer blocks 也值得重新考虑。

定义：

\[
d_{i,t}
\in
\{1,\dots,L\}.
\]

容易区域可以 early exit：

\[
h_i^{(l)}
\rightarrow
h_i^{final}.
\]

困难区域继续进入更深 block。

于是每个 residue/region 在每个 timestep 有二维计算状态：

\[
z_{i,t}
=
(r_{i,t},d_{i,t}).
\]

例如：

| 区域 | 分辨率 | Depth |
|---|---|---|
| 普通 surface | residue | low |
| hydrophobic core | backbone | medium |
| interface | all-atom | high |
| active-site first shell | all-atom | very high |
| high-uncertainty loop | adaptive | high |
| 已收敛 scaffold | coarse | early exit |

这比简单 MoE 更接近真正的 adaptive computation。

---

# 13. Process Verifier 与 Adaptive Resolution 应该结合

Route 04 与 Route 05 实际上不应该完全分离。

Process verifier 可以产生：

\[
V_{i,t},U_{i,t}.
\]

然后 compute controller 使用：

\[
(V_{i,t},U_{i,t})
\rightarrow
(r_{i,t},d_{i,t}).
\]

逻辑是：

> 哪些区域风险高，就在哪里投入更多原子级计算。

这产生一个很强的科学假设：

> **protein generation 中的信息复杂度和所需计算量在空间与生成时间上高度非均匀；学习这种非均匀性可以在固定 FLOPs 下显著提高功能相关原子几何。**

这是一个清晰、可检验、具有蛋白特异性的研究问题。

---

# 14. Route 05 应该如何证明不是单纯“省算力”

如果只报告：

- 1.5× faster；
- 30% less memory；

这很难形成高影响力论文。

更强的实验设计应该固定 compute：

\[
FLOPs_{adaptive}
=
FLOPs_{dense}
\]

然后比较：

> 同样计算预算，adaptive model 是否将更多计算投入 active site，并因此得到更好的 functional geometry？

关键指标可以包括：

### Global

- designability；
- diversity；
- novelty；
- TM-score；
- RMSD；
- self-consistency。

### Functional-region

- catalytic atom RMSD；
- side-chain χ angle accuracy；
- ligand contact recovery；
- interface H-bond geometry；
- buried unsatisfied polar atoms；
- motif RMSD；
- active-site electrostatic consistency。

### Compute-efficiency

\[
Quality/FLOP
\]

以及更有意义的：

\[
FunctionalQuality/FLOP.
\]

---

# 15. Route 05 创新评级

### 普通 Protein MoE

**创新：1.5–2/5。**

已有 AIDO.Protein。

### Hierarchical coarse-to-fine

**创新：2–2.5/5。**

已有直接 protein precedent。

### Foveated adaptive resolution + dynamic depth

**创新：4–4.5/5。**

这是当前四条路线中最干净的 architecture-level novelty 之一。

若在多个任务中证明：

\[
\text{same quality at }3-10\times\text{ lower compute}
\]

或：

\[
\text{same compute}
\Rightarrow
\text{better functional-site geometry}
\]

则非常适合：

- ICML / ICLR / NeurIPS；
- Nature Machine Intelligence；
- Nature Methods。

Nature/Science 主刊仍需要 biological consequence，而不只是 efficiency。

---

# 16. Route 06：Experimental Alignment、RL 与 Active Learning

从 2025–2026 的发表情况来看，这条路线最容易被误判为“很新”。

实际上，其大部分基础组件已经出现高水平代表作。

---

# 17. ProteinDPO：实验偏好对齐已经被 Nature Methods 正面发表

2026 年 8 月 14 日，*Nature Methods* 正式发表 **ProteinDPO**。

其基本结构与 LLM 中 preference alignment 类似：

\[
(\text{structure prompt},
\text{preferred sequence},
\text{rejected sequence})
\]

利用实验 stability 数据进行 DPO，使 structure-conditioned PLM 偏向更高实验 fitness 的序列。

该工作不仅做 computational benchmark，还进行了 influenza hemagglutinin prospective design，并获得显著 thermostability improvement。

因此：

> “首次用实验数据对 protein generative model 做 DPO”

已经完全不成立。

同样：

> “将 human preference 替换成 protein experimental preference”

现在也不足以形成新论文。

---

# 18. ORI / RLWF：Reinforcement Learning from Wet-Lab Feedback 已经存在

2026 年 *Nature Communications* 发表 **Functional protein design and enhancement with ontology reinforcement iteration**。

其中明确提出：

> Reinforcement Learning from Wet-lab Feedback（RLWF）

并通过实验结果对模型进行迭代优化。

因此：

> “RLHF → RLWF”

已经被直接命名和实现。

普通形式的：

\[
Experiment
\rightarrow
Preference
\rightarrow
RL/DPO
\rightarrow
Generator
\]

不能再作为旗舰创新。

---

# 19. Active Learning：EVOLVEpro 已达到 Science 级别

EVOLVEpro 2025 年发表于 *Science*。

其关键思想是：

- protein language model representation；
- few-shot experimental data；
- lightweight regression；
- active learning；
- iterative experimental testing。

它在多个不同蛋白体系中展示功能优化，最高达到约两个数量级 improvement。

这意味着：

> “每轮做几十个实验，再用 active learning 选下一轮”

本身早已不是新颖方法。

---

# 20. ALDE：Bayesian active learning + directed evolution 也已有强先例

ALDE 在 *Nature Communications* 2025 中通过 batch Bayesian optimization 和实验闭环，在少数关键位点的 epistatic landscape 上进行优化，并在数轮 wet-lab 实验中显著提高目标反应产率。

因此：

- uncertainty-guided acquisition；
- Bayesian optimization；
- batch active learning；
- wet-lab loop；

都不能作为 Route 06 的主要 novelty。

---

# 21. Search Trajectory 再蒸馏也开始出现

TR2-D2 使用 MCTS 构造 trajectory replay buffer，再利用这些 search-optimized trajectories fine-tune biological discrete diffusion model。

虽然其具体问题和我们不完全相同，但它说明：

> “search → trajectory → fine-tuning”

这个抽象思路也已经开始进入 biological generative models。

因此，如果 Route 06 的创新只是：

> 用 MCTS 找高分 protein，再拿这些 protein fine-tune model，

也不够新。

---

# 22. Route 06 真正的新问题：实验不是 reward，而是校准整个“推理系统”

已有方法多数可以概括为：

\[
Experiment
\rightarrow
Generator\ Update.
\]

我们应当改为：

\[
Experiment
\rightarrow
\{
Verifier,
Search,
Compute,
Generator,
Acquisition
\}.
\]

这产生一个更完整的 self-improving system。

---

# 23. Experiment-Calibrated Process Verifier

定义：

\[
V_\phi(x_t)
=
P(
\text{wet-lab success}
\mid
x_t
).
\]

关键不是预测 computational proxy，而是预测实际实验成功。

每轮实验后更新：

\[
V_\phi^{(r)}
\rightarrow
V_\phi^{(r+1)}.
\]

如果实验反复发现：

> RF3/ipAE/Rosetta 认为高分，但实验失败；

verifier 应当学会修正这个系统性 bias。

---

# 24. Teacher-disagreement winners：最有价值的数据

最值得采集的实验样本不一定是所有模型都认为最好的。

更有科学价值的是：

\[
Score_{teacher}(x_A)
<
Score_{teacher}(x_B),
\]

但：

\[
Fitness_{exp}(x_A)
\gg
Fitness_{exp}(x_B).
\]

这样的 \(x_A\) 是：

> **teacher-disagreement winner**

它告诉系统：

> 当前 computational proxy 错在哪里。

若一个 self-improving system 能够逐轮增加这类“超越 proxy”的成功设计，其科学意义远大于单纯提高 AF confidence。

---

# 25. Experimental feedback 应该更新五个模块

### 25.1 Generator

通过 preference optimization、RL 或 weighted maximum likelihood 更新。

### 25.2 Process Verifier

让中间状态的 predicted success probability 与实际实验 outcome 对齐。

### 25.3 Search Policy

学习什么状态应该：

- branch；
- stop；
- repair；
- restart。

### 25.4 Compute Allocator

学习哪些 residue / atom region 值得使用 all-atom / deeper compute。

### 25.5 Acquisition Policy

决定下一轮最值得实验的候选：

\[
a(x)
=
\alpha \hat{R}(x)
+
\beta U(x)
+
\gamma D(x)
+
\delta I(x),
\]

其中：

- \(\hat R\)：predicted fitness；
- \(U\)：uncertainty；
- \(D\)：diversity；
- \(I\)：information gain。

---

# 26. Search Distillation：让模型逐渐不依赖昂贵搜索

这是 Route 06 最重要的长期指标之一。

如果 test-time search 使用：

\[
1000\times
\]

计算才获得一个好 design，但每轮都必须继续花同样搜索预算，那么系统只是“更会 brute force”。

真正的 self-improvement 应当满足：

\[
HitRate_{r+1}
>
HitRate_r
\]

同时：

\[
Compute/Hit_{r+1}
<
Compute/Hit_r.
\]

更进一步：

\[
SearchBudget_{r+1}
<
SearchBudget_r.
\]

也就是：

> 第 \(r\) 轮需要 MCTS 100 branches 才找到的模式，被 distill 回 base model 后，第 \(r+1\) 轮可能只需要 10 branches。

这才接近“搜索转化为参数知识”。

---

# 27. 一个可行的统一 loss

整个系统可以写为：

\[
\mathcal{L}
=
\mathcal{L}_{gen}
+
\lambda_1\mathcal{L}_{teacher}
+
\lambda_2\mathcal{L}_{process}
+
\lambda_3\mathcal{L}_{preference}
+
\lambda_4\mathcal{L}_{search-distill}
+
\lambda_5\mathcal{L}_{budget}.
\]

其中：

### Generative loss

学习基本 protein distribution。

### Teacher loss

从 heterogeneous specialists 获得先验。

### Process loss

预测 trajectory 中间状态的最终实验成功。

### Preference loss

利用实验 winner/loser 对齐。

### Search-distill loss

将 search-improved trajectory 或 final design distill 回 base generator。

### Budget loss

惩罚无必要计算：

\[
\mathcal{L}_{budget}
=
\lambda_c
\sum_{i,t}
C(r_{i,t},d_{i,t}).
\]

于是模型直接优化：

> quality–compute Pareto frontier。

---

# 28. Route 06 创新评级

### DPO / RLWF / active learning 的普通组合

**创新：1.5–2.5/5。**

因为主要组件均已有高水平先例。

### Experiment-calibrated process intelligence

如果实现：

- wet-lab calibrated process verifier；
- adaptive search；
- adaptive compute；
- teacher-error correction；
- repeated search distillation；

则：

**创新：4.5–5/5。**

这是四条路线中最可能形成领域级 story 的方向。

---

# 29. 四条路线重新评级

| Route | 原始核心 | 已有工作的覆盖程度 | 原方案创新 | 推荐重新定义 | 重新定义后创新 |
|---|---|---:|---:|---|---:|
| 03 | Multi-teacher distillation | 高 | 2/5 | Heterogeneous specialist distillation + fine-grained competence routing | 3.5–4/5 |
| 04 | Joint flow + few-step + test-time reasoning | 很高 | 2–2.5/5 | Learned process verifier + process-guided generation | 4–4.5/5 |
| 05 | MoE + coarse-to-fine all-atom | 中高 | 2/5 | Foveated adaptive resolution + dynamic depth | 4–4.5/5 |
| 06 | Experimental DPO/RL + active learning | 很高 | 2/5 | Experiment-calibrated process intelligence + search distillation | 4.5–5/5 |

---

# 30. 哪些工作应该直接放弃作为主创新

截至 2026 年 8 月，以下概念不建议再单独作为 paper headline：

1. “首个 protein multi-teacher distillation”；
2. “首个 joint sequence–structure generation”；
3. “首个 all-atom protein diffusion/flow”；
4. “首个 few-step protein diffusion”；
5. “首个 protein test-time scaling”；
6. “首个 protein MoE”；
7. “首个 coarse-to-fine protein generation”；
8. “首个 protein DPO”；
9. “首个 RL from wet-lab feedback”；
10. “首个 active-learning protein design loop”；
11. “首次 MCTS 搜索蛋白生成 trajectory”；
12. “search 后把结果再 fine-tune 回模型”。

这些都已经有直接或高度邻近先例。

---

# 31. 哪些创新仍然相对干净

本综述认为以下四个方向目前更值得形成独立 scientific claims。

## 31.1 Heterogeneous Scientific Specialist Distillation

不是同质 PLM ensemble，而是：

> sequence / backbone / atomistic / prediction / function / experiment teachers 的跨模态能力整合。

核心 novelty：

\[
teacher \ routing
=
f(task,residue,timestep,state).
\]

---

## 31.2 Protein Process Verifier

不是 final scoring，而是：

\[
P(success|intermediate\ generative\ state).
\]

进一步输出：

- global value；
- residue value；
- failure type；
- repairability；
- uncertainty。

---

## 31.3 Foveated Adaptive Multiresolution Computation

不是所有 residue 一视同仁，而是动态决定：

\[
resolution_{i,t}
\]

和：

\[
depth_{i,t}.
\]

功能区域拥有更高计算密度。

---

## 31.4 Experiment-Calibrated Self-Improving Protein Design

不是实验后简单 fine-tune generator，而是：

\[
Experiment
\rightarrow
Verifier
\rightarrow
Search
\rightarrow
Compute
\rightarrow
Generator
\rightarrow
next\ experiment.
\]

同时要求 search knowledge 被 distill 回 base model。

---

# 32. 推荐的统一旗舰模型

最终不建议将 03–06 做成四个互相独立的大模型。

更合理的是把它们组织为一个统一 scientific architecture：

```text
                Heterogeneous Teachers
                         │
                         ▼
                Unified Base Generator
                         │
                         ▼
               Process Verifier
                │              │
                │              │
                ▼              ▼
        Adaptive Search   Adaptive Compute
                           │
                 resolution / depth
                │              │
                └──────┬───────┘
                       ▼
                  Candidate Set
                       │
                       ▼
                   Wet Lab
                       │
              ┌────────┴────────┐
              ▼                 ▼
        verifier update    preference update
              │                 │
              └────────┬────────┘
                       ▼
                Search Distillation
                       │
                       ▼
              Improved Base Generator
```

这个系统最重要的概念可以概括为：

> **Protein Process Intelligence**

即模型不仅学习“什么蛋白是好的”，还学习：

- 在生成过程中哪里出了问题；
- 哪个局部值得多算；
- 哪条 trajectory 值得继续；
- 什么情况下应该 branch；
- 什么情况下应该 stop；
- 哪些 computational proxy 会系统性误判；
- 实验反馈如何改变未来的生成策略。

---

# 33. 对论文层级的现实判断

## 33.1 ICLR / ICML / NeurIPS

重点是：

- 清楚的方法学 novelty；
- strong benchmark；
- 严格 ablation；
- matched-compute comparison；
- OOD generalization。

Route 04 / 05 完全可以以纯方法学形式冲击这一层级。

---

## 33.2 Nature Machine Intelligence

除算法创新外，需要进一步强调：

- generality；
- scientific significance；
- multiple protein tasks；
- biological interpretation；
- computational efficiency。

Route 03–05 的统一模型如果结果足够强，有合理潜力。

---

## 33.3 Nature Methods

需要证明：

> 方法改变实际实验工作流。

因此通常需要：

- prospective design；
- 多 target；
- strong baseline；
- experimentally meaningful improvement；
- 可复用 pipeline。

ProteinDPO 已经给出了一个明确 benchmark：仅“引入一个新的 alignment objective”并不自动够，必须配合真实生物问题证明。

---

# 34. Nature / Science 主刊真正需要什么

这里必须区分：

> **高水平算法**
>
> 与
>
> **领域级科学结果**

Nature / Science 主刊通常不会因为：

> “模型快 3×”

或：

> “benchmark 提高 5%”

就接收一篇 protein AI 工作。

主刊级 story 更可能需要证明一个过去不存在的能力。

---

## 34.1 参考标尺：EVOLVEpro 已经在 Science

EVOLVEpro 的重要性不仅在于算法，而在于：

- 多种不同 proteins；
- 少量实验数据；
- repeated design cycle；
- 多种真实生物功能；
- 大幅功能提升。

因此新工作如果要超过这个 bar，不能只做单一 stability benchmark。

---

# 35. 建议的 Nature/Science 级实验设计

至少覆盖三个差异明显的 task families，例如：

### Task A：Binder

目标：

- unseen protein targets；
- hit rate；
- affinity；
- specificity。

### Task B：Enzyme

目标：

- catalytic activity；
- substrate specificity；
- thermostability；
- catalytic geometry。

### Task C：General protein engineering

例如：

- stability；
- expression；
- fluorescence；
- DNA/RNA binding；
- multi-objective design。

---

# 36. 必须是 prospective，而不是 retrospective

一个很重要的评审问题会是：

> “你是不是只是对已有 DMS / fitness dataset 做 benchmark？”

主刊工作必须尽量强调：

\[
train
\rightarrow
design
\rightarrow
synthesize
\rightarrow
experiment
\]

而不是：

\[
dataset
\rightarrow
cross-validation.
\]

---

# 37. 必须做 repeated rounds

真正证明 self-improvement，至少需要：

\[
Round1 \rightarrow Round2 \rightarrow Round3.
\]

每轮显示：

\[
HitRate_{r+1}>HitRate_r
\]

以及：

\[
ExperimentEfficiency_{r+1}>ExperimentEfficiency_r.
\]

最好再显示：

\[
ComputePerHit_{r+1}<ComputePerHit_r.
\]

---

# 38. 必须比较 frozen model 和普通 active learning

至少需要以下 baseline：

1. frozen base generator；
2. Best-of-N；
3. Proteína-Complexa-style test-time search；
4. ordinary DPO；
5. ordinary active learning；
6. generator-only wet-lab fine-tuning；
7. proposed full system。

否则无法证明：

> process intelligence

比已有实验闭环方法更好。

---

# 39. 最强的 evidence：模型学会纠正 proxy failure

主刊级别最有价值的图之一可能不是平均 score，而是：

```text
Round 1:
proxy-high / experimental-fail 很多

Round 2:
verifier 学到这些失败模式

Round 3:
模型减少 proxy-failure
同时发现更多 proxy-low / experimental-high designs
```

即：

\[
Corr(model\ score, experimental\ fitness)
\]

逐轮提高，但又不完全被单一 proxy 限制。

如果模型能找到：

> structure predictor 不看好、但实验非常成功的新 design，

这会极大增强科学意义。

---

# 40. 另一条 Nature/Science 路径：发现新的设计规律

如果 adaptive resolution / verifier 的分析揭示：

> 在不同 protein classes 中，模型反复将计算集中到相似类型的 second-shell 或 long-range residues，

则可能得到新的 mechanistic insight：

> 哪些 structural regions 真正决定设计难度？

例如定义：

\[
D_i
=
\mathbb{E}_{t}[compute_{i,t}]
\]

作为“learned design difficulty map”。

然后比较：

- catalytic residues；
- allosteric residues；
- conserved positions；
- coevolutionary sectors；
- experimental mutational sensitivity。

如果出现系统性对应关系，那么模型不仅是设计工具，还可能成为：

> protein functional architecture 的分析工具。

这会进一步提升主刊潜力。

---

# 41. 推荐的研究分期

## Phase I：小模型验证 Process Verifier

模型规模：

- 100M–500M。

任务：

- backbone / sequence co-design；
- 公开 benchmark；
- synthetic trajectory labels。

目的：

证明：

\[
V(x_t)
\]

确实能预测 final quality。

---

## Phase II：Adaptive Resolution

加入：

\[
r_{i,t}
\]

与：

\[
d_{i,t}.
\]

比较：

- uniform dense；
- static coarse-to-fine；
- token MoE；
- adaptive resolution；
- adaptive resolution + depth。

---

## Phase III：Heterogeneous Teacher Distillation

再引入不同 teachers，避免一开始把系统复杂度全部堆满。

重点看：

- routing specialization；
- teacher disagreement；
- OOD transfer。

---

## Phase IV：Test-Time Search

用 verifier 指导：

- pruning；
- branch；
- repair；
- MCTS / beam。

验证：

\[
performance \sim f(test-time\ compute).
\]

---

## Phase V：Wet-Lab Calibration

选择 1–2 个成本低、反馈快的实验体系开始。

目标不是一开始就 Nature/Science，而是验证：

\[
experimental\ data
\rightarrow
better\ process\ verifier.
\]

---

## Phase VI：Repeated Experimental Self-Improvement

扩展到不同 task families，形成真正旗舰工作。

---

# 42. 研究优先级

综合：

- novelty；
- 可实现性；
- 计算成本；
- 实验成本；
- 顶刊潜力；

建议排序：

| 优先级 | 方向 | 理由 |
|---:|---|---|
| 1 | Protein Process Verifier | 新颖、可小模型验证、可连接所有后续路线 |
| 2 | Foveated Adaptive Resolution / Depth | architecture novelty 最干净，可单独发表 |
| 3 | Heterogeneous Specialist Distillation | 适合作为统一模型能力来源 |
| 4 | Test-Time Search | 必要，但本身已有大量先例 |
| 5 | Experimental Calibration | 最终影响最大，但实验成本高 |
| 6 | 30B+ MoE Scaling | 应最后做，不应最早烧算力 |

---

# 43. 不建议一开始训练 30B MoE 的原因

如果核心假设：

> process verifier 能否工作

尚未验证，那么扩模型不会解决 conceptual uncertainty。

同样，如果：

> adaptive resolution

在 300M model 上都不能提高 quality/FLOP，

30B model 很可能只是更昂贵地证明失败。

因此研究顺序应该是：

\[
scientific\ hypothesis
\rightarrow
small-scale\ falsification
\rightarrow
scaling.
\]

而不是：

\[
scaling
\rightarrow
寻找 story.
\]

---

# 44. 可能形成的论文组合

## Paper 1：Process-level Protein Generation

核心：

> Learned Process Verifiers for Protein Generative Models

主要内容：

- intermediate trajectory value；
- failure localization；
- branch/stop/repair；
- test-time scaling。

目标：

ICLR / ICML / NeurIPS / NMI。

---

## Paper 2：Adaptive All-Atom Computation

核心：

> Foveated Protein Generation: Adaptive Resolution and Depth for Atomistic Design

主要内容：

- residue-dependent resolution；
- dynamic depth；
- function-aware compute allocation；
- matched-FLOP superiority。

目标：

ICML / ICLR / Nature Methods / NMI。

---

## Paper 3：Heterogeneous Distillation

核心：

> Distilling Heterogeneous Scientific Specialists into a Unified Protein Generator

主要内容：

- sequence/structure/function teachers；
- competence routing；
- trajectory KD；
- OOD student > best teacher。

目标：

NeurIPS / ICLR / NMI。

---

## Flagship Paper：Self-Improving Protein Design

核心：

> Experiment-Calibrated Process Intelligence for Self-Improving Protein Design

主要内容：

- generator；
- verifier；
- adaptive compute；
- search；
- wet-lab feedback；
- search distillation；
- multi-round prospective validation；
- multiple task families。

若实验结果足够强，这才是最值得考虑 Nature / Science 主刊的项目。

---

# 45. 推荐的最终科学叙事

不建议把故事写成：

> “我们将 LLM 中的 MoE、reasoning、DPO 和 distillation 引入蛋白质设计。”

因为到 2026 年，这些范式已经大量进入蛋白领域。

更强的叙事应当是：

> **现有蛋白质生成模型把计算视为近似均匀的过程：每个残基、每个生成阶段、每个候选通常接受类似计算，而后续搜索依赖最终 proxy score。我们提出 protein process intelligence：模型学习预测生成中间状态的实验成功概率和局部失败风险，并据此动态分配空间分辨率、网络深度和搜索预算。真实实验进一步校准这一 process model；搜索获得的轨迹再被蒸馏回生成器，使系统随着实验循环不仅生成更好的蛋白，而且以更少的 inference compute 获得更高的实验 hit rate。**

这是一条比：

> “一个更大的蛋白 foundation model”

更具有方法学辨识度的路线。

---

# 46. 最终结论

经过对截至 2026 年 8 月的代表性工作重新梳理，路线 03–06 的原始版本均存在不同程度的 prior-art overlap。

**Route 03** 的 multi-teacher distillation 已有直接 protein precedent，因此不应再以多教师本身作为创新；真正的机会是 heterogeneous scientific specialist distillation。

**Route 04** 中 joint sequence–structure generation、few-step generation 和 test-time scaling 都已有强工作，原始路线的 headline 基本被占据；最值得保留的是 process-level value estimation 与 verifier-guided generation。

**Route 05** 中 MoE 与 coarse-to-fine 均已有先例，但 protein-specific 的 foveated adaptive resolution + dynamic depth 仍具有较强独立创新空间，是最值得单独形成 architecture paper 的方向。

**Route 06** 中 ProteinDPO、RLWF、EVOLVEpro、ALDE 已经占据普通实验对齐与主动学习范式；真正能够形成新范式的，是把实验反馈用于整个 inference/process system，而不仅仅用于 generator fine-tuning。

因此最值得投入的不是四条孤立路线，而是一个统一框架：

\[
\boxed{
Heterogeneous\ Teachers
\rightarrow
Process\ Verifier
\rightarrow
Adaptive\ Resolution/Depth
\rightarrow
Search
\rightarrow
Wet\ Lab
\rightarrow
Calibration
\rightarrow
Search\ Distillation
}
\]

其最终目标不是“训练一个更大的蛋白模型”，而是构建：

> **一个知道哪里难、哪里值得多算、什么时候应该搜索、为什么会失败，并能够通过真实实验持续修正自身推理过程的自我改进蛋白质设计系统。**

从当前文献空白、方法学可辨识度和潜在领域影响综合判断，这一方向比单纯的模型蒸馏、MoE scaling、joint flow 或实验 DPO 更有机会形成真正高水平、甚至在充分 prospective wet-lab 证据支持下具备 Nature / Science 主刊竞争力的工作。

---

# 参考文献与代表性工作

1. Shang J, et al. **Accurate and efficient protein embedding using multi-teacher distillation learning.** *Bioinformatics*. 2024;40(9):btae567. https://doi.org/10.1093/bioinformatics/btae567

2. **Co-design protein sequence and structure in discrete space via generative flow (CoFlow).** *Bioinformatics*. 2025. https://pmc.ncbi.nlm.nih.gov/articles/PMC12094817/

3. Chu AE, et al. **An all-atom protein generative model (Protpardelle).** *PNAS*. 2024. https://pmc.ncbi.nlm.nih.gov/articles/PMC11228509/

4. Qu W, et al. **P(all-atom) Is Unlocking New Path For Protein Design (Pallatom).** *ICML*. 2025. https://proceedings.mlr.press/v267/qu25c.html

5. Geffner T, et al. **La-Proteina: Atomistic Protein Generation via Partially Latent Flow Matching.** arXiv:2507.09466, 2025. https://arxiv.org/abs/2507.09466

6. Butcher J, Krishna R, et al. **De novo Design of All-atom Biomolecular Interactions with RFdiffusion3.** bioRxiv, 2025. https://doi.org/10.1101/2025.09.18.676967

7. Xie L, et al. **Distilled Protein Backbone Generation.** arXiv:2510.03095, 2025. https://arxiv.org/abs/2510.03095

8. Bai Y, et al. **SE(3)-MeanFlow: Few-Step Protein Backbone Generation on Lie Groups.** arXiv:2607.27431, 2026. https://arxiv.org/abs/2607.27431

9. Lv C, et al. **AMix-1: A Pathway to Test-Time Scalable Protein Foundation Model.** arXiv:2507.08920, 2025. https://arxiv.org/abs/2507.08920

10. Didi K, et al. **Scaling Atomistic Protein Binder Design with Generative Pretraining and Test-Time Compute (Proteína-Complexa).** *ICLR 2026 Oral*. https://openreview.net/forum?id=qmCpJtFZra

11. Sun N, et al. **Mixture of Experts Enable Efficient and Effective Protein Understanding and Design (AIDO.Protein).** bioRxiv, 2024. https://doi.org/10.1101/2024.11.29.625425

12. On S, et al. **Hierarchical Discrete Representations for Coarse-to-Fine Protein Conformation Generation.** *Bioinformatics*. 2026. https://doi.org/10.1093/bioinformatics/btag611

13. Widatalla T, Borah AA, King SH, et al. **Aligning protein-generative models to experimental fitness with ProteinDPO.** *Nature Methods*. 2026. https://doi.org/10.1038/s41592-026-03137-3

14. **Functional protein design and enhancement with ontology reinforcement iteration.** *Nature Communications*. 2026. https://doi.org/10.1038/s41467-026-69855-6

15. Jiang K, et al. **Rapid in silico directed evolution by a protein language model with EVOLVEpro.** *Science*. 2025. https://doi.org/10.1126/science.adr6006

16. **Active learning-assisted directed evolution (ALDE).** *Nature Communications*. 2025. https://doi.org/10.1038/s41467-025-55987-8

17. **TR2-D2: Tree Search Guided Trajectory-Aware Fine-Tuning for Discrete Diffusion.** 2025. https://pmc.ncbi.nlm.nih.gov/articles/PMC12622197/

18. NVIDIA GenAIR. **Proteína-Complexa project and experimental validation.** 2026. https://research.nvidia.com/labs/genair/proteina-complexa/

---

## 检索与判断说明

本文重点检索并比较了 2024–2026 年与以下关键词直接相关的工作：protein multi-teacher distillation、joint sequence–structure generation、all-atom protein generation、flow matching、few-step protein generation、protein test-time scaling、protein MoE、coarse-to-fine generation、protein DPO、wet-lab reinforcement learning、active learning、MCTS/trajectory search 等。

对于“尚无直接先例”的判断，应理解为：

> **在本次检索到的公开文献与代表性工作中尚未发现高度同构的方法。**

这不等价于法律或专利意义上的 novelty search，也不应在论文中未经进一步系统检索直接写作 “the first”。正式投稿前应进一步进行 Google Scholar、Semantic Scholar、bioRxiv、arXiv、OpenReview、PubMed 以及专利数据库的专项 prior-art review。
