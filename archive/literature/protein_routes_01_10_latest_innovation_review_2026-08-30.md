# 蛋白质设计技术路线 01–10：基于 2026 年最新文献与创新性评估的重构版综述

**版本：2026-08-30**  
**文档类型：学术综述 / 技术路线重构 / prior-art 边界评估 / 研发决策建议**  
**核心目标：** 不是继续给既有路线叠加模块，而是根据 2024–2026 年最新蛋白质 AI、数学优化、分子动力学、多保真优化和自主实验文献，把 Route 01–06 直接改写成目前更有方法学辨识度的版本，并在此基础上新增 Route 07–10。

---

## 摘要

截至 2026 年 8 月，蛋白质 AI 已经快速吸收了大量原本来自大语言模型、视觉生成、强化学习和自动化科学的技术范式。Joint sequence–structure generation、all-atom diffusion/flow、protein MoE、multi-teacher distillation、few-step generation、test-time scaling、DPO、RL from wet-lab feedback、Bayesian active learning、自动化蛋白工程和 lab-in-the-loop 已经分别有直接或高度邻近的蛋白工作。因此，原 Route 01–06 如果仍然以“多模型串联”“RFD3 微调”“多教师蒸馏”“joint flow”“MoE”“实验 DPO/RL”作为主要创新，已经不足以支持高水平方法论文。

新的文献同时揭示了几个更重要的空白。第一，蛋白设计更自然地是一个**学习到的生物几何上的昂贵、带噪、混合离散–连续黑箱优化问题**，而不是单纯生成问题；第二，AI、MD、增强采样、自由能、ML/MM、QM/MM 与实验应视为成本和误差结构不同的**多保真 oracle**，其调用应由 value-of-information / value-of-simulation 决定，而不是固定 pipeline；第三，PRAXIS 等工作已经证明 AI 可以通过连续实验交互获得训练数据库中原本没有的新知识，但目前仍主要停留在局部 fitness landscape 搜索，尚未形成能够跨蛋白、跨任务积累和转移**干预性实验经验**的 protein world model；第四，序列突变与构象变化在数学上并不属于同一种状态变化，完整蛋白状态空间更可能是 stratified mixed discrete–continuous space，因此存在构建 hybrid jump–diffusion protein generator 的理论空间。

据此，本综述将原 Route 01–06 重构为：

- **Route 01：Adaptive Scientific Oracle Graph** —— 从固定 specialist stack 升级为 cost-aware、competence-aware 的多模型/多物理 oracle 调度系统；
- **Route 02：Experience-Conditioned Target Adaptation** —— 从普通 RFD3 domain fine-tune 升级为跨设计 campaign 学习“如何快速适应新 target”的 few-shot experimental adaptation；
- **Route 03：Competence-Routed Scientific Distillation** —— 从多教师蒸馏升级为 task × residue × timestep 的异构科学知识路由；
- **Route 04：Protein Process Intelligence** —— 从 joint flow 本身转向中间生成状态的 value estimation、branch/stop/repair 和 search amortization；
- **Route 05：Foveated Adaptive Multiresolution Generation** —— 从普通 MoE/coarse-to-fine 升级为 residue/region × resolution × depth 的动态全原子计算；
- **Route 06：Experiment-Calibrated Self-Improving Design** —— 从实验 DPO/RL 升级为实验同时校准 generator、verifier、search、compute、teacher competence 和 acquisition policy。

并新增：

- **Route 07：Geometric Black-Box Protein Optimization** —— 以 robust projected Riemannian zeroth-order optimization 直接优化实验 fitness；
- **Route 08：Adaptive Multi-Fidelity Protein Intelligence** —— 动态决定何时调用 AI、MD、enhanced sampling、free energy、ML/MM、QM/MM 或实验；
- **Route 09：Interventional Protein World Model** —— 让模型通过跨 campaign 实验交互学习可迁移的 sequence–structure–dynamics–function 因果知识，而非只在单个 landscape 上找最优点；
- **Route 10：Stratified Hybrid Sequence–Structure Dynamics** —— 把 amino-acid mutation 建模为 strata 间 jump，把 conformational relaxation 建模为 stratum 内 flow/diffusion，构建统一的混合离散–连续蛋白生成动力学。

综合创新性、可证伪性、算力和湿实验要求，最值得马上验证的是 **Route 07、Route 04、Route 08**；最值得作为中期核心模型创新的是 **Route 05 与 Route 03**；最具有 Nature/Science 级长期潜力但风险最高的是 **Route 09**；Route 10 则是最数学化、最像“新模型范式”的高风险路线。Route 01 和 Route 02 应继续做，但它们更重要的作用分别是建立系统上界/数据引擎和快速产生可验证的 target-specific improvement，而不是承担旗舰理论创新。

---

# 1. 本轮更新后最重要的判断变化

## 1.1 “把 LLM 的方法搬到蛋白”已经不够

目前已经不能把以下内容单独作为强 headline：

- multi-teacher protein distillation；
- joint sequence–structure generation；
- all-atom protein diffusion/flow；
- protein MoE；
- coarse-to-fine protein generation；
- few-step protein diffusion/flow；
- protein test-time scaling；
- DPO with experimental protein fitness；
- RL from wet-lab feedback；
- ordinary Bayesian active learning / directed evolution；
- autonomous lab + ML protein optimization；
- generative model 后统一跑一段 MD；
- 用实验 predictor 在 inference time 引导 sequence generator。

这些方向都已有直接 protein precedent 或非常接近的发表工作。新的路线必须回答更蛋白特异、更难的问题：**模型什么时候应该相信谁、哪里应该多算、什么时候物理模拟值得做、实验究竟应该用来找最优蛋白还是学习新的生物规律，以及这些经验如何跨任务累积。**

## 1.2 PRAXIS 改变了 Route 06/09 的创新边界

2026 年 Brooks、Notin、Romero 的 PRAXIS 工作将 ProteinNPT、UCB acquisition 和完全自动化实验室连接起来，在约一个月内连续运行 25 个实验轮次。三个 agent 分别优化 glucose、xylose 和 mannose specificity，但共享全部实验记忆；132 个成功表征的 variants 不仅推动了 specificity engineering，还让模型识别出并未被列为训练目标的 expression determinant。该工作的真正启示不是“active learning 很有效”，而是：**实验反馈可以同时用于优化和知识发现。**

因此 Route 06 若仍只是“实验 → DPO/RL → generator”已经落后。真正的新方向应当把实验作为一个**校准推理系统与学习新的 biological rules 的信息源**。

## 1.3 ProteinGuide 进一步压缩了普通 post-training 的创新空间

2026 年 7 月 Nature Biotechnology 的 ProteinGuide 已经提供一种不重新训练 generator 的 on-the-fly property guidance，并支持 ESM3、ProteinMPNN、MultiFlow 等不同生成范式，还结合 wet-lab data 提高了 adenine base editor editing activity。因此，“实验数据指导生成但不重训”“多目标 inference-time guidance”也不能再作为 Route 02/06 的主要 novelty。

Route 02 必须进一步升级为：**从许多历史 campaign 学会一个 adaptation operator，使模型在面对新 target、新 assay 时以极少实验快速形成 target-specific generator/policy。**

## 1.4 World model 也已经成为显式竞争方向

2026 年的 *Language Modeling Materializes a World Model of Protein Biology* 将大规模 PLM 表述为 protein biology world model，并覆盖数十亿序列/预测结构和实验 binder design。但该类 world model 仍主要来自 observational data。另一方面，Robin、STELLA、PRAXIS 和 autonomous enzyme engineering 已经证明 agent 可以提出假设、设计实验、分析结果或循环工程蛋白。

因此 Route 09 不能简单叫“protein world model”或“autonomous protein scientist”。真正值得抢占的是：

> **Interventional / Experiential Protein World Model：模型的核心状态转移规律通过主动干预和物理实验被持续更新，并且这些规律能够跨蛋白 family、assay 和任务迁移。**

---

# 2. 新的统一设计原则

经过这轮文献调研，整个项目更适合从“六种训练模型方案”改写为四层系统。

```text
Layer A — Proposal / Representation
Route 02 / 03 / 04 / 05 / 10
        │
        ▼
Layer B — Optimization / Decision
Route 01 / 07
        │
        ▼
Layer C — Physical / Experimental Oracles
Route 08 / 06
        │
        ▼
Layer D — Persistent Scientific Learning
Route 09
```

也就是说，这些 Route 并不全部互相竞争。

- Route 01 是当前性能上界与 teacher/oracle 数据引擎；
- Route 02 是最快的窄域适应路径；
- Route 03–05、10 是不同层次的“新模型本体”；
- Route 07 是独立于模型架构的优化方法；
- Route 08 是 physics decision layer；
- Route 06 是 per-target self-improvement loop；
- Route 09 是最终跨任务、跨 campaign 的经验世界模型。

这个重新分层后，可以明显减少旧版路线之间的概念重叠。

---

# 3. Route 01 v2 — Adaptive Scientific Oracle Graph

## 3.1 旧版本

旧 Route 01 是 Orchestrated Specialist Stack：

```text
Generator
→ Sequence designer
→ Folding verifier
→ Physics score
→ Ranker
```

其价值是快速达到现有 specialist 组合的产品性能上限，并作为 Teacher Factory。

这个定位仍然成立，但固定 pipeline 已经不是最佳形式。

## 3.2 新版本定义

Route 01 升级为：

> **Adaptive Scientific Oracle Graph：根据 task、candidate、uncertainty、历史 competence 与调用成本，动态选择 generator、verifier、physics oracle 和实验路径。**

系统不再问：

> “我们的默认 pipeline 是什么？”

而问：

\[
a^\star
=
\arg\max_a
\frac{\mathbb E[\Delta U \mid x,a]}{C(a)}
\]

其中 \(a\) 可以是：

- 调用第二个 generator；
- 调用 RF3 / Boltz / Chai；
- 做 Rosetta/minimization；
- 做 short MD；
- 升级到 long MD / enhanced sampling；
- 直接实验；
- 放弃 candidate。

## 3.3 真正的新组件

### Oracle Competence Model

\[
p(f\ \text{reliable}\mid x,q)
\]

学习不同 oracle 在不同 protein/task 上什么时候可靠。

### Decision-change predictor

不是预测 oracle 分数，而是预测：

\[
P(
\text{oracle }f
\text{ will change final top-k decision}
\mid x
).
\]

### Disagreement memory

所有：

```text
AI-high / MD-low
AI-low / experiment-high
RF3-high / wet-lab-fail
```

均作为后续训练的高价值 failure-boundary data。

### Cost-aware DAG

Candidate A 可能：

```text
generator → cheap verifier → experiment
```

Candidate B：

```text
generator → independent predictor → short MD → experiment
```

Candidate C：

```text
generator → enhanced sampling → reject
```

不再所有候选走同一路径。

## 3.4 Prior art 与创新边界

multi-model pipeline、本身的 cascade 和 multi-fidelity optimization 均不是新概念；小分子领域也已有 multi-fidelity latent active learning。因此 Route 01 的学术创新只在于：**蛋白任务特异的 competence / decision-value routing + matched-budget prospective validation。**

## 3.5 创新性与定位

- 创新性：**3.5/5**
- 可行性：**5/5**
- 工程价值：**5/5**
- 旗舰论文潜力：**中等**
- 最合理角色：**产品上界 + Teacher/Oracle Factory + Route 03/07/08/09 的数据基础**

它应该立即建设，但不应该作为整个项目最核心的 Nature/Science story。

---

# 4. Route 02 v2 — Experience-Conditioned Target Adaptation

## 4.1 为什么旧的 RFD3 Domain Fine-tune 已经不够

对 RFD3 做 LoRA、partial fine-tune、replay 和 preference fine-tune 仍然非常实用，但它的学术问题过于普通。ProteinDPO、ProteinGuide、PRIMO 类 few-shot/test-time adaptation 与大量低 N protein engineering work 已经显著降低了“新 target 微调”本身的新颖性。

## 4.2 新版本定义

Route 02 改为：

> **Experience-Conditioned Target Adaptation：不是每来一个新 target 就从头设计微调 recipe，而是在大量历史 design campaigns 上学习“如何适应新 target”的 adaptation operator。**

目标是面对一个新 target 时，只需要：

- target structure/context；
- 10–100 条初始实验；
- 少量 computational oracles；

便可在数小时到数天内形成 target-specific generator / adapter / search policy。

## 4.3 技术形式

设基础模型参数为：

\[
\theta_0.
\]

历史 campaign：

\[
\mathcal D_j
=
\{
(x_i,y_i,q_j)
\}.
\]

训练 adaptation operator：

\[
A_\phi(\mathcal D_j,q_j)
\rightarrow
\Delta\theta_j
\]

或输出：

- LoRA weights；
- adapter tokens；
- retrieval memory；
- reward head；
- acquisition policy；
- generator guidance field。

新 target：

\[
\theta_{\rm new}
=
\theta_0
+
A_\phi(\mathcal D_{\rm fewshot},q_{\rm new}).
\]

更稳妥的第一版不必直接生成全部权重，可先：

```text
experimental context
→ task embedding
→ small adapter / guidance controller
```

## 4.4 与 PRIMO / ProteinGuide 的区别

PRIMO 主要解决少量实验下的 protein fitness prediction 与 test-time training；ProteinGuide 解决不重新训练 generator 的 experimental/property guidance。

Route 02 新 claim 应是：

> **跨历史蛋白工程 campaign 学习一个可迁移的 generative adaptation policy，并证明它在完全新 target 上减少达到目标性能所需的实验轮次。**

重点不是单次 target 上最终分数，而是：

\[
\text{adaptation speed}
\]

和：

\[
\text{experiments-to-target}.
\]

## 4.5 必做实验

至少用多个训练 target / held-out target 做 meta split：

```text
train campaigns: protein A–H
held-out adaptation: protein I–K
```

比较：

1. RFD3 frozen；
2. ordinary LoRA；
3. ordinary full fine-tune；
4. ProteinGuide-like inference guidance；
5. per-target active learning；
6. proposed learned adaptation operator。

固定：

- 初始实验量；
- GPU budget；
- subsequent wet-lab queries。

## 4.6 创新性与定位

- 创新性：**4/5**
- 可行性：**4/5**
- 算力需求：中低
- 数据难点：需要多个历史 campaign
- 论文潜力：**ICLR/NeurIPS/NMI/Nature Methods**
- Nature/Science：单独较低，除非跨很多 protein families 显示“蛋白设计本身存在可迁移 adaptation law”。

这应成为比普通 RFD3 fine-tune 更值得保留的 Route 02。

---

# 5. Route 03 v3 — Competence-Routed Scientific Distillation

## 5.1 路线重新收敛

旧 Route 03 后来逐渐混入 adaptive compute、process verifier、oracle routing 等很多模块，导致和 Route 04/05/08 重叠。

新版本建议把 Route 03 的研究边界重新收窄到一个问题：

> **异构 scientific specialists 的知识如何在不同 task、不同 residue/region 和不同 generative timestep 上被选择性吸收？**

## 5.2 核心不是 multi-teacher，而是 heterogeneous scientific competence

Teachers 可以来自完全不同的输出空间：

- sequence likelihood；
- inverse folding；
- backbone/all-atom vector field；
- pair geometry；
- folding confidence；
- energy；
- MD observables；
- experimental fitness；
- uncertainty。

定义：

\[
w_{k,i,t}^{(q)}
=
P(
T_k\text{ reliable}
\mid
q,i,t,x_t
).
\]

其粒度为：

\[
task\times region\times generative\ time.
\]

## 5.3 新版蒸馏只保留最有辨识度的四类

### Relational Geometry Distillation

不强行匹配 hidden state，而匹配：

- pair geometry；
- distance/orientation；
- contact organization；
- latent neighborhood；
- Gromov-Wasserstein / relational structure。

### Trajectory Distillation

\[
v_{\rm student}(x_t)
\approx
\sum_k
w_k(x_t)
v_k(x_t).
\]

### Uncertainty / Abstention Distillation

student 不仅学习 teacher 的答案，还学习 teacher 的 failure boundary。

### Disagreement Learning

把 teacher disagreement 当作训练信息，而不是噪声平均掉。

## 5.4 最重要的强 claim

Route 03 如果想成为高水平论文，必须证明至少一个：

\[
Performance(student)
>
\max_k Performance(T_k)
\]

出现在：

- OOD family；
- composite task；
- teacher-disagreement subset；

而不是只证明 student 更小、更快。

## 5.5 创新性

- 普通多教师 KD：2/5
- 新版 competence-routed heterogeneous scientific distillation：**4/5**
- 可行性：**4/5**
- 论文潜力：ICLR/ICML/NeurIPS/NMI
- Nature/Science：单独不高

Route 03 最适合作为 Route 04/05/09 的能力整合层。

---

# 6. Route 04 v3 — Protein Process Intelligence

## 6.1 旧 headline 应直接废弃

以下不再作为 Route 04 的主创新：

- joint sequence–structure flow；
- few-step protein flow；
- test-time scaling；
- MCTS/beam search；
- all-atom generation。

这些都已有直接先例。

## 6.2 新版本定义

Route 04 变成：

> **Protein Process Intelligence：学习生成中间状态的未来价值，并用这个 value model 控制 trajectory 的继续、停止、分支、局部修复和计算预算。**

设中间状态：

\[
x_t=(S_t,X_t,H_t).
\]

学习：

\[
V_\phi(x_t,t,C)
=
\mathbb E[
R_{\rm final}
\mid
x_t,t,C
].
\]

进一步学习 residue-level：

\[
V_{i,t}
\]

以及 failure type：

\[
F_{i,t}
\in
\{
packing,
topology,
interface,
active-site,
sequence,
physical-instability,
uncertainty
\}.
\]

## 6.3 关键创新：counterfactual continuation

一个中间状态不能只用最终一次 rollout 的结果当 label。

应该从：

\[
x_t
\]

产生多个 continuation：

\[
x_t
\rightarrow
x_0^{(1)},...,x_0^{(K)}
\]

定义：

\[
V(x_t)
=
\mathbb E_k[R(x_0^{(k)})].
\]

这使 verifier 真正接近 state-value，而不是一个中间态分类器。

## 6.4 从 heuristic adaptive compute 升级为 value of computation

对当前状态继续计算 \(\Delta C\) 的价值：

\[
VOC
=
\mathbb E[
V_{\rm after}
-
V_{\rm before}
]
-
\lambda\Delta C.
\]

当：

\[
VOC<0
\]

就 early stop。

当局部区域 \(i\) 的：

\[
VOC_i
\]

高时，Route 05 才把它升级到 all-atom / deeper computation。

## 6.5 Search 必须被 amortize

真正的自改进指标：

\[
SearchBudget_{r+1}
<
SearchBudget_r
\]

同时：

\[
HitRate_{r+1}
>
HitRate_r.
\]

也就是说，搜索学到的轨迹结构必须被蒸馏回 generator。

## 6.6 创新性

- joint flow/test-time scaling 本身：2/5
- process-value / value-of-computation 版本：**4.5/5**
- 可行性：**4/5**
- 论文潜力：ICLR/ICML/NeurIPS/NMI/Nature Methods

这是现在最值得优先做的小模型方法学路线之一，因为不需要先建新湿实验平台就能 offline 验证。

---

# 7. Route 05 v3 — Foveated Adaptive Multiresolution Generation

## 7.1 旧版本为什么需要继续改

Protein MoE 已有 AIDO.Protein，coarse-to-fine protein representations 也已有直接工作。因此 Route 05 不能再以：

> MoE + hierarchy + all-atom

为主要创新。

## 7.2 新版本定义

Route 05 改成：

> **Foveated Adaptive Multiresolution Generation：根据功能重要性、局部不确定性和 process value，在每个 residue/region、每个 generation stage 动态选择表示分辨率与网络深度。**

定义：

\[
r_{i,t}
\in
\{
token,
C_\alpha/frame,
backbone,
all\ atom
\}
\]

以及：

\[
d_{i,t}
\in
\{1,\dots,L\}.
\]

controller：

\[
p(r_{i,t},d_{i,t})
=
C_\psi(
h_{i,t},
U_{i,t},
V_{i,t},
functional\ importance,
budget
).
\]

## 7.3 与普通 coarse-to-fine 的关键区别

普通 coarse-to-fine：

```text
whole protein coarse
→ whole protein fine
```

新版：

```text
surface region: coarse → coarse
core: backbone → fine
active site: all-atom from early stage
uncertain loop: coarse → all-atom → coarse/fixed
converged region: early exit
```

即每个区域独立动态：

\[
coarse \leftrightarrow fine.
\]

## 7.4 为什么这是蛋白特异的架构创新

功能误差的空间代价高度不均匀。

0.5 Å 的 surface loop 位移与 0.5 Å 的 catalytic atom 位移不是同一个问题。固定 all-atom compute 把大量预算浪费在低功能敏感区域，而固定 coarse model 又会损失 active-site geometry。

Route 05 的核心科学假设是：

\[
\boxed{
\text{Protein design computation should be spatially non-uniform.}
}
\]

## 7.5 最强实验

必须做 matched-FLOP comparison：

\[
FLOPs_{\rm adaptive}
=
FLOPs_{\rm dense}.
\]

比较：

- motif/catalytic atom RMSD；
- interface H-bond geometry；
- side-chain χ；
- ligand contacts；
- overall designability。

如果相同 FLOPs 下 functional-site geometry 明显更好，论文价值远高于只报告 2× speedup。

## 7.6 创新性

- 普通 MoE：1.5–2/5
- fixed hierarchy：2–2.5/5
- foveated dynamic resolution + depth：**4.5/5**
- 可行性：3–3.5/5
- 论文潜力：ICLR/ICML/NMI/Nature Methods

它是目前最干净的 architecture paper 方向之一。

---

# 8. Route 06 v3 — Experiment-Calibrated Self-Improving Design

## 8.1 PRAXIS、ORI、ProteinDPO 之后，普通实验闭环已经不够

已有工作已经证明：

- ProteinDPO：experimental fitness preference 可以对齐生成模型；
- ORI：RL from wet-lab feedback 可以形成 protein design loop；
- EVOLVEpro / ALDE：few-shot active learning 可以高效优化；
- autonomous enzyme engineering：ML + biofoundry 可以在无人干预下多轮优化；
- PRAXIS：agent 可以自主选择实验并持续学习局部 landscape。

因此 Route 06 的新问题不能是：

> “实验结果反馈给模型。”

## 8.2 新版本定义

Route 06 改成：

> **实验不是 reward 的来源，而是对整个 design inference system 的校准信号。**

每轮实验更新：

\[
\{
Generator,
Process\ Verifier,
Search\ Policy,
Compute\ Allocator,
Teacher\ Competence,
Acquisition
\}.
\]

## 8.3 核心数据：proxy failure，而不是只收集 winners

最值钱的样本包括：

### Teacher-disagreement winner

\[
R_{\rm proxy}(x_A)
<
R_{\rm proxy}(x_B)
\]

但：

\[
R_{\rm exp}(x_A)
\gg
R_{\rm exp}(x_B).
\]

### Confident failure

模型非常确信成功，但实验失败。

### Surprising positive

多种计算方法都不看好，但实验成功。

这些样本最能校准系统认知边界。

## 8.4 实验 acquisition 应优化两种价值

候选 \(x\) 的实验价值：

\[
A(x)
=
\lambda_u
E[Utility]
+
\lambda_i
E[Information\ Gain].
\]

即一部分 plate 用来找更好的蛋白，一部分 plate 用来让模型知道自己哪里错。

这比单纯 UCB 或 greedy 更适合作为 Route 09 的数据来源。

## 8.5 成功指标

必须同时出现：

\[
HitRate_{r+1}>HitRate_r
\]

\[
ComputePerHit_{r+1}<ComputePerHit_r
\]

\[
CalibrationError_{r+1}<CalibrationError_r.
\]

更强的是：

\[
SearchBudget_{r+1}<SearchBudget_r.
\]

## 8.6 创新性

- ordinary DPO/RL/active learning：2/5
- experiment-calibrated inference system：**4.5/5**
- 可行性：3.5–4/5（取决于实验吞吐）
- 论文潜力：Nature Methods / NMI
- Nature/Science：若多 task、多轮 prospective 且出现明显 self-improvement，有较高潜力

Route 06 是 Route 09 的前置系统，但二者目标不同：Route 06 追求**当前 target 的性能持续变好**，Route 09 追求**从这些实验中形成跨 target 可迁移的新知识**。

---

# 9. 新 Route 07 — Geometric Black-Box Protein Optimization

## 9.1 核心重述

蛋白设计不是：

\[
\text{generate many}
\rightarrow
\text{pick best}.
\]

更自然地是：

\[
\max_{x\in\mathfrak P}
R_{\rm exp}(x)
\]

其中：

- \(\mathfrak P\)：可行蛋白状态空间；
- \(R_{\rm exp}\)：昂贵、带噪、无解析梯度的实验函数。

因此：

> **Protein design = black-box optimization on learned biological geometry.**

## 9.2 最值得先做的版本：Projected Robust Riemannian Zeroth-Order Optimization

在 learned protein manifold 的 tangent space 中选方向：

\[
u_j\in T_x\mathcal M.
\]

构造：

\[
x_j^+
=
Retr_x(\mu u_j),
\qquad
x_j^-
=
Retr_x(-\mu u_j).
\]

只通过实验得到：

\[
R(x_j^+),R(x_j^-).
\]

估计内禀梯度：

\[
\hat g
=
\sum_j
\frac{R(x_j^+)-R(x_j^-)}{2\mu}
u_j.
\]

## 9.3 96-well plate 被重新定义

48 个 paired directions：

\[
(u_1^+,u_1^-),...,(u_{48}^+,u_{48}^-)
\]

可以把一块 96-well plate 解释为：

> **noisy experimental gradient measurement device。**

这比“96 个独立 top candidates”有完全不同的信息结构。

## 9.4 最关键科学假设

\[
\boxed{
d_{\rm functional}
\ll
D_{\rm sequence/structure}
}
\]

即蛋白功能真正可工程化的上升方向可能位于低维 intrinsic subspace。

若实验证明 query complexity 主要随：

\[
d_{\rm eff}
\]

而不是 ambient dimension 增长，这不只是算法结果，而可能揭示蛋白 fitness landscape 的基础结构。

## 9.5 与已有工作边界

- Bayesian optimization / active learning 已成熟；
- latent manifold optimization 已有；
- Riemannian protein generation 已有；
- Riemannian zeroth-order theory 2026 发展很快。

本次检索中尚未发现把**robust low-dimensional Riemannian ZO + wet-lab paired perturbation**作为 full protein engineering 主方法的成熟直接先例。

## 9.6 创新性

- 创新性：**4.5/5**
- 数学深度：**5/5**
- PoC 可行性：**4/5**
- 首篇可不训练新大模型
- 论文潜力：ICML/ICLR/NeurIPS/NMI/Nature Methods
- Nature/Science：如果得到“低维可工程化子空间”并跨多 protein family 验证，潜力很高

这是当前最建议立即开展的全新路线之一。

---

# 10. 新 Route 08 — Adaptive Multi-Fidelity Protein Intelligence

## 10.1 为什么“AI + MD”本身不新

已有工作已经覆盖：

- AlphaFlow/BioEmu：用 MD ensembles 教 AI；
- MDGen：生成 trajectory；
- Energy-Based Alignment：用物理能量校准生成分布；
- 多种 pipeline：AI 设计后跑 MD；
- Boltz-ABFE：AI 结构初始化自由能计算；
- MLFF / enhanced sampling：AI 加速 physics。

所以不能把：

```text
AI → 100 ns MD → experiment
```

作为论文创新。

## 10.2 新版本定义

Route 08 的核心是：

> **让系统学习“什么时候 MD 值得做、做哪一种、做多久、做哪个区域、何时升级到 FEP/QM/MM，以及什么时候直接去实验”。**

定义 fidelity：

\[
f\in
\{
AI,
relaxation,
shortMD,
longMD,
enhanced,
free-energy,
ML/MM,
QM/MM,
experiment
\}.
\]

每个 oracle：

\[
y_f(x)
=
z(x)
+
b_f(x)
+
\epsilon_f
\]

其中 \(z(x)\) 是 latent true experimental fitness，\(b_f(x)\) 是 input-dependent bias。

## 10.3 Value of Simulation

\[
VoS(x,a)
=
\mathbb E[
U(D\cup y_a(x))
-
U(D)
]
-
\lambda C(a).
\]

若：

\[
VoS<0
\]

则不运行。

更进一步，action 不是只有“是否 MD”，而是：

\[
a=
(method,duration,replicas,region,environment,CV).
\]

## 10.4 Experiment-Calibrated Physics Competence

实验回来后不仅更新 AI，还更新：

\[
P(
f\text{ reliable}
\mid
protein\ class,
task,
state
).
\]

系统可能学到：

- short MD 对某类 binder 有用；
- 对另一类稳定蛋白几乎没有 ranking value；
- 某 force field 对 metalloprotein 有系统 bias；
- 某类 enzyme 必须升级到 enhanced sampling 或 QM/MM。

这才是 physics loop 的核心知识。

## 10.5 最有价值的应用：enzyme

enzyme 中必须考虑：

- catalytic conformational occupancy；
- water network；
- loop gating；
- substrate preorganization；
- reaction barrier。

可定义：

\[
P_{\rm NAC}
=
P(
\text{near-attack conformation}
).
\]

静态 active-site RMSD 很好但 \(P_{\rm NAC}\) 很低的设计，可能实验上仍失败。

## 10.6 创新性

- 固定 MD filter：1–2/5
- adaptive candidate-specific physics routing：**4.5/5**
- 可行性：3.5/5
- 论文潜力：ICML/NMI/Nature Methods
- 主刊潜力：若多 task prospective 证明同预算下显著提升 hit rate，并发现可迁移的“simulation-worthy phenotype”，较高

Route 08 是把“AI 不可能完全替代 MD/实验”这一现实约束变成方法学创新，而不是工程妥协。

---

# 11. 新 Route 09 — Interventional Protein World Model

## 11.1 这是本轮新增路线中最重要的长期方向

PRAXIS 已经表明模型可以通过行动获得新知识；ESM 世界模型工作表明 protein foundation model 可以形成非常广泛的 observational representation；Robin/STELLA 等展示了 biological agentic discovery 的发展趋势。

下一步真正值得做的不是再建一个：

> autonomous active-learning protein lab。

而是：

> **一个通过主动干预持续更新、能够跨蛋白/跨 assay 转移实验规律的 Interventional Protein World Model。**

## 11.2 Observational world model 与 interventional world model 的区别

传统 PLM：

\[
p(S,X,F)
\]

主要学习自然界和数据库里已经发生过的共现关系。

新的 world model 应学习：

\[
P(
Y_{t+1}
\mid
S,X,
do(M),
E,
H_t
)
\]

其中：

- \(do(M)\)：我们主动施加的 mutation/design intervention；
- \(E\)：实验环境；
- \(H_t\)：累计实验经验；
- \(Y\)：activity、stability、expression、specificity、dynamics 等结果。

也就是说，模型学习：

> “如果我改变某个 residue/fragment/geometry，在这个环境下会发生什么？”

## 11.3 最关键的三个升级

### A. Persistent Cross-Campaign Experimental Memory

PRAXIS 在一个 GH1 campaign 内共享 memory。

Route 09 要求：

```text
protein A campaign
protein B campaign
protein C campaign
...
→ persistent experimental foundation memory
```

让下一次新蛋白实验从过去全部经验中受益。

### B. Causal / Mechanistic Latent State

不只拟合：

\[
sequence\rightarrow fitness.
\]

而学习潜在机制变量，例如：

- expression；
- foldability；
- conformational occupancy；
- substrate recognition；
- catalytic turnover；
- binding thermodynamics。

最终：

\[
sequence
\rightarrow
mechanism
\rightarrow
phenotype.
\]

### C. Hypothesis-Discriminating Experiment Design

每轮不只问：

> 哪个 variant 可能最好？

还问：

> 哪个实验最能区分两个 competing mechanistic hypotheses？

例如：

\[
H_1:
\text{specificity 由 first-shell binding 决定}
\]

\[
H_2:
\text{specificity 主要由 distributed allosteric network 决定}.
\]

实验 acquisition：

\[
a^\star
=
\arg\max_a
I(H;Y_a)
\]

即最大化 hypothesis information gain。

## 11.4 为什么这比 PRAXIS 更进一步

PRAXIS 已经证明 autonomous interaction 可在一个有限 combinatorial space 内优化并产生额外 biological insight，但其主算法仍是 ProteinNPT + UCB，且并未证明：

- 从一个 enzyme 学到的实验规律迁移到另一 family；
- 显式区分 causal mechanism；
- 基于机制不确定性设计实验；
- experiment-derived knowledge 被写回 general protein foundation model；
- sequence、structure、dynamics、physics 和 phenotype 被统一进一个 intervention model。

Route 09 的真正 headline 应当是这些能力，而不是“机器人自动做实验”。

## 11.5 最小可行路线

第一篇不应直接做 universal model。

选择 5–20 个相关但不同的 proteins/campaigns，训练：

\[
MetaWorld(
sequence,
structure,
assay,
intervention,
history
)
\rightarrow
phenotype
\]

然后 leave-one-protein-out：

1. 用其他 proteins 的 experimental history 预训练；
2. 新 protein 只给 8/16/32 个实验；
3. 比较是否显著优于从零 active learning；
4. 再比较信息增益型 experiment selection 是否能更快恢复 mechanistic map。

## 11.6 最强科学结论

如果发现某些设计规律：

- cross-family transferable；
- experiment-derived；
- observational PLM 中不明显；
- 可被独立实验验证；

则可以形成：

> **AI 通过实验交互学到了自然数据库中不存在的新蛋白规律，并能把这种知识迁移到未见蛋白。**

这才真正有 Nature/Science 级别的故事。

## 11.7 创新性

- autonomous protein engineering：已经存在，2/5
- local experimental active learning：已经存在，2/5
- cross-campaign interventional protein world model：**5/5**
- 可行性：**2.5–3/5**
- 湿实验要求：很高
- 数据资产价值：极高
- Nature/Science 潜力：**最高**

Route 09 应作为长期旗舰，不宜作为第一阶段项目。

---

# 12. 新 Route 10 — Stratified Hybrid Sequence–Structure Dynamics

## 12.1 为什么需要一条真正的“新生成模型数学路线”

现在 joint sequence–structure models 大多把 sequence channel 和 structure channel 放在同一 network 里联合预测，但这不等于两者被建模为同一种物理/数学过程。

固定 sequence 下，构象变化是连续的：

\[
X_t\in\mathcal M_s.
\]

sequence mutation 后：

\[
s\rightarrow s'
\]

系统跳到另一个构象空间：

\[
\mathcal M_{s'}.
\]

整体更自然地是：

\[
\mathfrak P
=
\bigsqcup_s
\mathcal M_s.
\]

这不是一个单一光滑 manifold，而更接近 stratified state space。

## 12.2 新版本定义

> **Stratified Hybrid Sequence–Structure Dynamics：把 amino-acid mutation 作为 strata 间 jump，把 conformational change 作为 stratum 内 continuous flow/diffusion。**

连续部分：

\[
dX_t
=
b_\theta(S_t,X_t,t)dt
+
\sigma dW_t.
\]

离散部分：

\[
S_t
\rightarrow
S_t'
\]

按照：

\[
q_\theta(
S_t'
\mid
S_t,X_t,t
)
\]

发生 jump。

## 12.3 与普通 joint flow 的区别

普通 joint flow：

> 同一个网络同时预测 sequence 与 coordinates。

Route 10：

> 给出统一 continuous-time stochastic process，其 generator 同时包含 continuous diffusion operator 与 discrete jump operator。

因此可以直接研究：

- mutation rate；
- conformational relaxation；
- minimal-action path；
- sequence change 后 structure relaxation；
- state-dependent mutation proposals；
- topology/connectivity strata。

## 12.4 与 2026 数学进展的关系

Sticky Jump Diffusions 等工作开始从统一 stochastic process 角度连接 discrete 与 continuous diffusion；stratified learning 开始系统研究不同 intrinsic dimension strata 的数据。

本轮检索没有发现这一完整 formulation 已经成为 full-protein joint sequence–structure design 的成熟主框架。

## 12.5 最小 PoC

不要从全原子开始。

选择：

- sequence categorical state；
- backbone \(SE(3)^N\)；
- fixed length；
- single chain。

比较：

1. MultiFlow-like joint model；
2. independent sequence + structure dynamics；
3. proposed hybrid jump–flow。

重点看：

- sequence–structure coupling；
- mutation后局部结构 relaxation；
- path likelihood；
- conditional designability；
- OOD compositional generalization。

## 12.6 创新性

- 创新性：**5/5**
- 理论深度：**5/5**
- 实现风险：**5/5**
- 短期可行性：2/5
- 论文潜力：ICLR/ICML/NeurIPS，若理论完整则非常强
- Nature/Science：取决于是否带来实际前所未有能力，而不是数学形式本身

这是最“新模型范式”的路线，但不应该和 Route 04/07 同时重投入。

---

# 13. 更新后的 Route 01–10 总表

| Route | 最新定位 | 核心新问题 | 创新性 | 可行性 | 最合理论文层级 | 建议 |
|---|---|---|---:|---:|---|---|
| 01 | Adaptive Scientific Oracle Graph | 哪个模型/物理 oracle 值得在当前 candidate 上调用？ | 3.5/5 | 5/5 | 工程/NMI/Methods | **立即做平台** |
| 02 | Experience-Conditioned Target Adaptation | 能否从历史 campaign 学会如何用极少实验适应新 target？ | 4/5 | 4/5 | ICLR/NMI/Methods | **短期主线候选** |
| 03 | Competence-Routed Scientific Distillation | 不同科学 teacher 在哪里、何时最可信？ | 4/5 | 4/5 | ICLR/ICML/NMI | **中期模型基础** |
| 04 | Protein Process Intelligence | 中间生成状态未来值是多少，是否值得继续/修复/多算？ | 4.5/5 | 4/5 | ICLR/ICML/NMI/Methods | **最高优先** |
| 05 | Foveated Adaptive Multiresolution | 哪些 residue/region 值得 all-atom/deep compute？ | 4.5/5 | 3.5/5 | ICLR/ICML/NMI/Methods | **核心架构线** |
| 06 | Experiment-Calibrated Self-Improvement | 实验能否校准整个推理系统而不只是 generator？ | 4.5/5 | 3.5/5 | Methods/NMI/主刊 | **湿实验主线** |
| 07 | Geometric Black-Box Optimization | 实验优化是否只需要低维内禀方向？ | 4.5/5 | 4/5 | ICML/ICLR/Methods | **立即 PoC** |
| 08 | Adaptive Multi-Fidelity Protein Intelligence | 什么时候、在哪里、用多少 physics 最值得？ | 4.5/5 | 3.5/5 | ICML/NMI/Methods | **强新路线** |
| 09 | Interventional Protein World Model | AI 能否通过实验获得可迁移的新蛋白规律？ | 5/5 | 2.5–3/5 | Nature/Science | **长期旗舰** |
| 10 | Stratified Hybrid Sequence–Structure Dynamics | 序列 jump 与构象 flow 能否成为统一随机过程？ | 5/5 | 2/5 | ICLR/ICML/NeurIPS | **高风险理论线** |

---

# 14. 哪些路线应该合并，哪些必须保持独立

## 14.1 Route 03 + 04 + 05 不建议做成三个完全独立大模型

最合理的中期 generator 是：

```text
Route 03:
heterogeneous knowledge source
        │
        ▼
Route 04:
process value / trajectory intelligence
        │
        ▼
Route 05:
adaptive resolution + depth
```

即：

\[
Teacher\ competence
\rightarrow
Process\ value
\rightarrow
Compute\ allocation.
\]

Route 03 告诉模型“该听谁”；Route 04 告诉模型“当前状态值不值得继续”；Route 05 决定“哪里花多少模型算力”。

## 14.2 Route 07 与 Route 04 是互补而非重复

Route 04 优化：

> 一次 generative trajectory 如何聪明地走完。

Route 07 优化：

> 在多轮实验中，下一个蛋白设计方向应该往哪里走。

一个是 inference-time process control，一个是 experiment-level black-box optimization。

## 14.3 Route 08 与 Route 05 也必须区分

Route 05：

> 神经网络内部的 resolution/depth compute。

Route 08：

> 外部科学计算 fidelity：MD/FEP/QM/MM/experiment。

二者可以共享 value-of-computation，但 action space 完全不同。

## 14.4 Route 06 与 Route 09 的区别最重要

Route 06：

> **Optimize this design task better over rounds.**

Route 09：

> **Learn transferable biological knowledge from experiments.**

如果不做这一区分，Route 09 会退化成已有 PRAXIS/ORI/autonomous enzyme engineering。

---

# 15. 推荐的最终旗舰系统

长期最值得形成的统一架构不是“一个更大的 protein model”，而是：

```text
                 Persistent Experimental Memory
                           Route 09
                               ▲
                               │
          ┌────────────────────┼────────────────────┐
          │                    │                    │
          │               Wet-Lab Outcome           │
          │                  Route 06               │
          │                    ▲                    │
          │                    │                    │
     Physics Evidence ◀── Route 08 ──▶ Experiment
          ▲                    ▲
          │                    │
          └────────── Route 01 Oracle Graph
                               ▲
                               │
                      Route 07 Optimizer
                               ▲
                               │
                    Process-aware Generator
                 Route 03 + Route 04 + Route 05
                               │
                        optional Route 10
```

可以用一个统一目标表示：

\[
\max_\pi
\mathbb E
\left[
R_{\rm exp}
+
\beta I_{\rm biological}
-
\lambda C_{\rm compute}
-
\gamma C_{\rm physics}
-
\eta C_{\rm experiment}
\right].
\]

其中新增的一项：

\[
I_{\rm biological}
\]

非常重要。

传统蛋白设计只最大化 candidate fitness；Route 09 要同时最大化：

> **通过实验得到多少可迁移的新知识。**

---

# 16. 最建议的研发顺序

## Phase 0 — 立即建设：Route 01

目的不是论文，而是：

- frozen baseline；
- multi-model upper bound；
- oracle cost table；
- disagreement dataset；
- teacher factory；
- failure boundary。

没有这个平台，后续所有“更智能”方法没有可靠比较对象。

## Phase 1 — 三个低成本高信息 PoC 并行

### A. Route 07 PoC

公开 DMS + 96-query budget。

先证明：

\[
Riemannian\ ZO
>
BO/active\ learning/random
\]

在 best-fitness-vs-query 上是否成立。

### B. Route 04 PoC

收集现有 generator trajectory，训练 process value。

先证明：

\[
P(final\ success\mid x_t)
\]

在早期 timestep 是否可预测，以及 early stop 能否提升 success/GPU-hour。

### C. Route 08 PoC

用已有 experimental datasets + 选择性 short/long MD。

先回答：

> 能否提前预测“跑 MD 会不会改变 ranking”？

如果不能，完整 multi-fidelity controller 不值得继续。

## Phase 2 — Route 02 / 03

在多个 target campaign 出现后，训练：

- adaptation operator；
- teacher competence router。

这两条需要历史任务多样性，太早做容易只是 overfit 当前 target。

## Phase 3 — Route 05

只有 Route 04 的 process value 真有信号后，才让：

\[
V_{i,t},U_{i,t}
\]

控制 all-atom resolution/depth。

否则 adaptive resolution 很容易变成一个复杂但无意义的 router。

## Phase 4 — Route 06 多轮真实实验

至少 3 轮，要求同时测：

- hit rate；
- calibration；
- compute per hit；
- search budget；
- proxy-failure frequency。

## Phase 5 — Route 09

当已经积累多个独立 protein campaigns 后，再做跨 campaign experiential world model。

否则没有“世界”可学，只是另一个单蛋白 active-learning model。

## Route 10

单独由小型数学/生成建模团队探索，不建议阻塞主线。

---

# 17. 如果只选三条路线，我会选什么

## 第一：Route 07 — Geometric Black-Box Optimization

理由：

- 概念新；
- 不必先训练超大模型；
- 可以用 DMS 快速证伪；
- 能直接连接真实 96-well 实验；
- 数学合作价值高；
- 最容易形成一个清楚的“我们究竟发现了什么”的科学问题。

最强问题不是 optimizer 名字，而是：

\[
\boxed{
\text{蛋白可工程化功能空间是否低维？}
}
\]

## 第二：Route 04 — Protein Process Intelligence

理由：

- 当前文献有 search，但缺成熟 process value；
- 可以复用现有 generator；
- 很容易做 matched-compute ablation；
- 直接连接 Route 05/06/08；
- 是整个统一架构最重要的中间层。

## 第三：Route 08 — Adaptive Multi-Fidelity Protein Intelligence

理由：

- AI、MD、实验各自都无法替代其他层；
- 这是实际蛋白设计工作流的真实 bottleneck；
- 比“再训练一个大模型”更贴近成功率；
- enzyme 场景尤其有物理必要性；
- 能形成 Value of Simulation / experiment-calibrated physics competence 等独立论文。

如果考虑长期旗舰而不是近期成功率，则把第三名替换成 **Route 09**。

---

# 18. Nature / Science 级别应该追求什么

## 18.1 不够的故事

以下结果即使很好，也更像方法论文：

- model 速度快 3×；
- RMSD 提升 10%；
- 多教师 student 变小；
- MD filter 让 hit rate 小幅增加；
- DPO 后 score 上升；
- 机器人自动做了 20 轮实验；
- 新 joint flow benchmark 第一。

## 18.2 可能达到主刊级的三类结论

### Story A — 低维实验优化规律

证明：

\[
d_{\rm functional}
\ll
D
\]

并在多个 protein families 中用极少实验快速优化新功能。

对应 Route 07。

### Story B — AI 学会什么时候需要物理

证明不同设计任务存在稳定、可迁移的 simulation-worthiness law：

\[
P(
MD/QM\text{ useful}
\mid
x,task
).
\]

在相同总预算下显著提升多种真实蛋白的 prospective hit rate。

对应 Route 08。

### Story C — AI 通过实验获得新的、可迁移的蛋白知识

这是最强故事。

例如：

1. 模型在 protein A–H 的实验中学习一个隐藏规律；
2. 该规律在数据库 observational model 中不明显；
3. 用它预测 completely held-out protein I；
4. 少量实验验证；
5. 进一步设计 targeted intervention 证明机制；
6. 模型在下一 family 中直接减少实验需求。

对应 Route 09。

这不是“AI 帮我们找了一个更好的蛋白”，而是：

> **AI 通过自己的实验经验学习了一条新的蛋白质生物学规律。**

这比单纯工程性能更接近 Nature/Science 的领域级叙事。

---

# 19. 建议的论文拆分

## Paper 1 — Route 07

**Intrinsic-Dimension-Aware Riemannian Zeroth-Order Optimization for Experimental Protein Engineering**

核心：
- tangent subspace；
- robust paired query；
- DMS + wet-lab；
- query complexity。

## Paper 2 — Route 04

**Process Value Models for Adaptive Protein Generation**

核心：
- intermediate state value；
- counterfactual rollout；
- stop/branch/repair；
- value of computation。

## Paper 3 — Route 08

**Value of Molecular Simulation for Protein Design**

核心：
- predict when MD changes decision；
- adaptive simulation action；
- experiment-calibrated oracle competence。

## Paper 4 — Route 05

**Foveated Protein Generation**

核心：
- residue-wise resolution；
- dynamic depth；
- matched-FLOP functional geometry。

## Paper 5 — Route 02/03

**Experience-Conditioned Adaptation and Heterogeneous Scientific Distillation**

可按结果拆开，不建议强行合一。

## Flagship — Route 06 + 09

**Learning Protein Biology through Transferable Experimental Experience**

核心：
- multiple protein families；
- persistent experimental memory；
- active interventions；
- mechanistic hypothesis discrimination；
- prospective transfer；
- model learns new biological knowledge rather than merely optimizing local fitness。

---

# 20. 最终战略判断

本轮更新后，项目最需要避免的错误，是继续把每一条路线定义成“一个更大的神经网络架构”。

真正有竞争力的下一代蛋白质 AI 研究问题已经从：

\[
\text{How do we generate a protein?}
\]

转向四个更深的问题：

\[
\boxed{
\text{Where should we search?}
}
\]

\[
\boxed{
\text{Where should we spend computation and physics?}
}
\]

\[
\boxed{
\text{Which evidence should we trust?}
}
\]

\[
\boxed{
\text{What new biological knowledge can experiments teach the model?}
}
\]

因此新的路线组合可以概括为：

\[
\boxed{
\text{Learned Prior}
+
\text{Process Intelligence}
+
\text{Geometric Optimization}
+
\text{Adaptive Physics}
+
\text{Experimental Experience}
}
\]

其中真正最值得长期追求的终局，不是一个只从 UniProt/PDB 学习的 foundation model，而是：

> **一个能够提出蛋白设计、选择最有价值的计算和实验、从成功与失败中学习、形成可迁移的机制知识，并在下一次全新蛋白问题上用更少实验做得更好的自我改进科学模型。**

这也是新 Route 09 最核心的意义。

---

# 参考文献与本轮关键 prior art

## 项目内本轮综述

1. `protein_routes_03_06_academic_review_2026-08-30.md`
2. `mathematical_optimization_for_protein_design_review_route07_2026-08-30.md`
3. `AI_MD_experiment_multifidelity_protein_design_review_2026-08-30.md`
4. Brooks C, Notin P, Romero PA. **Learning protein function through autonomous experimental interaction.** bioRxiv, 2026. doi:10.64898/2026.08.14.744985.

## 蛋白生成、对齐与实验反馈

5. Widatalla T, et al. **Aligning protein-generative models to experimental fitness with ProteinDPO.** *Nature Methods*. 2026.
6. Jiang K, et al. **Rapid in silico directed evolution by a protein language model with EVOLVEpro.** *Science*. 2025.
7. Tran VQ, et al. **Rapid directed evolution guided by protein language models and epistatic interactions.** *Science*. 2026;392:eaea1820.
8. Singh N, et al. **A generalized platform for artificial intelligence-powered autonomous enzyme engineering.** *Nature Communications*. 2025;16:5648.
9. Frey NC, et al. **Lab-in-the-loop therapeutic antibody design with deep learning.** bioRxiv, 2025.
10. Yao J, et al. **Functional protein design and enhancement with ontology reinforcement iteration.** *Nature Communications*. 2026.
11. Xiong J, et al. **Property guidance for protein sequence generative models with ProteinGuide.** *Nature Biotechnology*. 2026.
12. Teufel F, et al. **Few-shot Protein Fitness Prediction via In-context Learning and Test-time Training (PRIMO).** arXiv, 2025.
13. Shang J, et al. **Accurate and efficient protein embedding using multi-teacher distillation learning.** *Bioinformatics*. 2024.
14. Campbell A, et al. **Generative Flows on Discrete State-Spaces: Enabling Multimodal Flows with Applications to Protein Co-Design.** 2024.
15. Chu AE, et al. **An all-atom protein generative model (Protpardelle).** *PNAS*. 2024.
16. Qu W, et al. **P(all-atom) Is Unlocking New Path For Protein Design (Pallatom).** *ICML*. 2025.
17. Didi K, et al. **Scaling Atomistic Protein Binder Design with Generative Pretraining and Test-Time Compute (Proteína-Complexa).** *ICLR*. 2026.

## AI × MD × physics

18. Jing B, Berger B, Jaakkola T. **AlphaFold Meets Flow Matching for Generating Protein Ensembles.** *ICML*. 2024.
19. Jing B, et al. **Generative Modeling of Molecular Dynamics Trajectories (MDGen).** *NeurIPS*. 2024.
20. Lewis S, et al. **Scalable emulation of protein equilibrium ensembles with generative deep learning (BioEmu).** *Science*. 2025.
21. Lu J, et al. **Aligning Protein Conformation Ensemble Generation with Physical Feedback.** *ICML*. 2025.
22. Sabanza-Gil V, et al. **Best practices for multi-fidelity Bayesian optimization in materials and molecular research.** *Nature Computational Science*. 2025.
23. Eckmann P, et al. **MF-LAL: Drug Compound Generation Using Multi-Fidelity Latent Space Active Learning.** *ICML*. 2025.
24. Contreras Arredondo S, et al. **Learning the committor without collective variables.** *Nature Computational Science*. 2026.

## 数学优化与新几何

25. Ma S, Huang H. **Riemannian Zeroth-Order Gradient Estimation with Structure-Preserving Metrics for Geodesically Incomplete Manifolds.** *ICLR*. 2026.
26. Ma Y, Li C, Zhang S. **Projection-robust zeroth-order optimization on manifolds under heavy-tailed oracle noise.** 2026.
27. Martinez R, Tang R, Lin L. **A Deep Generative Approach to Stratified Learning.** arXiv:2604.10650, 2026.
28. Jutras-Dubé P, et al. **Sticky Jump Diffusions: A Unifying View of Masked, Continuous, and Hybrid Diffusion.** arXiv:2607.10951, 2026.
29. Kuhn D, Shafiee S, Wiesemann W. **Distributionally Robust Optimization.** *Acta Numerica*. 2025.

## Agentic science 与 world models

30. Ghareeb AE, et al. **A multi-agent system for automating scientific discovery.** *Nature*. 2026;655:497–505.
31. Canty RB, Abolhasani M. **The past, present and future of self-driving laboratories.** *Nature Reviews Chemistry*. 2026.
32. Candido S, et al. **Language Modeling Materializes a World Model of Protein Biology.** bioRxiv, 2026.
33. Jin R, et al. **STELLA: Towards a Biomedical World Model with Self-Evolving Multimodal Agents.** bioRxiv, 2026.
34. **Towards the construction of a virtual yeast.** *Nature*. 2026.
35. Hedman M, et al. **Step-DAD: Semi-Amortized Policy-Based Bayesian Experimental Design.** *ICML*. 2025.

---

## Novelty 声明

本文对“尚未发现成熟直接先例”的判断基于截至 **2026-08-30** 本轮公开文献调研与项目内 prior-art review。它不构成专利法律意义上的 novelty opinion，也不能排除尚未公开、未被索引或正在投稿的工作。

若正式立项 Route 07–10，建议在写论文前分别做专项检索：

- `Riemannian zeroth-order protein engineering`
- `experimental gradient protein optimization`
- `value of simulation protein design`
- `adaptive molecular dynamics protein design`
- `interventional protein world model`
- `causal active learning protein engineering`
- `experimental continual learning protein model`
- `stratified protein generative model`
- `jump diffusion sequence structure protein`
- `meta-learning generative protein adaptation experimental`
