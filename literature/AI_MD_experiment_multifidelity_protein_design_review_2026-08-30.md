# AI–分子动力学–实验融合的多保真蛋白质设计：从生成模型、构象系综到自适应物理闭环的研究综述与技术路线

**版本：2026-08-30**  
**文档类型：学术综述 / 方法学路线评估 / 新模型设计建议**  
**主题：Generative AI × Molecular Dynamics × Free-Energy / QM-MM × Wet-Lab Feedback × Multi-Fidelity Optimization**

---

## 摘要

生成式人工智能正在迅速改变蛋白质设计，但“生成出静态结构”与“获得在真实环境中稳定、动态合理且具有目标功能的蛋白质”仍然不是同一个问题。2024–2026 年的文献显示，蛋白质领域正在同时沿五条路线发展：第一，AlphaFlow、MDGen、BioEmu 等模型尝试从分子动力学（molecular dynamics, MD）轨迹中学习蛋白质构象系综与动力学统计；第二，Energy-Based Alignment 等工作直接利用物理能量反馈校准生成模型；第三，越来越多蛋白设计工作把 MD 作为生成后的物理筛选步骤；第四，机器学习力场、增强采样、committor learning 和自由能方法正在降低高精度物理计算的成本；第五，ProteinDPO、EVOLVEpro、ALDE、ORI 等工作证明真实实验反馈可以通过 preference alignment、active learning 或 reinforcement learning 重新塑造蛋白质模型。

这些发展共同支持一个更一般的观点：**未来的蛋白质设计系统不应试图让 AI 替代 MD 或实验，而应把 AI、不同层级的物理模拟与湿实验视为成本和误差结构不同的多保真 oracle（multi-fidelity oracles），由一个可学习的控制器动态决定“对哪个候选、在什么阶段、使用哪一级计算或实验最有价值”。** 这一问题与 multi-fidelity Bayesian optimization、value of information、optimal experimental design、active learning 和 stochastic control 具有直接联系。

本文系统梳理 2024–2026 年 AI 蛋白设计、蛋白构象生成、MD surrogate、physics alignment、增强采样、自由能计算、ML force field、实验反馈和 multi-fidelity optimization 的代表工作，并比较它们的技术边界。本文认为，简单的“AI → 100 ns MD → 实验”已经不足以构成显著方法学创新；真正仍具有较大空间的是一个 **Adaptive Multi-Fidelity Protein Design（AMFPD）** 框架：利用生成模型进行大规模 proposal，使用 uncertainty / process verifier 判断物理风险，根据 candidate- and task-dependent 的 expected value of simulation 动态选择 minimization、short MD、long MD、enhanced sampling、FEP/ABFE、ML/MM、QM/MM 或直接实验，再用高保真结果持续校准低保真 surrogate、oracle competence model 和基础生成模型。

对 binder、stability engineering 与 enzyme design 而言，最优 fidelity hierarchy 明显不同。尤其在 enzyme design 中，静态 active-site geometry 不能替代 catalytic conformational occupancy、water network、loop gating、substrate preorganization 和 reaction barrier，因此 AI–MD–QM/MM–experiment 的统一框架具有更强的科学必要性。若能够在固定总预算下显著提高 prospective wet-lab hit rate，并证明系统能够学习“什么时候 MD 值得运行、MD 应运行多久、哪些区域需要更高分辨率以及何时必须升级到 QM/MM 或实验”，这一方向具有独立的方法学价值，并可能成为现有 protein process intelligence、adaptive computation 和 experimental alignment 路线的重要物理基础。

---

# 1. 引言：AI 不是 MD 的替代品，MD 也不是实验的替代品

近年的蛋白质生成模型使大规模搜索序列与结构空间成为现实。从 RFdiffusion、ProteinMPNN 到全原子扩散和 joint sequence–structure models，计算机可以在极短时间内产生大量结构合理、结构预测置信度很高的候选。然而蛋白质的功能最终发生在一个具有温度、溶剂、离子、构象涨落、配体和细胞环境的物理系统中，而不是单个静态 PDB snapshot 中。

这一差异可以用三个不同的概率对象表示。

静态结构模型近似学习：

\[
p_{\mathrm{data}}(X\mid s,C),
\]

其中 \(s\) 是 sequence，\(X\) 是结构，\(C\) 是条件。

平衡统计力学关心的是：

\[
p_{\mathrm{eq}}(X\mid s,C)
=
\frac{1}{Z}e^{-\beta U(X;s,C)}.
\]

动力学问题进一步关心：

\[
p(X_{t+\Delta t}\mid X_t,s,C),
\]

以及 metastable state、transition pathway 和 kinetic rates。

最终蛋白工程真正想优化的是实验 fitness：

\[
R_{\mathrm{exp}}(s,X,\mathrm{environment}),
\]

而这个函数通常既不可解析、不可微，又极其昂贵。

因此，AI、MD 和实验不是三个可相互替代的版本，而是三个具有不同 inductive bias、成本和 fidelity 的信息源。

- **AI**：低成本、大规模、具有数据驱动先验，但可能继承训练集 bias 或产生 proxy exploitation。
- **MD/physics**：中到高成本、提供动态和能量信息，但受 force field、sampling 和 simulation setup 限制。
- **实验**：最接近目标真实世界，但成本最高、吞吐量最低，且同样具有 assay noise 和 context dependence。

从这一角度出发，蛋白设计应被重新表述为：

> **在有限计算和实验预算下，对多个不同 fidelity 的信息源进行动态分配，以最大化真实实验成功率。**

这比“AI 与 MD 谁更准确”更接近真正的问题。

---

# 2. AlphaFold 给予的启示：不同信息源不需要被强行压缩成一个模块

将 AlphaFold 作为类比是有启发性的，但需要技术上更精确地理解。AlphaFold 3 并不是简单由“蛋白大语言模型 + 数据库搜索”组成。AF3 仍使用 MSA/evolutionary information，但相较 AF2 大幅弱化了 MSA processing，以 Pairformer 作为主要表示学习模块，并使用 diffusion module 直接生成原子坐标 [1]。

真正值得借鉴的不是 AF3 的具体模块，而是更普遍的思想：

> **数据先验、进化信息、学习表示与生成过程可以发挥不同作用，不必强迫一个网络独自承担全部信息。**

在 protein design 中同样可以把系统拆为：

\[
\text{Learned Prior}
+
\text{Physical Evidence}
+
\text{Experimental Evidence}.
\]

AI 最适合解决高维搜索问题；物理模拟最适合约束 AI 不容易可靠学习的局部动力学、能量和环境依赖；实验最终负责定义真正的 objective。

---

# 3. 第一条文献线：用 MD 数据训练 AI，使模型学习构象系综

## 3.1 AlphaFlow：从 single-structure predictor 转向 ensemble generator

Jing、Berger 和 Jaakkola 在 ICML 2024 提出 AlphaFlow / ESMFlow，将 AlphaFold 和 ESMFold 改造为基于 flow matching 的 sequence-conditioned conformational ensemble generator [2]。除了 PDB ensemble 外，模型还在 all-atom MD ensemble 上训练，并能够对 unseen proteins 重现一定程度的：

- conformational flexibility；
- atomic positional distributions；
- RMSF；
- higher-order ensemble observables；
- transient contacts。

AlphaFlow 的重要意义不是“替代 MD”，而是证明：

> **MD 可以作为高成本 teacher，将构象统计信息蒸馏进快速生成模型。**

这直接支持“slow physics → fast model”的技术方向。

---

## 3.2 MDGen：生成的对象从结构扩展到 trajectory

MDGen 在 NeurIPS 2024 提出 generative modeling of molecular trajectories [3]。其思想比普通 ensemble generator 更进一步：通过不同条件方式，同一生成模型可以用于：

- forward simulation；
- transition-path sampling；
- trajectory upsampling；
- trajectory inpainting；
- 初步的 dynamics-conditioned molecular design。

MDGen 表明，未来 AI surrogate 不一定只预测：

\[
X \rightarrow score
\]

或：

\[
s\rightarrow \{X_i\},
\]

而可以直接学习 trajectory distribution：

\[
p_\theta(X_{0:T}\mid s,C).
\]

这对于将 MD “蒸馏”进设计系统十分重要。

---

# 4. BioEmu：目前“AI 学习 MD + 实验”的代表性里程碑

BioEmu 2025 年发表于 *Science*，是目前最重要的 protein ensemble generative models 之一 [4]。BioEmu 的训练同时使用：

- 大规模结构信息；
- 超过 200 ms 的 molecular dynamics simulation；
- experimental stability information。

其目标不是输出一个单一结构，而是快速采样 equilibrium-like conformational ensembles，并在多个体系中捕获：

- cryptic pocket opening；
- local unfolding；
- domain rearrangements；
- relative free-energy differences。

这说明一个非常重要的方向已经得到强证据：

\[
\boxed{
\text{PDB / predicted structures}
+
\text{MD}
+
\text{experimental thermodynamics}
\rightarrow
\text{fast ensemble model}
}
\]

也就是说，AI 和 MD 并不需要保持完全独立；高成本 physics 可以在训练时被“编译”进低成本生成模型。

---

# 5. 但 BioEmu 也说明：AI ensemble 仍然不能被等同于真实 MD

2026 年已有专门的 BioEmu evaluation 工作指出，在部分体系中 BioEmu 仍可能：

- 不能正确再现 mutation-induced conformational population shift；
- 对高能构象赋予不合理权重；
- 不能稳定得到正确 Boltzmann-weighted ensemble；
- 对 ensemble docking 的改进有限 [5]。

2025–2026 年多篇 protein conformational ensemble review 也反复指出，目前 generative ensemble models 仍面临：

1. state coverage 不等于 state probability 正确；
2. equilibrium distribution 不等于 kinetics 正确；
3. unseen environmental conditions 的 transferability 不可靠；
4. ligand、membrane、pH、PTM 等 context dependence 仍不足；
5. generation uncertainty 与真正的 physical uncertainty 并未统一 [6–8]。

因此一个合理的未来方向并不是：

> “既然有 BioEmu，就不需要 MD。”

而是：

> **让 BioEmu-like model 成为低成本 physics surrogate，在模型不确定或任务超出训练分布时继续调用真正的 MD。**

---

# 6. 第二条文献线：使用物理反馈直接校准生成模型

## 6.1 Energy-Based Alignment：physical feedback 可以成为 alignment signal

Lu 等人在 ICML 2025 提出 Energy-Based Alignment（EBA）[9]。该工作关注一个关键问题：

> generative model 可以产生多种 conformations，但这些 states 的相对概率是否符合物理能量关系？

EBA 使用 physical model feedback 对生成的 protein conformation distribution 进行 alignment，使模型更合理地平衡不同 conformational states。

这一工作和 ProteinDPO 的逻辑具有有趣的平行关系：

- ProteinDPO：用 experimental fitness preference 对齐 protein generator；
- EBA：用 physical energy feedback 对齐 protein ensemble generator。

因此一个自然推广是：

\[
\text{AI preference}
+
\text{physics preference}
+
\text{experimental preference}
\]

形成多级 alignment。

但如果只是将 MD score 放进 DPO loss，创新并不大。更值得研究的是：

> 不同 candidate / task 下，哪个 fidelity 的 preference 最可信？

---

# 7. 第三条文献线：AI 设计后用 MD 过滤已经存在，因此“加入 MD”本身不是创新

多个 protein design 工作已经在 generation 后增加 molecular dynamics validation。

例如 GRACE 将 RFdiffusion、ProteinMPNN、enzyme annotation、solubility analysis 和 MD simulation 串联，并进行了 de novo carbonic anhydrase 的实验验证 [10]。2025 年还有针对 carbon monoxide dehydrogenase / carbonic anhydrase 的 generative model + MD + experimental validation 工作 [11]，以及 ProteinMPNN 与 physics/MD 混合筛选 peptide inhibitor 的工作 [12]。

这些工作证明：

> **MD 可以作为 AI design funnel 中有效的过滤器。**

但其通常采用固定流程：

\[
\text{Generate}
\rightarrow
\text{Filter}
\rightarrow
\text{MD selected candidates}
\rightarrow
\text{Experiment}.
\]

其主要问题是 MD 调用策略通常由人工预先设定：

- top 10 跑 MD；
- 每个跑 100 ns；
- 用相同 force field；
- 计算相同 observables。

因此，论文如果只提出：

> “我们生成蛋白后加入 100 ns MD，因此更可靠。”

到 2026 年已经不足以形成显著方法创新。

---

# 8. 第四条文献线：AI 反过来也可以加速 MD

AI–MD 融合并不是单向的“MD 验证 AI”。

机器学习目前至少以四种方式加速 physics：

1. 学习 collective variables；
2. 进行 adaptive / enhanced sampling；
3. 学习 force fields；
4. 直接成为 trajectory / ensemble surrogate。

这使得未来系统可以把 MD 做成**多层级 physics stack**，而不是单一昂贵步骤。

---

# 9. Enhanced Sampling：真正困难的不是模拟 100 ns，而是采到正确事件

标准 MD 最大的问题往往不是单步计算，而是 rare events。

如果功能依赖：

- open ↔ closed transition；
- loop gating；
- cryptic pocket opening；
- ligand association/dissociation；
- catalytic preorganization；

那么 100 ns trajectory 可能什么也没有看到。

2025 年 *Nature Computational Science* 的 probability-based rare-event sampling work 和 committor-based enhanced sampling work进一步强调：对于复杂系统，寻找真正的 transition-state ensemble 和 reaction coordinate 才是关键 [13]。

2026 年 *Nature Computational Science* 的 **Learning the committor without collective variables** 使用 geometric GNN 直接从 atomic coordinates 学习 committor function，并能够定位影响 transition 的原子 [14]。

这对 protein design 有非常直接的启示：

> “MD fidelity”不能简单用 simulation length 表示。

真正的 action space 应该包括：

\[
a_{\mathrm{physics}}
=
(
\text{method},
\text{duration},
\text{replicates},
\text{region},
\text{collective variables}
).
\]

某些问题的 10 ns enhanced sampling 可能比 1 μs naive MD 信息量更高。

---

# 10. Machine-Learning Force Fields：MD 与 QM 之间正在出现新的 fidelity 层

2025–2026 年 ML force field（MLFF）快速进入 biomolecular dynamics。最新综述通常将其分为：

- ML-assisted classical force-field parametrization；
- end-to-end ML potentials；
- universal / fragment-based MLFF。

目标是在传统 MM 的效率与 quantum chemistry 的精度之间建立新的 trade-off [15]。

2026 年关于 **ML/MM enzymology** 的 Perspective 更明确指出，ML interatomic potentials 可能以接近 MM 的成本提供近量子精度，为大规模 reactive enzyme simulation 建立新层级 [16]。

MAPLE 等 2026 年工作则开始将 MLFF 进一步工程化为 automated reaction modeling / enzyme design platform [17]。

因此未来 fidelity hierarchy 很可能不是：

\[
AI < MD < QM/MM < Experiment
\]

这么简单，而是：

\[
\text{AI surrogate}
<
\text{coarse physics}
<
\text{classical MD}
<
\text{MLFF/ML-MM}
<
\text{free-energy / enhanced sampling}
<
\text{QM/MM}
<
\text{experiment}.
\]

---

# 11. 第五条文献线：Multi-Fidelity Optimization 已经在化学和药物设计中成熟起来

2025 年 *Nature Computational Science* 的 **Best practices for multi-fidelity Bayesian optimization in materials and molecular research** 系统讨论了不同准确度和成本信息源如何共同用于 black-box optimization [18]。

该工作强调，低 fidelity oracle 是否值得使用，取决于至少两个量：

1. 低 fidelity 与 high fidelity 的相关性；
2. 低 fidelity 与 high fidelity 的成本比。

这与 protein design 完全吻合。

例如某一任务：

\[
Corr(R_{\mathrm{AI}},R_{\mathrm{exp}})=0.8
\]

且 AI 便宜 \(10^5\) 倍，那么 AI 非常有价值。

但另一任务：

\[
Corr(R_{\mathrm{shortMD}},R_{\mathrm{exp}})=0.1,
\]

则即使 short MD 比 experiment 便宜，也没有必要使用。

因此不能预设：

> “MD 一定比 AI fidelity 更高。”

**Fidelity 应该是 task- and input-dependent。**

---

# 12. MF-LAL：小分子领域已经出现“便宜 oracle + MD/free-energy oracle”的生成闭环

ICML 2025 的 **Multi-Fidelity Latent Space Active Learning（MF-LAL）** 是一个非常值得蛋白领域借鉴的直接先例 [19]。

它指出：

- molecular docking 很便宜；
- MD-based binding free-energy calculation 更准确；
- 但后者太昂贵，不能对每个 generated molecule 使用。

MF-LAL 因此为不同 fidelity oracle 训练 surrogate，并通过 active learning 指导 molecule generation。

其抽象结构为：

\[
\text{Generator}
\rightarrow
\{\text{cheap oracle},\text{expensive oracle}\}
\rightarrow
\text{surrogates}
\rightarrow
\text{active learning}
\rightarrow
\text{new generation}.
\]

这与我们设想的 protein AI–MD framework 非常接近。

因此如果未来论文仅声称：

> “首次把 multi-fidelity learning 与 molecular simulation 结合”

并不安全。

真正可能的新空间是：

> **首次系统地将 adaptive multi-fidelity oracle allocation 应用于 full protein generative design，并进一步连接 wet-lab feedback、protein process verifier 和 hierarchical physics simulation。**

---

# 13. 第六条文献线：AI 结构预测 + 高精度模拟已经成为药物设计的新模式

2026 年 Boltz-ABFE 将 Boltz-2 predicted complexes 与 absolute binding free-energy calculation 结合 [20]。

其核心意义是：

> AI structure prediction 可以为昂贵 physics 提供高质量初始化；physics 再提供 AI 本身无法直接保证的 thermodynamic quantity。

这是一种非常重要的互补结构：

\[
\text{AI initialization}
\rightarrow
\text{physics refinement/evaluation}.
\]

在蛋白 binder design 中可以类比为：

\[
\text{AI-generated complex}
\rightarrow
\text{MD / FEP / interface thermodynamics}.
\]

但需要强调：FEP/ABFE 对 protein binder 并不像 small-molecule alchemical series 那样天然适用；具体 free-energy protocol 应根据 protein–protein、protein–peptide 或 protein–ligand 体系选择。

---

# 14. 第七条文献线：真实实验反馈正在成为蛋白模型后训练的核心

## 14.1 ProteinDPO

2026 年 *Nature Methods* 的 ProteinDPO 使用实验 stability preferences 对 structure-conditioned protein language model 进行 DPO alignment，并进行了 H5N1 hemagglutinin prospective validation [21]。

它证明：

\[
\text{experimental preference}
\rightarrow
\text{generative model alignment}
\]

是可行的。

---

## 14.2 EVOLVEpro

2025 年 *Science* 的 EVOLVEpro 使用 protein language model embeddings 与 few-shot active learning 结合，以很少实验数据完成多种 protein function optimization，并在多个体系中实现显著 improvement [22]。

这证明：

> 实验不必只作为最后一次验证，而可以是 optimization loop 的数据来源。

---

## 14.3 ALDE

2025 年 *Nature Communications* 的 Active Learning-assisted Directed Evolution 使用 batch Bayesian optimization 和 uncertainty-guided acquisition，在三轮实验中对具有 epistasis 的酶工程问题进行优化 [23]。

---

## 14.4 ORI / RLWF

2026 年 *Nature Communications* 的 ORI 明确提出 reinforcement learning from wet-lab feedback（RLWF），在 sequence generation → experimental measurement → model update 的闭环中优化 enzyme activity、thermostability 和 multifunctionality [24]。

这意味着：

> “AI + 实验闭环”本身已经不新。

新的问题应当是：

> **实验反馈如何同时校准 AI 和 physics，而不是只更新 generator？**

---

# 15. 现有工作仍然缺少什么：从“串联工具”到“自适应多保真决策系统”

把上述文献放在一起，可以看出领域已有大量零件：

| 方向 | 已有代表工作 | 已经解决什么 |
|---|---|---|
| MD → AI ensemble | AlphaFlow、BioEmu | 用 MD 教模型构象分布 |
| trajectory surrogate | MDGen | 生成动态 trajectory |
| physics → alignment | EBA | 物理反馈校准生成分布 |
| AI → MD filter | GRACE 等 | 用 MD 验证 AI design |
| AI → expensive physics | Boltz-ABFE | AI 初始化自由能计算 |
| ML → enhanced MD | committor / ML sampling | 更高效探索 rare events |
| AI → ML force field | MLFF / ML-MM | 降低高精度模拟成本 |
| multi-fidelity optimization | MFBO、MF-LAL | 在不同成本 oracle 间分配预算 |
| experiment → AI | ProteinDPO、EVOLVEpro、ORI | 实验反馈更新模型 |

但仍缺少一个完整的蛋白设计 framework：

\[
\boxed{
\text{AI generator}
\rightarrow
\text{learned fidelity controller}
\rightarrow
\text{adaptive physical simulation}
\rightarrow
\text{wet lab}
\rightarrow
\text{joint calibration}
}
\]

其中最重要的不是组件，而是**decision rule**：

> 对候选 \(x\)，下一美元/下一 GPU-hour 应该花在什么地方？

---

# 16. 提议：Adaptive Multi-Fidelity Protein Design（AMFPD）

建议把这一研究方向正式定义为：

> **Adaptive Multi-Fidelity Protein Design（AMFPD）**

其目标不是让 AI 替代 MD，而是让 AI 成为：

1. proposal generator；
2. surrogate model；
3. uncertainty estimator；
4. oracle competence estimator；
5. compute/simulation allocation controller。

---

# 17. 总体架构

```text
                         Design objective
                               │
                               ▼
                    Generative Protein Prior
                               │
                    10^4–10^6 candidates
                               │
                               ▼
                  Fast AI / Process Verifier
                               │
                   uncertainty + risk map
                               │
                               ▼
                 Multi-Fidelity Controller
        ┌──────────────┬────────┼───────────────┬──────────────┐
        │              │        │               │              │
        ▼              ▼        ▼               ▼              ▼
   No physics     Relaxation  Short MD      Enhanced MD    ML/MM / QM/MM
        │              │        │               │              │
        └──────────────┴────────┴───────┬───────┴──────────────┘
                                        ▼
                              Physics evidence
                                        │
                              update / re-rank
                                        ▼
                                 Wet-lab batch
                                        │
                                        ▼
                              Experimental fitness
                                        │
           ┌────────────────────────────┼────────────────────────┐
           ▼                            ▼                        ▼
     Generator update            Verifier update          Fidelity model
           │                            │                        │
           └──────────────────────┬─────┴────────────────────────┘
                                  ▼
                        Next design iteration
```

---

# 18. 核心数学对象 1：Latent True Fitness

假设真正目标是：

\[
z(x)=R_{\mathrm{exp}}(x).
\]

但我们只能通过不同 fidelity 获得 noisy observation：

\[
y_f(x)
=
z(x)
+
b_f(x)
+
\epsilon_f.
\]

其中：

- \(f\)：oracle type；
- \(b_f(x)\)：input-dependent systematic bias；
- \(\epsilon_f\)：random noise。

例如：

\[
f\in
\{
AI,
Rosetta,
shortMD,
longMD,
FEP,
QM/MM,
experiment
\}.
\]

这一 formulation 的意义是：

> 不假设任何 oracle 永远正确。

系统同时学习：

\[
\hat z(x)
\]

和：

\[
\hat b_f(x).
\]

因此可建立：

\[
P(f\text{ reliable}\mid x,task).
\]

这可以称为：

> **Oracle Competence Model**。

---

# 19. 核心数学对象 2：Value of Simulation（VoS）

对于候选 \(x\)，执行 physics action \(a\) 的价值应定义为：

\[
VoS(x,a)
=
\mathbb{E}
[
U(D\cup y_a(x))-U(D)
]
-
\lambda C(a),
\]

其中：

- \(U\)：decision utility；
- \(C(a)\)：模拟成本；
- \(y_a(x)\)：执行模拟后可能获得的信息。

如果：

\[
VoS(x,a)\le 0,
\]

则不运行该模拟。

如果：

\[
VoS(x,\mathrm{shortMD}) >
VoS(x,\mathrm{longMD}),
\]

就选择 short MD。

这使 MD 从一个固定 workflow step 变成：

> **learned test-time compute。**

---

# 20. Fidelity 不应只由“方法”定义，还要由 simulation configuration 定义

真正的 action 应为：

\[
a
=
(
method,
duration,
replicas,
region,
environment,
CV
).
\]

例如：

- 10 ns × 1 replicate；
- 20 ns × 5 replicas；
- active-site-only enhanced sampling；
- explicit membrane；
- different protonation states；
- umbrella sampling；
- metadynamics；
- ML/MM reactive sampling。

因此 fidelity controller 本质上是在一个**连续/组合 action space**中决策，而不是简单选择：

\[
AI / MD / experiment.
\]

---

# 21. 建议的 Physics Hierarchy

## Level P0：Geometric / Local Physics

成本最低：

- clash checking；
- stereochemistry；
- side-chain repacking；
- constrained minimization；
- local energy relaxation。

回答：

> 是否存在显然不物理的结构？

---

## Level P1：Short Classical MD

例如多 replica 的短 trajectory。

回答：

- 是否立即 collapse？
- interface 是否快速 drift？
- active-site geometry 是否迅速破坏？
- secondary structure 是否不稳定？
- ligand 是否立即 escape？

Short MD 最适合做：

> **failure detector**

而不是证明长期稳定。

---

## Level P2：Long / Replicated MD

回答：

- conformational distribution；
- flexibility；
- metastability；
- interface persistence；
- water network；
- loop dynamics。

重点指标：

- RMSF；
- contact occupancy；
- H-bond occupancy；
- state population；
- pocket volume distribution；
- solvent penetration。

---

## Level P3：Enhanced Sampling

用于：

- rare conformational transitions；
- cryptic pocket；
- loop gating；
- open/closed state；
- ligand binding path；
- conformational switching。

这一级应越来越多结合 learned CV / committor model。

---

## Level P4：Free-Energy Calculation

根据体系可使用：

- umbrella sampling；
- alchemical FEP；
- ABFE；
- PMF；
- metadynamics-derived free-energy profiles。

用于：

> thermodynamic ranking，而不仅仅是结构稳定性。

---

## Level P5：ML/MM 或 QM/MM

特别适合 enzyme。

回答：

- reaction path；
- transition-state stabilization；
- catalytic barrier；
- proton/electron transfer；
- metal coordination；
- reactive chemistry。

---

# 22. 为什么 enzyme 是这个框架最好的应用之一

目前 de novo binder design 已经获得相对较高成功率，而 de novo enzyme design 仍存在更强的 physics bottleneck。2026 年关于 de novo protein design 的 Nature Review 也指出，真正困难的问题正在转向高能垒 catalytic reaction、multistate system、switches 和 nanomachines [25]。

静态结构生成可以保证：

\[
d(\text{catalytic atoms})\approx d^*
\]

但真正催化要求的通常是：

\[
P(\text{catalytically competent state})
\]

以及：

\[
\Delta G^\ddagger.
\]

一个设计可能在生成 snapshot 中 catalytic geometry 完美，但在溶液中：

- loop 打开；
- substrate 旋转；
- catalytic water 消失；
- second-shell residues rearrange；
- metal coordination 改变。

因此 enzyme 应定义 dynamic functional metric。

---

# 23. Near-Attack Conformation（NAC）作为动态 design score

可定义一个 catalytic geometry indicator：

\[
I_{\mathrm{NAC}}(X)
=
\mathbf{1}
[
d_1<d_1^*,
d_2<d_2^*,
\theta>\theta^*
].
\]

则：

\[
P_{\mathrm{NAC}}
=
\mathbb{E}_{X\sim p_{\mathrm{MD}}}
[I_{\mathrm{NAC}}(X)].
\]

相比单一 snapshot RMSD，

\[
P_{\mathrm{NAC}}
\]

更接近：

> active site 有多少时间真正处于具有催化潜力的构象。

未来可以训练：

\[
\hat P_{\mathrm{NAC}}(x)
\]

作为便宜 AI surrogate。

---

# 24. Binder 中 MD 的角色不同

binder design 中 short MD 可以辅助发现：

- side-chain rearrangement；
- interface hydration；
- unstable salt bridge；
- hydrophobic collapse；
- weakly anchored loops。

但需要避免常见误区：

> “100 ns 没散开 = 高 affinity。”

结合自由能是 thermodynamic quantity，短 MD 稳定不等价于：

\[
K_d
\]

或：

\[
\Delta G_{\mathrm{bind}}.
\]

因此 binder fidelity hierarchy 更适合：

\[
AI\ interface\ score
\rightarrow
short\ stability\ MD
\rightarrow
free-energy\ method
\rightarrow
binding\ assay.
\]

---

# 25. Stability Engineering 中 MD 的作用

对于 stability：

- AI / inverse folding model 往往已经相当强；
- MD 对所有 candidate 运行可能成本收益不高。

此时 controller 应学习：

> 哪些候选需要 MD？

例如：

- unusual cavity；
- high strain；
- exposed hydrophobics；
- flexible terminal regions；
- unusual metal / cofactor；
- model disagreement。

因此 stability 是检验 adaptive fidelity allocation 的好 benchmark，因为可能出现：

\[
\text{大部分 candidate 不需要 MD}.
\]

如果系统能自动学到这一点，就比固定 MD funnel 更有价值。

---

# 26. MD Surrogate：不要让每一轮都重复支付同样的 physics cost

最重要的工程设计之一是：

\[
\text{expensive MD}
\rightarrow
\text{cheap surrogate}.
\]

给一部分 candidate 做真实 MD，得到 trajectory features：

\[
D(x)
=
[
RMSF,
contact\ occupancy,
Hbond,
state\ population,
water\ occupancy,
...
].
\]

训练：

\[
\hat D_\phi(x).
\]

之后绝大多数 candidates 先由：

\[
\hat D_\phi
\]

筛选。

只有：

\[
U_\phi(x)
\]

高的 candidate 才进入真实 MD。

这就是：

> **active MD distillation**。

---

# 27. Surrogate 不应该只预测 MD mean，还要预测 uncertainty

如果 surrogate 只输出：

\[
\hat y
\]

而没有：

\[
\sigma(x),
\]

系统无法判断什么时候它自己不可靠。

建议使用：

- deep ensemble；
- evidential model；
- conformal prediction；
- Bayesian last layer；
- disagreement between physics surrogates。

controller 使用：

\[
(\mu_f(x),\sigma_f(x))
\]

而不是一个 deterministic score。

---

# 28. 将 MD Surrogate 与 Process Verifier 结合

前面的 Protein Process Verifier 定义：

\[
V(x_t,t)
=
P(
\text{final success}
\mid
x_t
).
\]

加入 physics 后，可以变为：

\[
V(
x_t,t,
D_{\mathrm{AI}},
D_{\mathrm{MD}}
).
\]

更进一步输出 residue-level risk：

\[
V_{i,t}.
\]

MD 可以提供很自然的局部监督：

- residue RMSF；
- contact instability；
- local hydration；
- side-chain rotamer instability；
- catalytic geometry drift。

因此可以训练：

> 哪些生成中间态最终会在 MD 中失败，以及失败发生在哪个 region。

这使 process verifier 真正获得物理含义。

---

# 29. Adaptive Region Simulation：不必整个蛋白都用最高 fidelity

可以把前面提出的 Foveated Protein Generation 进一步延伸到 physics：

> **Foveated Molecular Simulation**

例如：

- scaffold：coarse / cheap；
- interface：all-atom；
- active site：explicit solvent + high sampling；
- catalytic center：QM/MM。

可以定义每个 region 的 fidelity：

\[
r_i
\in
\{
coarse,
classical,
MLFF,
QM
\}.
\]

由：

\[
r_i
=
C(
U_i,
V_i,
functional\ importance_i,
cost
).
\]

这实际上是一个空间多分辨率优化问题。

---

# 30. 从固定 funnel 到 adaptive DAG

传统设计：

```text
Generate
→ Structure prediction
→ Rosetta
→ MD
→ Experiment
```

所有 candidate 走同一条路。

建议改为 adaptive DAG：

```text
Candidate A:
AI → Experiment

Candidate B:
AI → short MD → Experiment

Candidate C:
AI → short MD → long MD → Experiment

Candidate D:
AI → enhanced sampling → reject

Candidate E:
AI → MD → QM/MM → Experiment
```

系统学习 candidate-specific path。

这才真正利用：

> 多保真度。

---

# 31. 多保真 reward model

可以建立：

\[
R(x)
=
\sum_f w_f(x,q)R_f(x),
\]

其中：

\[
w_f(x,q)
=
P(
f\text{ reliable}
\mid
x,q
).
\]

\(q\) 为任务。

注意：

\[
w_f
\]

不是人工常数。

例如 rigid binder：

\[
w_{\mathrm{AI}}\gg w_{\mathrm{MD}}.
\]

flexible enzyme：

\[
w_{\mathrm{MD}}\uparrow.
\]

reaction barrier：

\[
w_{\mathrm{QM/MM}}\gg w_{\mathrm{classicalMD}}.
\]

---

# 32. 进一步：不要简单融合分数，而要做 robust decision making

多个 oracle 常常 disagree。

例如：

- RF3：很好；
- Rosetta：一般；
- MD：不稳定；
- experiment：很好。

直接平均会掩盖重要信息。

更合理的是显式学习：

\[
P(R_{\mathrm{exp}}\mid
R_{AI},
R_{MD},
R_{QM},
x).
\]

以及：

\[
P(
oracle\ error
\mid x
).
\]

尤其重要的数据是：

> **oracle-disagreement cases**

因为它们告诉模型每一种 proxy 的 failure boundary。

---

# 33. 实验应该反向校准 Physics Oracle

一个常被忽视的问题是：

> MD 也可能错。

实验回来以后应该更新：

\[
P(
R_{\mathrm{exp}}
\mid
R_{\mathrm{MD}}
).
\]

例如系统可能发现：

- 某 force field 对某类 metalloprotein 系统存在系统 bias；
- short MD 对 helix binder 有用，对 flexible peptide 不够；
- 某种 MM/GBSA ranking 在某 target class 中相关性很低。

所以闭环应该是：

\[
Experiment
\rightarrow
\text{AI calibration}
\]

和：

\[
Experiment
\rightarrow
\text{Physics calibration}.
\]

这是与普通 RLWF / ProteinDPO 最大的潜在区别之一。

---

# 34. 推荐训练目标

整体目标可写为：

\[
\mathcal L
=
\mathcal L_{\mathrm{gen}}
+
\lambda_1\mathcal L_{\mathrm{physics-surrogate}}
+
\lambda_2\mathcal L_{\mathrm{oracle-calibration}}
+
\lambda_3\mathcal L_{\mathrm{process}}
+
\lambda_4\mathcal L_{\mathrm{experiment}}
+
\lambda_5\mathcal L_{\mathrm{budget}}.
\]

其中：

### Generator loss

学习基本 sequence/structure distribution。

### Physics surrogate loss

学习模拟 observables。

### Oracle calibration loss

学习不同 fidelity 与真实实验的 relation。

### Process loss

预测中间状态失败概率。

### Experimental alignment loss

利用真实 fitness / preference 更新模型。

### Budget penalty

\[
\mathcal L_{\mathrm{budget}}
=
\mathbb E[C(a)].
\]

最终真正优化：

\[
\boxed{
\text{Experimental Success}
-
\lambda
(
\text{AI Compute}
+
\text{MD Compute}
+
\text{Experiment Cost}
)
}
\]

---

# 35. 不能只评价“结构质量”：应建立 Cost-to-Hit 指标

未来论文最重要的 benchmark 不应该只是：

- pLDDT；
- RMSD；
- Rosetta score。

应该加入：

\[
\text{Cost per experimental hit}
\]

和：

\[
\text{Hits per total compute budget}.
\]

例如：

\[
\mathrm{Efficiency}
=
\frac{
N_{\mathrm{wetlab-hit}}
}{
C_{\mathrm{GPU}}
+
\alpha C_{\mathrm{MD}}
+
\beta C_{\mathrm{QM}}
+
\gamma C_{\mathrm{experiment}}
}.
\]

不同 cost 单位可以转换为：

- wall-clock；
- GPU-hour；
- dollar；
- experimental sample count。

---

# 36. 最关键的 baseline

任何 adaptive multi-fidelity 工作都必须比较：

### Baseline A：AI-only

完全没有 physics。

### Baseline B：Fixed top-k MD

AI 排名前 \(k\) 的 candidates 跑 MD。

### Baseline C：Fixed MD for all finalists

所有 finalist 都使用同样 MD protocol。

### Baseline D：Active learning without physics

只用 experiment update。

### Baseline E：Multi-fidelity model without adaptive allocation

有多个 oracle，但固定比例使用。

### Proposed

candidate-specific adaptive fidelity allocation。

全部匹配：

\[
\text{total budget}.
\]

否则无法证明“adaptive”本身有价值。

---

# 37. 第一阶段不需要真实实验：可以先验证 controller 是否会合理调用 MD

推荐构建 retrospective benchmark：

1. 选取有 experimental fitness 的 protein datasets；
2. 为一定数量 variants 计算或获取 MD observables；
3. 将 experiment 作为 high-fidelity ground truth；
4. AI score 作为 F0；
5. short MD 作为 F1；
6. long/enhanced simulation 作为 F2；
7. 模拟不同 acquisition policy。

测试：

\[
best\ fitness\ vs\ total\ cost.
\]

如果 adaptive policy 连 retrospective benchmark 都不能优于 fixed funnel，则不值得立即做大规模模型。

---

# 38. 推荐 PoC 数据结构

可以先建立一个约 \(10^4\) candidate 的 benchmark：

## 全部 candidates

计算：

- PLM score；
- structure confidence；
- Rosetta / learned energy；
- sequence naturalness；
- uncertainty。

## 约 1,000 candidates

进行：

- minimization；
- short MD；
- multi-replica short MD。

## 约 100–200 candidates

进行：

- longer MD；
- enhanced sampling；
- 更严格 thermodynamic analysis。

## 已有实验标签

尽可能选择：

- stability；
- binding；
- enzyme fitness landscapes。

然后分析：

\[
Corr(F_f,R_{\mathrm{exp}})
\]

是如何依赖：

- protein class；
- design novelty；
- flexibility；
- task；
- sequence distance；
- structural uncertainty。

---

# 39. 一个可能非常有价值的新结论：MD 的价值本身是可预测的

训练一个模型：

\[
M_\psi(x)
=
\mathbb E[
|\hat R_{\mathrm{AI}}-\hat R_{\mathrm{MD}}|
\mid x
].
\]

如果 \(M_\psi(x)\) 很高：

> AI 与 physics 很可能 disagree，因此值得运行 MD。

进一步：

\[
G_\psi(x)
=
\mathbb E[
\text{experimental ranking improvement after MD}
].
\]

这就直接预测：

> **MD 对这个候选有没有价值。**

如果能够证明存在明确的 “simulation-worthy design” phenotype，例如：

- flexible loops；
- unusual packing；
- non-native motifs；
- high conformational entropy；
- solvent-exposed catalytic sites；

这本身就是一个很有价值的科学发现。

---

# 40. Simulation Budget Scaling Law

还可以研究：

\[
Q(B_{\mathrm{MD}})
\]

即随着 MD budget 增加，最终实验质量如何增长。

对不同策略：

\[
Q_{\mathrm{fixed}}(B)
\]

与：

\[
Q_{\mathrm{adaptive}}(B)
\]

比较。

如果 adaptive curve 在大范围预算上占优，能够形成：

> **protein design 的 physics test-time scaling law。**

这与现有 protein test-time scaling literature 形成新的物理维度。

---

# 41. 与前面 Route 03–06 的关系

该框架并不是新的孤立模块，而能把已有路线重新统一。

## Route 03：Heterogeneous Teachers

MD、FEP、QM/MM 都可以成为 heterogeneous scientific teachers。

---

## Route 04：Process Verifier

物理 simulation 提供中间状态 failure label 与 dynamical risk。

---

## Route 05：Adaptive Compute

adaptive computation 从 neural FLOPs 扩展到：

> **adaptive physics compute。**

---

## Route 06：Experimental Feedback

实验不仅更新 generator，还更新：

- physics surrogate；
- oracle competence；
- simulation policy；
- process verifier。

因此新的统一路线是：

\[
\boxed{
\text{AI prior}
\rightarrow
\text{process intelligence}
\rightarrow
\text{adaptive physics}
\rightarrow
\text{experiment}
\rightarrow
\text{joint calibration}
}
\]

---

# 42. Novelty 分析：哪些已经有人做，哪些还值得 claim

| Idea | Prior art 状态 | 创新评价 |
|---|---|---:|
| AI-generated proteins 后跑 MD | 已大量存在 | 低 |
| 用 MD ensembles 训练 generative model | AlphaFlow、BioEmu | 已存在 |
| AI surrogate 替代部分 MD | AlphaFlow/BioEmu/MDGen 等 | 已存在 |
| physical-energy alignment | EBA | 已存在 |
| AI structure → FEP | Boltz-ABFE 等 | 已存在 |
| Multi-fidelity molecular generation | MF-LAL（small molecules） | 已存在邻近工作 |
| Experiment feedback → protein model | ProteinDPO/ORI/EVOLVEpro | 已存在 |
| **Protein-specific adaptive oracle selection** | 尚未见成熟统一框架 | 高 |
| **Candidate-specific Value of Simulation** | 尚未成为 protein design 标准问题 | 高 |
| **Experiment-calibrated MD competence model** | 空间较大 | 很高 |
| **Adaptive physics fidelity + process verifier** | 空间较大 | 很高 |
| **AI–MD–QM/MM–experiment joint self-improving loop** | 尚未见完整通用实现 | 很高 |

正式投稿前仍应对具体 formulation 做专项 prior-art search，不能仅凭综述使用 “first”。

---

# 43. 论文可以怎么拆

## Paper A：Value of Molecular Simulation for Protein Design

核心问题：

> 哪些 AI-generated proteins 值得进行 MD？

方法：

- MD value predictor；
- oracle disagreement；
- cost-aware acquisition。

优点：

- 不需要先建完整新 generator；
- 容易做严格 benchmark。

目标：

ICLR / ICML / NeurIPS / Nature Machine Intelligence。

---

## Paper B：Adaptive Multi-Fidelity Protein Design

核心：

\[
AI
\rightarrow
adaptive\ MD
\rightarrow
high\ fidelity
\rightarrow
experiment.
\]

重点：

- multi-fidelity controller；
- matched-budget comparison；
- task-conditioned fidelity。

目标：

ICML / NeurIPS / Nature Methods / Nature Machine Intelligence。

---

## Paper C：Physics-Calibrated Process Intelligence

核心：

> MD / enhanced sampling 对生成中间态的 failure 进行 supervision。

方法：

- process verifier；
- local dynamical instability prediction；
- adaptive region refinement。

---

## Flagship：Self-Improving AI–Physics–Experiment Protein Design

要求：

- 多 protein tasks；
- repeated prospective wet-lab rounds；
- experiment calibrates AI and physics；
- compute-per-hit 随 round 下降；
- emergent oracle routing。

如果实验结果足够强，才具备 Nature / Science 主刊级故事的可能性。

---

# 44. Nature / Science 级别需要的证据

仅仅证明：

> MD 筛选后 hit rate 从 10% 提升到 15%

一般不够。

更强的故事应至少包含：

1. 多个完全不同 task families；
2. prospective wet-lab；
3. adaptive controller 明显优于 fixed MD funnel；
4. 同样总预算获得显著更多实验 hits；
5. simulation cost 被系统性降低；
6. 对 OOD targets 仍有效；
7. 实验反馈使下一轮 oracle routing 发生可解释变化；
8. 找到 AI proxy 与 MD proxy 都错、但实验成功的候选，并让系统从这些错误中学习。

最终最好证明：

\[
HitRate_{r+1}>HitRate_r
\]

且：

\[
PhysicsCostPerHit_{r+1}
<
PhysicsCostPerHit_r.
\]

也就是系统不仅“更准确”，而且真的：

> **越来越知道什么时候需要物理计算。**

---

# 45. 最推荐的应用优先级

## 第一优先：Enzyme design

理由：

- dynamics 与 catalysis 强相关；
- static proxy 明显不足；
- enhanced sampling / QM/MM 有清晰科学意义；
- AI 与 physics 的互补最明显。

---

## 第二优先：Flexible / allosteric binder

尤其是：

- flexible interface；
- induced fit；
- conformational selection；
- cryptic site。

这些问题能体现 ensemble modeling 的价值。

---

## 第三优先：Stability optimization

优点是 experimental data 多、易验证。

但可能发现：

> MD 并不值得对大多数候选运行。

这反而是 multi-fidelity controller 很好的 proof-of-concept。

---

# 46. 最推荐的第一套实验

如果现在立项，不建议直接开始训练几十亿参数新模型。

### Step 1

选择 2–3 个具有实验 fitness 数据且任务性质不同的 protein systems。

### Step 2

生成/收集约 \(10^4\) variants。

### Step 3

构建三个 fidelity：

\[
F_0=\text{AI}
\]

\[
F_1=\text{short MD}
\]

\[
F_2=\text{long/enhanced MD}
\]

实验为：

\[
F_3.
\]

### Step 4

回答四个问题：

1. 哪个 fidelity 与实验最相关？
2. 相关性是否 input-dependent？
3. 能否提前预测“MD 是否会改变 ranking”？
4. adaptive policy 是否在相同预算下找到更好的 proteins？

如果四个答案都积极，再开发完整 generator/controller。

---

# 47. 未来更大胆的方向：把 MD 从 verifier 变成 generative process 的一部分

最终可以研究：

\[
x_t
\rightarrow
\text{AI denoising}
\rightarrow
\text{physics relaxation}
\rightarrow
x_{t-1}.
\]

但不建议每一步都运行 full MD。

一种更实际的方法是：

\[
\text{learned physics surrogate}
\]

参与大部分 steps，

只有 process verifier 判断：

\[
U(x_t)>\tau
\]

时，真正调用 MD。

这可以形成：

> **event-triggered physical simulation inside generative inference。**

它比简单 post-hoc MD filtering 新颖得多。

---

# 48. 另一个方向：AI 和 MD 共同探索，而不是 AI 先完成、MD 后验证

传统：

\[
AI\rightarrow MD.
\]

更先进：

\[
AI
\leftrightarrow
MD.
\]

例如：

1. AI 给出多个可能 conformational basins；
2. MD 从这些 basins 启动；
3. MD 发现新的 metastable states；
4. AI 根据新 states 产生 sequence/structure repair；
5. 新 design 再进入模拟。

这种结构接近：

> **co-adaptive generative–simulation loop。**

它尤其适合：

- multistate protein；
- switch；
- enzyme conformational cycle；
- allostery。

---

# 49. 与数学优化路线的统一

前面提出蛋白设计是：

> black-box optimization on a learned biological geometry。

现在可以进一步定义：

\[
f_0(x),f_1(x),...,f_K(x)
\]

为不同 fidelity 的 black-box functions。

目标：

\[
\max_x f_K(x),
\]

其中 \(f_K\) 是真实实验。

但每一次 query 的成本：

\[
c_0\ll c_1\ll...\ll c_K.
\]

于是整个问题变成：

\[
\boxed{
\text{Cost-aware Multi-Fidelity Black-Box Optimization
on Protein Design Space}
}
\]

这与：

- manifold optimization；
- zeroth-order optimization；
- Bayesian optimization；
- stochastic control；

可以自然结合。

因此 AI–MD 不是单独的工程模块，而可能成为整个数学 protein optimization framework 的核心。

---

# 50. 总结

过去两年的文献已经清楚表明，AI 与分子动力学的关系正在由“竞争”转向“互补”。

AlphaFlow、MDGen 和 BioEmu 证明 MD trajectory 可以成为训练数据，并被生成模型部分蒸馏；Energy-Based Alignment 证明 physical feedback 可以直接用于 generative alignment；ML force fields、committor learning 和 enhanced sampling 正在降低高精度 dynamical simulation 的成本；Boltz-ABFE 代表 AI-generated structure 与高精度 physics pipeline 的融合；ProteinDPO、EVOLVEpro、ALDE 和 ORI 则证明实验反馈已经可以进入生成模型训练与 optimization loop。

因此，下一步最有价值的问题已经不是：

> **“要不要在 AI 后面加 MD？”**

而是：

> **“什么时候应该调用 MD？应该调用哪一种 MD？应该跑多久？应该模拟整个蛋白还是局部区域？什么时候应该升级到 enhanced sampling、free-energy 或 QM/MM？哪些模拟结果值得蒸馏进 AI？当实验与 MD 冲突时，系统应该如何学习这种冲突？”**

这可以统一为：

\[
\boxed{
\textbf{Adaptive Multi-Fidelity Protein Intelligence}
}
\]

其核心不是用 AI 替代 physics，而是利用 AI 来决定：

\[
\boxed{
\text{where, when and how much physics is worth computing}
}
\]

再由实验最终决定哪些物理 proxy 与数据先验真正有效。

从当前 prior art 看，简单的 AI + MD workflow 已经不是大的创新；但 **candidate-specific adaptive fidelity allocation、Value of Simulation、experiment-calibrated oracle competence、foveated physics simulation 以及 AI–MD–QM/MM–wet-lab 的自我改进闭环**仍然具有明显的方法学空间。

对于下一代蛋白质设计模型，这可能比继续单纯扩大参数量、增加一个 MoE 层或把生成步数进一步压缩更接近真正的科学瓶颈：**模型需要知道自己什么时候不够可靠，并知道应该调用哪一种更昂贵的物理或实验工具来补足自己的认知边界。**

---

# 参考文献

1. Abramson J, Adler J, Dunger J, et al. **Accurate structure prediction of biomolecular interactions with AlphaFold 3.** *Nature*. 2024;630:493–500. https://doi.org/10.1038/s41586-024-07487-w

2. Jing B, Berger B, Jaakkola T. **AlphaFold Meets Flow Matching for Generating Protein Ensembles.** *ICML*. 2024. https://proceedings.mlr.press/v235/jing24a.html

3. Jing B, Stärk H, Jaakkola T, Berger B. **Generative Modeling of Molecular Dynamics Trajectories.** *NeurIPS*. 2024. https://arxiv.org/abs/2409.17808

4. Lewis S, Hempel T, Jiménez-Luna J, et al. **Scalable emulation of protein equilibrium ensembles with generative deep learning.** *Science*. 2025;389:eadv9817. https://doi.org/10.1126/science.adv9817

5. **Assessing the Performance of BioEmu in Understanding Protein Dynamics.** *International Journal of Molecular Sciences*. 2026. https://www.mdpi.com/1422-0067/27/6/2896

6. Janson G, Feig M. **Generation of protein dynamics by machine learning.** *Current Opinion in Structural Biology*. 2025;93:103115. https://doi.org/10.1016/j.sbi.2025.103115

7. **The landscape of machine learning approaches for modeling protein conformational ensembles.** *Current Opinion in Structural Biology*. 2026;98:103253. https://doi.org/10.1016/j.sbi.2026.103253

8. Madani M, Tarakanova A. **Advancements in characterization of protein dynamics with machine learning.** *npj Soft Matter*. 2026;2:16. https://www.nature.com/articles/s44431-026-00025-w

9. Lu J, Chen X, Lu SZ, et al. **Aligning Protein Conformation Ensemble Generation with Physical Feedback.** *ICML*. 2025. https://proceedings.mlr.press/v267/lu25b.html

10. **GRACE: Generative Redesign in Artificial Computational Enzymology.** *ACS Synthetic Biology*. 2025. https://doi.org/10.1021/acssynbio.4c00624

11. **De novo carbon monoxide dehydrogenase and carbonic anhydrase using molecular dynamics and deep generative model.** *Process Biochemistry*. 2025;150:221–228. https://doi.org/10.1016/j.procbio.2025.01.013

12. **Accelerated de novo design of xanthine oxidase-inhibitory peptides via physics-informed computational approaches.** *European Journal of Medicinal Chemistry*. 2026. https://www.sciencedirect.com/science/article/pii/S0223523425011304

13. Trizio E, Kang P, Parrinello M. **Everything everywhere all at once: a probability-based enhanced sampling approach to rare events.** *Nature Computational Science*. 2025;5:582–591. https://doi.org/10.1038/s43588-025-00799-5

14. Contreras Arredondo S, Tang C, Talmazan RA, et al. **Learning the committor without collective variables.** *Nature Computational Science*. 2026;6:350–357. https://doi.org/10.1038/s43588-026-00958-2

15. **Recent advances in artificial intelligence-driven biomolecular dynamics simulations based on machine learning force fields.** *Current Opinion in Structural Biology*. 2025;95:103191. https://pubmed.ncbi.nlm.nih.gov/41273961/

16. **Machine learning/molecular mechanics enzymology for the next generation of computational enzymatic catalysis.** *Chem Catalysis*. 2026;6:101658. https://doi.org/10.1016/j.checat.2026.101658

17. **MAPLE: a machine-learning force-field-native platform for automated reaction modeling and enzyme design.** *Chemical Science*. 2026. https://doi.org/10.1039/D6SC01279E

18. Sabanza-Gil V, Barbano R, Pacheco Gutiérrez D, et al. **Best practices for multi-fidelity Bayesian optimization in materials and molecular research.** *Nature Computational Science*. 2025;5:572–581. https://doi.org/10.1038/s43588-025-00822-9

19. Eckmann P, Wu D, Heinzelmann G, Gilson MK, Yu R. **MF-LAL: Drug Compound Generation Using Multi-Fidelity Latent Space Active Learning.** *ICML*. 2025. https://proceedings.mlr.press/v267/eckmann25a.html

20. **Boltz-ABFE: Free Energy Perturbation without Crystal Structures.** *Journal of Chemical Theory and Computation*. 2026. https://doi.org/10.1021/acs.jctc.5c01451

21. Widatalla T, Borah AA, King SH, et al. **Aligning protein-generative models to experimental fitness with ProteinDPO.** *Nature Methods*. 2026. https://doi.org/10.1038/s41592-026-03137-3

22. Jiang K, et al. **Rapid in silico directed evolution by a protein language model with EVOLVEpro.** *Science*. 2025. https://doi.org/10.1126/science.adr6006

23. **Active learning-assisted directed evolution.** *Nature Communications*. 2025. https://doi.org/10.1038/s41467-025-55987-8

24. He B, Qin C, Zhao Y, et al. **Functional protein design and enhancement with ontology reinforcement iteration.** *Nature Communications*. 2026;17:4158. https://doi.org/10.1038/s41467-026-69855-6

25. **The past, present and future of de novo protein design.** *Nature*. 2026. https://www.nature.com/articles/s41586-026-10328-7

26. Albanese KI, Barbe S, Tagami S, et al. **Computational protein design.** *Nature Reviews Methods Primers*. 2025. https://www.nature.com/articles/s43586-025-00383-1

27. Koh HY, Zheng Y, Yang M, et al. **AI-driven protein design.** *Nature Reviews Bioengineering*. 2025;3:1034–1056. https://doi.org/10.1038/s44222-025-00349-8

28. **Closing the loop: Experimentally validated methods in artificial intelligence–driven protein design.** *Current Opinion in Structural Biology*. 2026;98:103272. https://doi.org/10.1016/j.sbi.2026.103272

29. **Atom-level enzyme active site scaffolding using RFdiffusion2.** *Nature Methods*. 2026;23:96–105. https://www.nature.com/articles/s41592-025-02975-x

30. **Machine learning for enzyme catalytic activity: current progress and future horizons.** *Briefings in Bioinformatics*. 2026;27:bbag002. https://doi.org/10.1093/bib/bbag002

31. **Toward understanding whole enzymatic reaction cycles using multi-scale molecular simulations.** 2025. https://pubmed.ncbi.nlm.nih.gov/40939285/

32. **From machine learning to multimodal models: The AI revolution in enzyme engineering.** *BioDesign Research*. 2026;8:100044. https://doi.org/10.1016/j.bidere.2025.100044

33. **Applications and limitations of AI tools in enzyme design.** *Protein Science*. 2026. https://doi.org/10.1002/pro.70698

34. **The continuous evolution of biomolecular force fields.** *Structure*. 2025;33:1138–1149. https://doi.org/10.1016/j.str.2025.05.013

35. **Enhanced sampling of protein conformational changes via true reaction coordinates from energy relaxation.** *Nature Communications*. 2025;16:786. https://doi.org/10.1038/s41467-025-55983-y

---

## 文献检索范围与 novelty 声明

本文重点检索截至 **2026 年 8 月 30 日** 已发表或公开的代表性文献，覆盖 Nature、Science、Nature Methods、Nature Communications、Nature Computational Science、ICML、NeurIPS、Current Opinion in Structural Biology、JCTC、Chemical Science 等来源，关键词主要包括：

- protein design molecular dynamics；
- protein conformational ensemble generative model；
- molecular dynamics surrogate；
- physical feedback generative alignment；
- multi-fidelity Bayesian optimization；
- active learning molecular simulation；
- enhanced sampling / committor；
- machine learning force field；
- QM/MM / ML-MM enzyme catalysis；
- experimental feedback protein design。

本文所称“尚未见成熟统一框架”是基于本次可检索公开文献的研究判断，并非专利或法律意义的全球 novelty 结论。任何正式论文中使用 “first” 或 “novel” 前，仍应围绕最终算法 formulation、training protocol 和 application domain 做专项 prior-art search。
