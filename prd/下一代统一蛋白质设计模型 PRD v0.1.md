# 下一代统一蛋白质设计模型 PRD v0.1

## 1. 项目定义

### 1.1 我们到底想做什么

我们希望建立一个新的、明显更强的蛋白质基础模型。这个模型不是简单复现某一个现有模型，也不是单纯做 RFdiffusion、ProteinMPNN 或 ESM 的替代品，而是尽可能吸收目前不同蛋白模型已经学会的能力，并在统一模型中形成更强的泛化、设计和推理能力。

当前蛋白质 AI 已经出现了大量性能很强、而且部分开放权重甚至开放训练代码的模型。例如：

- RFdiffusion3：all-atom 条件结构生成、binder、enzyme、small-molecule / nucleic-acid interaction design；
- ProteinMPNN / LigandMPNN：structure-conditioned sequence design；
- RF3、Boltz、Chai：protein / complex / ligand 等结构预测与相互作用建模；
- ESM3：sequence、structure、function 三种模态统一建模；
- Chroma、MultiFlow、ProteinGenerator：sequence–structure joint generation / co-design；
- 大量 protein language models：蛋白序列分布、突变容忍度、进化规律和功能信息。

RosettaCommons 最新的 Foundry 已经把 RFD3、RF3、ProteinMPNN/LigandMPNN 放进统一的数据和训练基础设施 AtomWorks 中，并开放了包括 RFD3 在内的训练与 fine-tuning 代码。这意味着整个领域本身也正在从“单任务模型”向“统一基础设施 + 多种能力”迁移。

因此我们的核心问题不是：

> “怎么自己重新训练一个比 RFdiffusion3 更大的模型？”

而是：

> **如何以远低于从零训练十几个 foundation model 的成本，把现有最强模型已经获得的知识和能力重新组织、迁移和学习到一个新的统一蛋白模型中，并通过新的训练目标、数据和实验反馈使其最终超过单一教师模型。**

---

# 2. 核心产品目标

项目暂称：

**Unified Protein Design Foundation Model，UPDFM**

或者更准确地说：

**Protein Design World Model / Protein Design Generalist**

目标不是某一个 task SOTA，而是建立一个真正具有 generalist capability 的蛋白质模型。

理想状态下，模型接受：

```text
蛋白序列
+
蛋白/复合物结构
+
small molecule / DNA / RNA / metal / cofactor
+
motif / active site / hotspot / fixed atom
+
自然语言功能描述
+
目标理化性质
+
实验数据
+
任务指令
```

模型能够完成：

```text
structure → sequence
sequence → structure
condition → structure
condition → sequence
sequence + structure → property
target → binder
substrate / TS → enzyme
protein + ligand → complex
natural language → protein
protein → function
mutation → fitness
partial protein → completion
sequence ↔ structure joint generation
```

最终不是“十几个模型串起来”，而是：

> **一个共享的 protein representation / world representation，在不同任务条件下完成 generation、prediction、optimization 和 reasoning。**

---

# 3. 一个非常重要的产品原则

## “一个模型”不等于“所有东西必须使用完全相同的一套参数”

这是整个项目设计中最重要的一点。

结构预测、backbone diffusion、inverse folding 和 protein language modeling 本质上具有不同的 inductive bias：

- sequence model 主要处理离散 token；
- backbone generation 需要 SE(3) equivariance / geometry；
- all-atom interaction 需要原子级表示；
- structure prediction 更接近 conditional inference；
- design 则是 inverse problem；
- function prediction 又涉及 evolutionary / annotation information。

强行让一个 homogeneous Transformer 同时承担所有工作，很可能出现严重的 negative transfer。

因此我们的目标应该是：

```text
                 Shared Protein Representation
                           │
             ┌─────────────┼─────────────┐
             ↓             ↓             ↓
       sequence expert  geometry expert  interaction expert
             │             │             │
             └─────────────┼─────────────┘
                           ↓
                    shared latent space
                           ↓
        generation / folding / scoring / optimization
```

也就是说：

> **统一的是知识空间和核心 representation，而不是要求所有任务只有一个 decoder。**

这与现代 Mixture-of-Experts、multimodal foundation model 和 modular foundation model 的思想更加接近。

---

# 4. 为什么现在值得做

过去从零训练 foundation model 是最自然的路线，因为缺少成熟教师模型。

现在情况已经改变。

ESM3 最大版本训练使用约 2.78 billion proteins 和 771 billion tokens；这类基础预训练的成本非常高。与此同时，2025 年的综述也开始指出，protein foundation model 单纯继续 scaling 已经出现 diminishing returns，研究重点正在逐渐转向 multimodal、fine-tuning 和更有效的任务适配。

另一方面，我们已经拥有大量可以直接作为 teacher 的高质量模型。

例如 ESM3 已经展示 sequence / structure / function 的统一表示；Chroma 和 MultiFlow 已经展示 sequence–structure co-design；RFD3 则进一步把生成推进到 all-atom biomolecular interactions。

所以现在可能出现一种比“重新预训练一个 foundation model”更加经济的路线：

> **Foundation model recycling。**

也就是利用人类已经花费巨大 GPU 成本训练出来的模型，构建第二代模型。

---

# 5. 技术路线不能只有“知识蒸馏”

我们应该把可行技术路线分成九类。

## Route A：Multi-teacher Knowledge Distillation

这是最直接的路线。

例如：

```text
RFD3
ProteinMPNN
LigandMPNN
RF3
Boltz
Chai
ESM3
Chroma
MultiFlow
...
      ↓
Teacher Committee
      ↓
Unified Student
```

蛋白领域已经存在 multi-teacher distillation 的实际案例。MTDP 使用多个 pretrained protein language models 作为教师，并根据样本选择更加合适的教师，说明 protein model 多教师知识聚合在技术上是可行的。

但是这里不能简单做：

```text
KL(student_logits, teacher_logits)
```

因为这些模型根本没有统一的 logits。

真正需要蒸馏的是不同层次的知识：

**Output distillation**

sequence probability、coordinates、distance、confidence、fitness、binding affinity 等。

**Representation distillation**

protein embedding、residue embedding、pair representation、atom representation。

**Geometry distillation**

pair distance、orientation、local frame、contact、interface geometry。

**Trajectory distillation**

diffusion / flow sampling 中间过程。

**Preference distillation**

让 student 学会“teacher 认为哪个 design 更好”。

**Capability distillation**

通过大量 synthetic task，让 student 学会整个输入→输出行为。

最后一种实际上可能是最重要的。

---

# 6. Route B：Synthetic Data Distillation

与其直接蒸模型参数，更现实的方法可能是：

> **让教师模型制造一个巨大的、高质量的 protein instruction dataset。**

例如构造几亿个任务：

```text
给定 motif → RFD3 backbone
backbone → ProteinMPNN sequence
sequence → RF3/Boltz structure
complex → affinity
structure → ESM embedding
sequence → mutation landscape
...
```

然后形成：

```text
INPUT
CONDITION
OUTPUT
SCORE
TEACHER
CONFIDENCE
```

这样的统一数据格式。

再训练 student。

这个方法有一个非常大的优势：

不同架构完全没有关系。

Teacher 可以是：

```text
Transformer
Diffusion
Flow matching
GNN
SE(3) Transformer
Physics model
Rosetta
FEP
```

Student 不需要知道教师内部怎么工作。

它只需要学习：

> 在什么输入条件下，什么输出是好的。

因此我认为：

**Synthetic capability distillation 应该成为整个项目最核心的数据路线之一。**

---

# 7. Route C：Teacher Ensemble / Expert Router

在真正训练统一模型之前，应该先建立一个“超级教师”。

例如：

```text
                 Task
                  ↓
               Router
      ┌───────────┼────────────┐
      ↓           ↓            ↓
     RFD3        ESM3      ProteinMPNN
      ↓           ↓            ↓
            Candidate Pool
                  ↓
       RF3 / Boltz / Chai
                  ↓
          Consensus Scoring
                  ↓
              Best Answer
```

这个系统本身甚至可能已经比任何一个单模型强。

它具有两个用途。

第一，它是未来统一模型必须达到的 **upper bound**。

第二，它是极其重要的 **teacher data factory**。

Mixture-of-Experts 和 frozen-expert routing 在其他 foundation-model 领域已经被证明能够在保留不同专家能力的同时建立统一系统。

因此项目第一阶段甚至不必急着训练最终模型。

应该先建立：

> **Protein Teacher Committee。**

---

# 8. Route D：Continual Pretraining，而不是 From-scratch Pretraining

另一个非常现实的方向是：

不从随机参数开始。

选择一个已经具备优秀 representation 的 foundation model 作为初始化，例如：

```text
ESM3-like multimodal backbone
```

或者：

```text
RFD3 / RF3 geometry backbone
```

然后进行：

```text
continued pretraining
→ multimodal training
→ multitask training
→ distillation
→ preference optimization
```

这会比完全从零训练节省巨大成本。

因此我们的原则应该是：

> **除非后续实验明确证明现有架构形成性能瓶颈，否则第一代模型不从 random initialization 开始。**

---

# 9. Route E：Multimodal Latent Alignment

这是我认为最值得做成真正论文创新点的方向之一。

不同 teacher 的 hidden representation 完全不同。

可以建立一个统一：

```text
Protein Latent Space
```

例如：

```text
sequence encoder ───────┐
                        │
structure encoder ──────┤
                        ↓
atom encoder ────── Unified Protein Latent
                        ↑
function encoder ───────┤
                        │
text encoder ───────────┘
```

通过：

- contrastive learning；
- cross reconstruction；
- masked multimodal modeling；
- teacher representation alignment；
- cycle consistency；

把不同知识映射进共同空间。

然后从这个 latent space 分别生成 sequence、structure 和 property。

这比简单知识蒸馏更可能形成一个真正新的 foundation model。

---

# 10. Route F：Model Merging

Model merging 可以研究，但不应该作为主要路线。

原因很简单：

```text
ESM3 ≠ RFD3 ≠ ProteinMPNN ≠ Boltz
```

它们架构、参数维度、token、训练目标完全不同。

传统：

- model soup；
- task arithmetic；
- TIES；
- DARE；

主要适合同一个 base model fine-tune 出来的不同 checkpoint。

跨架构直接 merge 权重基本不现实。

更近期的研究也说明，model merging 在缺少 domain data 时容易产生严重性能下降，而 progressive distillation 等方法实际上又重新引入了数据和 teacher–student learning。

所以：

**Model merging 可以用于同源模型内部整合，但不应该承担“十几个蛋白模型统一”的任务。**

---

# 11. Route G：Mixture-of-Experts / Modular Architecture

如果模型大小并不是一级约束，那么这可能是一个非常有吸引力的最终架构。

例如：

```text
                 Shared trunk
                      │
          ┌───────────┼───────────┐
          ↓           ↓           ↓
       Sequence    Geometry   Interaction
        Expert      Expert       Expert
          │           │           │
          └───────────┼───────────┘
                      ↓
                   Router
```

甚至可以进一步增加：

```text
enzyme expert
binder expert
antibody expert
membrane protein expert
nucleic-acid expert
small-molecule expert
```

这样可以显著减少 catastrophic forgetting 和不同任务之间的梯度冲突。

尤其对蛋白领域来说，这种结构可能比“一个 dense model 什么都做”更加合理。

---

# 12. Route H：Preference Optimization / Reinforcement Learning

这部分很可能决定模型最终能不能真正超过教师。

因为 pretraining 学习的是：

> “什么像天然蛋白？”

但我们真正需要学习的是：

> “什么是好的设计？”

这两者不是同一个问题。

ProteinDPO 已经展示可以使用实验 fitness preference 对 structure-conditioned protein language model 做 DPO；CtrlProt 展示了 preference optimization 可以提升多属性可控蛋白生成。

更加重要的是 RLXF：

**Reinforcement Learning from eXperimental Feedback**

已经开始直接使用实验测量结果优化 protein language model，并报告在多个蛋白家族中提高高功能序列产生概率。

因此模型训练逻辑应该类似：

```text
Foundation knowledge
        ↓
Teacher distillation
        ↓
Multitask SFT
        ↓
Computational Preference Optimization
        ↓
Experimental Preference Optimization
```

这非常类似现代 LLM：

```text
pretraining
→ SFT
→ preference learning
→ RL
```

只是这里 reward 不来自人类语言偏好，而来自：

```text
foldability
binding
activity
stability
expression
specificity
experimental fitness
```

---

# 13. Route I：Active Learning + Wet-lab Continual Learning

最终真正形成壁垒的可能不是 architecture。

而是：

> **模型—实验闭环。**

每一次 BIGO 自己设计的 protein 都产生：

```text
sequence
structure prediction
model score
experimental expression
binding
activity
stability
failure / success
```

这实际上是极高价值的数据。

模型不断执行：

```text
generate
↓
select
↓
synthesize
↓
experiment
↓
learn
↓
generate
```

EVOLVEpro 等工作已经展示 PLM + active learning 可以使用很少的实验数据逐轮进行蛋白优化。

长期来看：

**公开模型提供初始 intelligence；自己的实验数据形成 proprietary intelligence。**

这才可能是公司的真正技术 moat。

---

# 14. 推荐的总体方案

综合以上，我不建议选择单一路线。

建议采用：

# Teacher Committee → Unified Student → Post-training

整体结构：

```text
             Open Protein Models
                    │
      ┌─────────────┼───────────────┐
      │             │               │
   Backbone      Sequence        Folding
   RFD3          MPNN           RF3/Boltz
      │             │               │
      └─────────────┼───────────────┘
                    ↓
              Teacher Committee
                    ↓
       Synthetic Capability Dataset
                    ↓
       Multimodal Representation Alignment
                    ↓
          Unified Student Model
                    ↓
            Multitask Training
                    ↓
        Computational Preference
                    ↓
         Experimental Feedback
                    ↓
          Next-generation Model
```

也就是说：

**蒸馏是中间一层，而不是整个项目。**

---

# 15. 第一代模型应该具备哪些核心能力

P0 必须具备：

1. sequence generation；
2. inverse folding；
3. unconditional backbone generation；
4. motif scaffolding；
5. protein binder design；
6. protein structure prediction；
7. sequence–structure co-design；
8. fixed-residue / fixed-atom conditioning；
9. sequence/structure scoring；
10. confidence / uncertainty estimation。

P1：

11. small-molecule binder；
12. enzyme active-site scaffolding；
13. DNA/RNA binding；
14. metal / cofactor conditioning；
15. binding-affinity estimation；
16. property-conditioned sequence generation；
17. mutation optimization。

P2：

18. natural-language-conditioned protein generation；
19. function-conditioned generation；
20. antibody design；
21. membrane protein design；
22. multi-objective optimization；
23. experimental-feedback reasoning。

---

# 16. 模型输入协议

非常建议项目一开始就定义统一数据对象，而不是围绕某个模型的数据格式开发。

例如：

```text
ProteinTask

task_type

entities:
    protein
    ligand
    DNA
    RNA
    metal

known_sequence

known_structure

fixed_atoms

fixed_residues

motifs

target_interface

functional_annotation

text_instruction

property_constraints

generation_constraints
```

Teacher 和 Student 都围绕这个协议工作。

这一层甚至可能比模型架构更重要，因为它决定以后是否能持续加入新的 teacher。

---

# 17. Teacher Pool 初步组成

第一批最值得接入的模型：

| 能力 | Teacher |
|---|---|
| All-atom generation | RFdiffusion3 |
| Backbone generation | RFdiffusion / RFD3 |
| Sequence design | ProteinMPNN |
| Ligand-context sequence design | LigandMPNN |
| Structure prediction | RF3 |
| Structure + affinity | Boltz-2 |
| Multimodal folding | Chai-1 |
| Sequence/structure/function representation | ESM3 |
| Joint sequence–structure | Chroma |
| Joint sequence–structure flow | MultiFlow |
| Sequence generative prior | ESM / ProGen-family PLM |

RFD3 尤其值得优先研究，因为官方不仅提供 inference weights，也提供完整训练代码和自定义 dataset / fine-tuning 支持；训练本身已经通过随机构造不同 conditioning problem，使同一模型学习多种 design task，这与我们想建立 generalist protein model 的方向非常接近。

Boltz-2 则已经把 complex structure 与 binding affinity 放进同一个 biomolecular model；Chai-1 可以统一处理 protein、ligand、DNA、RNA、glycosylation 等对象。

这些都是非常好的 teacher。

---

# 18. Evaluation 必须先于训练

这个项目非常容易犯的错误是：

先训练一个巨大模型，再想怎么证明它好。

正确顺序应该反过来。

首先建立：

# Protein Generalist Benchmark

至少包含：

```text
backbone generation
inverse folding
motif scaffolding
binder design
enzyme design
small molecule interaction
structure prediction
complex prediction
mutation fitness
function conditioning
sequence diversity
novelty
condition following
```

然后建立三套测试。

### ID benchmark

与训练分布接近。

### OOD benchmark

新 fold、新 family、新 ligand、新 target。

### Extreme OOD benchmark

教师本身也表现一般的问题。

真正重要的不是：

> Student 是否平均模仿 Teacher。

而是：

> Student 是否形成新的 generalization capability。

---

# 19. 防止“蒸馏导致泛化能力下降”

这是项目核心风险之一。

必须主动设计：

### Teacher diversity

不能只学一个 teacher。

### Ground-truth replay

始终混合真实 PDB / sequence / experimental data。

### Self-supervised objective

保留 MLM / denoising / geometry reconstruction 等 foundation objective。

### Teacher disagreement training

专门把多个 teacher 意见不一致的样本保留下来。

不要只留下 consensus。

因为 disagreement region 很可能正是最有价值的知识区域。

### OOD curriculum

按照：

```text
easy
→ teacher-known
→ teacher-disagreement
→ OOD
→ experimental
```

训练。

### Continual benchmark

任何一个新能力加入后，都重新测试旧能力，监控 catastrophic forgetting。

---

# 20. 最值得追求的创新点

这个项目真正有论文价值的地方，我认为不是：

> “我们蒸馏了 RFdiffusion3。”

而是下面这些问题。

### Innovation 1

**Heterogeneous multi-teacher protein foundation model distillation**

把完全不同架构的 protein models 融合进统一 student。

### Innovation 2

**Unified sequence–structure–interaction latent space**

把 sequence、residue、atom、structure、function 统一进一个 representation。

### Innovation 3

**Capability distillation instead of model distillation**

不是复制某个模型，而是复制一个模型生态系统的能力。

### Innovation 4

**Teacher disagreement learning**

利用模型之间的不一致而不是简单平均。

### Innovation 5

**Generalist protein post-training**

第一次系统把：

```text
SFT
preference optimization
RL
experimental feedback
```

形成完整 protein foundation model post-training pipeline。

### Innovation 6

**Self-improving protein design model**

模型：

```text
design
→ predict
→ evaluate
→ redesign
```

形成 cycle consistency / self-improvement。

---

# 21. 项目不应该做什么

第一，不应该一开始从零训练一个几十 B 参数的模型。

第二，不应该简单把十几个 teacher 的输出平均。

第三，不应该把“模型大小更大”当成核心创新。

第四，不应该强行要求所有任务共用同一个 decoder。

第五，不应该只在 PDB reconstruction 或 sequence recovery 上证明模型更好。

第六，不应该只用 computational metrics。

最终必须进入真实 protein design success rate。

---

# 22. 推荐开发顺序

### Phase 0 — Benchmark

把主要开源模型全部部署并完成横评。

### Phase 1 — Protein Teacher Committee

建立 router + teacher ensemble。

目标：

**先制造一个“虚拟超级模型”。**

### Phase 2 — Unified Protein Dataset

把所有 teacher interaction 转换成统一：

```text
condition → answer → score
```

数据。

### Phase 3 — Student v0

选择已有 foundation backbone 初始化。

进行：

```text
multitask SFT
+
multi-teacher distillation
```

### Phase 4 — Student v1

加入：

```text
sequence
structure
atom
function
```

shared representation。

### Phase 5 — Protein Preference Training

利用：

```text
teacher ranking
physics score
foldability
affinity
stability
```

构建 preference dataset。

### Phase 6 — Experimental Alignment

加入真实 wet-lab results。

### Phase 7 — Self-improvement

新模型重新生成 teacher data，再训练下一代模型：

```text
Model N
↓
Generate
↓
Evaluate
↓
Experimental feedback
↓
Model N+1
```

---

# 23. 项目的最终定义

所以，如果要用一句话描述这个项目，我会写成：

> **开发一个面向通用蛋白设计的多模态基础模型，通过异构多教师知识迁移、合成能力蒸馏、sequence–structure–interaction 表征统一以及计算与实验反馈后训练，系统吸收现有蛋白质生成、序列设计、结构预测和功能模型的能力，并进一步形成超过单一教师模型的泛化设计能力。**

更短一点：

> **不是重新训练一个 protein model，而是训练一个能够学习整个 protein AI ecosystem 的 model。**

这应该成为整个项目的核心定位。

---

# 24. 当前 PRD 中最重要的技术假设

**Hypothesis 1**

现有 protein models 包含大量互补知识。

**Hypothesis 2**

这些知识可以通过 output、representation、trajectory 和 preference 等形式跨架构迁移。

**Hypothesis 3**

统一模型不需要精确复现所有 teacher architecture，也能学习 teacher capability。

**Hypothesis 4**

共享 multimodal representation 可以产生 teacher 单独不存在的新泛化能力。

**Hypothesis 5**

实验反馈后训练能够进一步突破 teacher ceiling。

如果最终 Hypothesis 4 和 Hypothesis 5 成立：

这个项目就不再是一个 compression / distillation project。

而会真正成为：

# Next-generation Protein Foundation Model

这也是我认为最值得追求的目标。