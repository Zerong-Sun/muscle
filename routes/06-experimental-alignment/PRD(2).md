# Route 06 PRD v2 — Experimental Alignment, Verifier-Guided Search & Active Learning

> **历史长版研究稿：不是当前执行 PRD。请以同目录 [PRD.md](PRD.md) 和项目 [Route 03–10 路线图](../../prd/09-Route03至10创新项目路线图.md) 为准；其中 Route 00–02 依赖已取消。**

> 定位：把计算 teacher、物理 proxy 与真实湿实验统一成一个可持续学习的后训练闭环，使蛋白质设计模型从“静态一次性生成器”升级为“可验证、可搜索、可在 test time 扩展计算、并能被实验持续改写的设计系统”。

---

## 0. 一句话结论

Route 06 不应只做普通 Protein DPO，也不应只把实验结果作为一个额外 reward。更有价值的技术路线是：

**实验归一化 Group Preference Optimization + Process Verifier + Verifier-Guided Test-Time Search + Bayesian Active Learning + Target-Specific Temporary Adaptation。**

其核心目标不是让模型更接近任一计算 teacher，而是让计算 teacher 负责冷启动、verifier 负责搜索与信用分配、实验负责最终校准，并通过主动学习把有限湿实验预算集中到最有产品价值或最大信息增益的样本上。

如果该闭环能连续 2–3 轮在盲法实验中稳定提高真实 endpoint，同时保持 OOD、diversity 与通用能力，则 Route 06 将从“后训练模块”变成整个模型最难复制的数据与算法壁垒。

---

## 1. 背景与问题定义

现有蛋白质设计 pipeline 通常可以概括为：

```text
condition/target
    ↓
generator
    ↓
N 个候选
    ↓
AF / docking / Rosetta / sequence model / rule-based proxy
    ↓
Top-K
    ↓
wet lab
```

这个范式有四个根本问题：

1. **计算 teacher 有系统偏差。** 高 pLDDT、低 predicted energy、较高 interface confidence 并不等价于真实 binding、activity、expression、stability 或 manufacturability。
2. **最终结果监督的 credit assignment 太差。** 一个设计失败时，很难知道错误是早期 topology、局部 motif、interface packing、sequence realization，还是实验噪声造成。
3. **推理预算固定。** 简单 target 和极难 target 通常执行几乎相同的生成流程，不能像现代 reasoning system 一样对难题增加 test-time compute。
4. **实验数据昂贵但没有被最优利用。** 仅实验当前预测最高的候选，会造成 selection bias，并错过对模型认知最有价值的样本。

Route 06 的任务是解决上述四点。

---

## 2. 核心假设

### 2.1 实验偏好比实验绝对值更容易学习

不同实验、target、batch、plate、protocol 的量纲和噪声结构差异很大，因此直接拟合全局绝对值通常不稳定。

更稳健的训练单位是同一 condition 内的相对信息：

- pairwise preference；
- listwise ranking；
- Pareto dominance；
- 相对 baseline 的 improvement；
- group-normalized advantage。

因此优先学习：

\[
P(x_i \succ x_j\mid C)
\]

而不是强制统一学习：

\[
y=f(x,C)
\]

其中 \(C\) 表示 target、assay、protocol、batch 等条件。

### 2.2 计算 teacher 应用于 cold start，而不是定义最终上限

整体监督优先级定义为：

```text
真实实验 > 正交实验/重复实验 > 可信物理约束 > 多 oracle consensus > 单 teacher
```

计算 teacher 的作用包括：

- 大规模预训练 preference；
- 提供 trajectory/process supervision；
- 发现明显失败样本；
- 在湿实验数据不足时提供低成本 curriculum。

但最终 policy 必须允许偏离 teacher。

### 2.3 复杂设计任务需要 test-time scaling

对于 hard target，与其只扩大参数量，不如允许：

- 更多 rollout；
- 更多候选分支；
- 更深 latent refinement；
- target-specific adapter；
- verifier-guided search。

目标是建立蛋白质设计自己的：

\[
\text{Success Rate}=f(\text{Test-Time FLOPs})
\]

并验证该函数在一定预算范围内是否单调上升。

### 2.4 湿实验选择应优化“产品价值 + 信息价值”，而不仅是 predicted score

理想 acquisition objective 为：

\[
a(x)=
\alpha \cdot \mathbb E[\Delta HV(x)]
+\beta \cdot I(y;\theta\mid x)
+\gamma \cdot U_{teacher}(x)
+\eta \cdot Novelty(x)
-\lambda \cdot Cost(x)
\]

其中：

- \(\Delta HV\)：Pareto hypervolume improvement；
- \(I(y;\theta\mid x)\)：expected information gain；
- \(U_{teacher}\)：不同 teacher / verifier disagreement；
- \(Novelty\)：结构或序列新颖性；
- \(Cost\)：合成、表达、纯化和 assay 成本。

---

## 3. 首轮产品范围

首轮不追求完成全部系统，而是证明：

> “实验 preference → 模型更新 → 下一轮盲测真实提高”这一闭环成立。

### 3.1 首轮限定

- 单一任务族，例如 binder、enzyme activity 或 stability optimization；
- 一个 primary endpoint；
- 1–2 个 guardrail endpoints；
- 使用已有强生成 checkpoint；
- 优先训练 adapter、router、reward head、verifier，不直接大幅修改全模型；
- 不在第一轮做无约束、高方差全参数 RL；
- 每轮 96–1,000 constructs，根据实验平台吞吐调整。

### 3.2 推荐 MVP

如果首轮选择 binder：

**Primary endpoint**

- binding / affinity / enrichment 中选一个最稳定、吞吐最高的指标。

**Guardrails**

- expression；
- monomericity / aggregation 或 thermal stability。

**计算 proxy**

- structure confidence；
- interface geometry；
- sequence–structure consistency；
- clash / physical plausibility；
- 多模型 consensus。

---

## 4. 总体系统架构

```text
                   ┌───────────────────────────┐
                   │  Multi-Teacher / Physics  │
                   │ AF / Boltz / MPNN / etc.  │
                   └─────────────┬─────────────┘
                                 │
                                 ▼
┌──────────┐      ┌──────────────────────────────┐
│ Condition│ ───► │      Base Generator         │
│ / Target │      │ seq / structure / joint flow│
└──────────┘      └──────────────┬───────────────┘
                                 │ trajectory / candidates
                                 ▼
                   ┌───────────────────────────┐
                   │   Process / Final Verifier│
                   │ value + uncertainty       │
                   └─────────────┬─────────────┘
                                 │
                       branch / prune / repair
                                 │
                                 ▼
                   ┌───────────────────────────┐
                   │   Test-Time Search        │
                   │ beam / best-of-N / MCTS   │
                   └─────────────┬─────────────┘
                                 │
                                 ▼
                   ┌───────────────────────────┐
                   │ Acquisition Engine        │
                   │ exploit/diverse/info gain │
                   └─────────────┬─────────────┘
                                 │
                                 ▼
                   ┌───────────────────────────┐
                   │        Wet Lab            │
                   │ primary + guardrails      │
                   └─────────────┬─────────────┘
                                 │
                                 ▼
                   ┌───────────────────────────┐
                   │ Reward / Ranker / EN-GRPO │
                   │ + replay + KL + OOD gate  │
                   └─────────────┬─────────────┘
                                 │
                                 └──────► model update
```

其中最重要的新增模块是：

1. **Process Verifier**：在生成中间状态就预测最终成功概率与风险；
2. **Test-Time Search**：把额外算力集中到困难 target 和高潜力 trajectory；
3. **Experimental-Normalized Group RL**：避免把不同 assay 的绝对值直接混合；
4. **Bayesian Acquisition Engine**：决定下一轮最值得做实验的构建体；
5. **Target-Specific Adapter**：只在 hard target 上临时学习，不破坏全局模型。

---

## 5. 数据设计

### 5.1 Condition-level schema

每个 condition 必须保存：

```yaml
condition_id:
task_family:
target_family:
target_version:
assay_primary:
guardrail_assays:
protocol_version:
batch_id:
plate_id:
operator_or_automation_version:
```

### 5.2 Candidate-level schema

```yaml
candidate_id:
parent_model:
checkpoint:
generation_seed:
sampling_temperature:
flow_steps:
test_time_budget:
selection_bucket:
  - exploitation
  - diversity
  - disagreement
  - random_control
  - verifier_search
sequence:
structure:
novelty_metrics:
teacher_scores:
teacher_disagreement:
verifier_scores:
verifier_uncertainty:
process_trajectory_ref:
```

### 5.3 Experiment-level schema

```yaml
synthesis_success:
expression_success:
purification_success:
primary_value:
primary_unit:
primary_detection_limit:
primary_censored:
guardrail_values:
replicates:
measurement_uncertainty:
absolute_result:
pairwise_preferences:
listwise_rank:
pareto_rank:
```

### 5.4 强制保留失败数据

以下样本全部保留：

- synthesis failure；
- no expression；
- insoluble；
- aggregation；
- assay below detection；
- high computational score but experimental failure；
- low computational score but experimental success。

原因是这些样本定义了真实的可行域边界，也是检测 reward hacking 和 teacher bias 的核心数据。

---

## 6. 训练阶段设计

## 6.1 Stage 0 — Computational Preference Bootstrapping

在实验数据不足时，先建立大规模计算 preference 数据。

每个 condition 生成 \(N\) 个候选，并收集多个 oracle：

\[
s_k(x,C),\quad k=1,\ldots,K
\]

构造：

- high-confidence consensus positive；
- obvious structural negative；
- teacher disagreement sample；
- near-tie sample；
- counterexample sample。

不建议直接把多个 teacher 的 score 平均，而应保留完整 score vector：

\[
\mathbf s(x)=
[s_1(x),s_2(x),...,s_K(x)]
\]

以及 disagreement：

\[
U_{teacher}(x)=Var_k[s_k(x)]
\]

此阶段主要训练 reward/ranker、process verifier 和 uncertainty head，不让单 teacher 直接定义最终 policy。

---

## 6.2 Stage A — Experimental Reward / Ranker

Reward model 不输出单一 scalar，优先输出多目标 score vector：

\[
R_\phi(x,C)=
[
\hat y_{primary},
\hat y_{expr},
\hat y_{stab},
\hat y_{agg},
\hat y_{risk}
]
\]

同时输出 aleatoric / epistemic uncertainty：

\[
\sigma^2(x,C)
\]

### 建议模型结构

```text
protein encoder / structure encoder
        ↓
condition embedding
        ↓
shared representation
        ↓
┌────────────┬────────────┬────────────┐
│ score heads│ uncertainty│ batch/proto│
└────────────┴────────────┴────────────┘
```

### Loss

可以组合：

\[
L_{reward}=
\lambda_1L_{regression}
+\lambda_2L_{pairwise}
+\lambda_3L_{listwise}
+\lambda_4L_{calibration}
+\lambda_5L_{censoring}
\]

其中 regression 不要求所有 task 共享同一量纲。

### Batch / protocol correction

可使用层级模型：

\[
y_i=f_\phi(x_i,C_i)+b_{batch(i)}+p_{protocol(i)}+\epsilon_i
\]

避免模型把实验批次差异误学成序列或结构规律。

---

## 6.3 Stage B — Pairwise / Listwise Preference Optimization

同一 condition 内构造：

\[
x^+ \succ x^-
\]

并优先使用实验 preference。

训练顺序建议：

1. supervised ranking；
2. adapter/head DPO；
3. listwise preference optimization；
4. 再考虑 group-relative RL。

### Preference weighting

每一对 preference 使用置信度权重：

\[
w_{ij}=P(y_i>y_j\mid D)
\]

对实验差值小于测量误差的 pair，不应强制建立 hard preference。

### 泛化保护

总目标增加：

\[
L=L_{pref}
+\beta L_{KL}
+\gamma L_{replay}
+\delta L_{diversity}
\]

其中：

- \(L_{KL}\)：限制与 reference policy 偏移；
- \(L_{replay}\)：保留一般任务与历史 target；
- \(L_{diversity}\)：防止设计坍缩到单一 scaffold / sequence family。

---

## 6.4 Stage C — Experimental-Normalized Group Relative Policy Optimization（EN-GRPO）

这是 Route 06 最值得形成独立方法学贡献的模块之一。

### 为什么不能直接把实验值当 reward

若直接使用：

\[
r_i=y_i
\]

不同实验之间会出现：

- unit 不同；
- dynamic range 不同；
- batch shift；
- censoring；
- replicate variance；
- target-specific ceiling。

因此每个 condition 构造 group：

\[
G_C=\{x_1,...,x_K\}
\]

先得到 batch/protocol-corrected posterior reward：

\[
\tilde r_i=E[f_i\mid D]
\]

或者 success probability：

\[
\tilde r_i=P(f_i>f_{baseline}\mid D)
\]

然后按组计算 advantage：

\[
A_i=
\frac{
\tilde r_i-\mu(G_C)
}{
\sqrt{\sigma^2(G_C)+\sigma^2_{measurement,i}+\epsilon}
}
\]

最后优化：

\[
L_{EN-GRPO}
=
- E\left[
\min(
\rho_iA_i,
clip(\rho_i,1-\epsilon,1+\epsilon)A_i
)
\right]
+\beta D_{KL}(\pi_\theta\|\pi_{ref})
\]

### 多目标 reward

不要简单求：

\[
r=w_1y_{bind}+w_2y_{expr}+w_3y_{stab}
\]

优先使用：

- Pareto rank；
- constrained reward；
- hypervolume contribution；
- lexicographic objective。

例如：

```text
先满足 expression > threshold
        ↓
再优化 binding
        ↓
在 binding 相近时优先 stability / novelty
```

这样比固定线性权重更不容易 reward hacking。

---

## 6.5 Stage D — Process Verifier

这是 Route 06 与 Route 04/05 连接的第二个核心创新。

对 diffusion / flow / iterative refinement trajectory：

\[
z_T\rightarrow z_{T-1}\rightarrow...\rightarrow z_0
\]

训练 verifier：

\[
V_\psi(z_t,t,C)
\rightarrow
P(\text{final success}\mid z_t,C)
\]

### 输入

可以包含：

- 当前 sequence latent；
- backbone coordinates；
- pair representation；
- condition / target embedding；
- timestep；
- motif / interface mask；
- teacher scores；
- local uncertainty。

### 输出

建议不是单一 value，而是：

\[
V_\psi=
[
P_{success},
P_{expression},
P_{geometry},
P_{constraint},
U
]
\]

### Process reward

进一步预测：

\[
\Delta V_t=
V(z_{t-\Delta})-V(z_t)
\]

用来判断当前生成步骤是否真正改善设计。

### Process supervision 来源

可以使用：

1. 完整 rollout 后的最终 computational score；
2. 完整 rollout 后的实验结果；
3. motif RMSD / clash / geometry violation；
4. sequence–structure consistency；
5. 多 teacher consensus；
6. trajectory 中人为构造的局部 perturbation。

湿实验数据少时，可以先用计算 endpoint 大规模训练 verifier，再用实验结果校准 final layers / adapter。

---

## 6.6 Stage E — Verifier-Guided Test-Time Search

基础生成不再固定“一路 denoise 到底”。

### 简单版本：Best-of-N + Verifier

```text
生成 N 条 trajectory
      ↓
中间 timestep 评分
      ↓
early prune
      ↓
只完成 top-B trajectory
```

### 中等版本：Beam Search on Flow Trajectory

每个 checkpoint：

1. 每个 active state sample \(K\) 个 proposal；
2. verifier scoring；
3. 保留 top-B；
4. 对高不确定状态增加 branch；
5. 对明显坏状态 early terminate。

搜索分数：

\[
S(z_t)=
\alpha V_\psi(z_t)
+\beta R_{physics}(z_t)
+\gamma R_{constraint}(z_t)
+\delta R_{novelty}(z_t)
-\lambda U_{risk}(z_t)
\]

### 高阶版本：MCTS / Value-Guided Search

定义：

- node = partial protein state；
- action = refinement / denoise proposal；
- value = verifier；
- terminal reward = computational + experimental reward。

首轮不建议直接实现完整 MCTS，优先证明 beam/best-of-N 的 scaling 曲线。

### 最重要的验证实验

固定模型参数，改变 test-time budget：

```text
1× / 2× / 4× / 8× FLOPs
```

比较：

- designability；
- hit rate；
- verifier calibration；
- experiment success；
- cost per successful design。

若 hard targets 上出现稳定正向 scaling，即可形成“protein test-time scaling”核心结果。

---

## 6.7 Stage F — Target-Specific Temporary Adaptation

对于极难 target，不要求全局模型一次性解决。

定义：

\[
\theta_C=\theta_{base}+\Delta\theta_C
\]

其中 \(\Delta\theta_C\) 只存在于当前 target session。

### 可训练对象

优先级：

1. reward / verifier head；
2. router；
3. LoRA adapter；
4. guidance head；
5. 少量 flow blocks；
6. 最后才考虑全参数。

### Target-specific synthetic curriculum

例如 binder target 自动构造：

- hotspot perturbation；
- epitope-neighbor variants；
- target side-chain rotamers；
- homolog / escape mutation；
- mild backbone perturbation；
- decoy interface。

然后：

\[
x_i\sim\pi_{\theta_C}(x\mid C_j)
\]

利用 verifier / physics / teacher consensus 进行数轮快速适配，再执行正式设计。

### 安全机制

- adapter sandbox；
- target session 结束后默认不 merge；
- 只有跨 target 重复验证有效的更新才进入 global replay；
- global model 必须通过 anchor benchmark 后才能接受 merge。

---

## 6.8 Stage G — Bayesian Active Learning / Experimental Design

### MVP heuristic

第一阶段可以继续使用：

- 40–60% exploitation；
- 20–30% diversity / novelty；
- 20–30% disagreement / uncertainty；
- 额外固定 random / rule-based control。

### V2 acquisition objective

升级为：

\[
a(x)=
\alpha EI(x)
+\beta IG(x)
+\gamma Disagreement(x)
+\delta Diversity(x)
-\lambda Cost(x)
\]

其中：

- EI = expected improvement；
- IG = expected information gain。

### Batch selection

实验不是一次选一个，而是一次选 96/384/1,000 个，因此必须做 batch acquisition。

建议：

1. 先计算每个候选单点 acquisition；
2. greedy / submodular batch selection；
3. 加 sequence identity / structure similarity penalty；
4. 控制 scaffold family 配额；
5. 固定 5–15% random control。

目标是避免整个实验 plate 都被一个局部 scaffold family 占满。

---

## 7. 与 Route 01：Multi-Teacher Distillation 的接口

Route 06 不应只接收一个 teacher score。

### 7.1 Relational Teacher Representation

不同 teacher 输出空间不同，因此保留：

- residue pair relation；
- contact map；
- distance geometry；
- sequence coupling；
- interface organization；
- uncertainty。

而不是要求 hidden state 直接相等。

定义 teacher relation matrix：

\[
D_k(i,j)=d(h_i^k,h_j^k)
\]

student relation：

\[
D_s(i,j)=d(h_i^s,h_j^s)
\]

蒸馏可以使用 relational / OT / GW 类 loss：

\[
L_{rel}=\sum_k w_k D(D_s,D_k)
\]

### 7.2 Teacher Router

\[
w_k(x,C)=softmax(R_\omega(x,C,U_k))
\]

使不同 task 自动选择更可信 teacher。

### 7.3 Disagreement 作为信号

teacher disagreement 不删除，而用于：

- uncertainty；
- active learning；
- hard-example curriculum；
- wet-lab priority；
- verifier calibration。

---

## 8. 与 Route 04：Joint Sequence–Structure Flow 的接口

Route 04 推荐暴露以下中间状态给 Route 06：

```python
trajectory = {
    "t": t,
    "seq_latent": s_t,
    "coord": x_t,
    "pair_repr": p_t,
    "condition_repr": c,
    "uncertainty": u_t,
}
```

使 verifier 能够在中间 timestep 工作。

### 8.1 Few-Step Distillation

在稳定 teacher flow 后训练 few-step student：

\[
F_S(z_t,t,s)\approx z_s^{teacher}
\]

建议评估：

```text
100 → 32 → 16 → 8 → 4 steps
```

Loss：

\[
L_{flow-distill}=
\lambda_1L_{coord}
+\lambda_2L_{FAPE}
+\lambda_3L_{torsion}
+\lambda_4L_{sequence}
+\lambda_5L_{pair}
\]

Route 06 verifier 可以作为额外蒸馏约束：

\[
L=L_{flow-distill}+\lambda_6L_{value-preservation}
\]

避免 student 虽然几何接近 teacher trajectory，但 success probability 明显下降。

---

## 9. 与 Route 05：Hierarchical MoE / Adaptive Compute 的接口

单纯 MoE 不作为主要创新，推荐升级为：

```text
Expert Routing
×
Mixture-of-Depths
×
Adaptive Flow Steps
```

### 9.1 Residue-level adaptive depth

每层计算：

\[
g_i^l=Router(h_i^l,C,U_i,V_i)
\]

只让 top-K residue 进入 expensive block。

优先增加计算的位置：

- interface；
- catalytic residues；
- motif 周边；
- flexible loop；
- high uncertainty residue；
- verifier 判断的 high-impact region。

其余 residue 走：

- skip；
- cheap mixer；
- low-rank update。

### 9.2 Sample-level adaptive compute

如果 verifier 在中间 timestep 已高度确定：

```text
高成功概率 + 低不确定性 → early accept / fewer steps
高失败概率 + 低不确定性 → early reject
中等概率 + 高不确定性 → allocate more compute
```

目标是优化：

\[
\text{quality per FLOP}
\]

而不是只优化 absolute quality。

---

## 10. 防 Reward Hacking 与模型坍缩

### 10.1 多目标而非单一 scalar

reward model 必须保留 primary + guardrails。

### 10.2 正交验证

至少保留一部分最终成功标准不直接用于训练，例如：

- secondary assay；
- orthogonal binding assay；
- blinded replicate；
- external structure prediction model。

### 10.3 Hard-negative replay

建立长期库：

```text
high proxy / low experiment
high verifier / low experiment
high binding / no expression
high confidence / aggregation
```

每轮强制 replay。

### 10.4 Random control

每轮固定 5–15% 随机或规则 baseline，以估计：

- selection bias；
- active-learning uplift；
- model drift。

### 10.5 Policy constraint

- KL to reference；
- general replay；
- diversity regularizer；
- family-balanced sampling；
- anchor benchmark gate。

### 10.6 Generalization gate

任何新 checkpoint 必须通过：

```text
当前 task ↑
且
historical tasks 不显著下降
且
OOD family 不出现方向性恶化
且
diversity 不坍缩
```

否则仅保留为 task-specific adapter。

---

## 11. 评估体系

Route 06 的评估必须同时衡量模型效果、实验效率、泛化和计算效率。

### 11.1 Primary efficacy

- blind experimental hit rate；
- primary endpoint effect size；
- top-K success；
- success per 100 synthesized constructs。

### 11.2 Guardrails

- expression；
- solubility；
- aggregation；
- stability；
- manufacturability proxy。

### 11.3 Generalization

至少分：

- IID target；
- target-held-out；
- family-held-out；
- scaffold-held-out；
- low-homology OOD。

### 11.4 Calibration

- reward calibration；
- verifier calibration；
- uncertainty-error correlation；
- high-uncertainty enrichment of failures。

### 11.5 Active-learning efficiency

定义：

\[
E_{AL}=
\frac{\Delta performance}{\# experiments}
\]

以及：

- cost per hit；
- experiments needed for +10% relative improvement；
- information gain per assay dollar。

### 11.6 Test-time scaling

至少绘制：

\[
SuccessRate\ vs.\ TestTimeFLOPs
\]

并分别比较：

- random best-of-N；
- final verifier only；
- process verifier；
- beam search；
- adaptive compute。

---

## 12. 必做 Ablation

为了证明技术创新不是组件堆叠，至少做以下消融。

### 12.1 Preference / RL

```text
SFT/ranker only
vs DPO
vs listwise
vs vanilla group RL
vs EN-GRPO
```

### 12.2 Reward normalization

```text
raw assay value
vs per-target z-score
vs hierarchical corrected reward
vs uncertainty-aware group advantage
```

### 12.3 Search

```text
no verifier
vs final verifier
vs process verifier
vs process verifier + branching
```

### 12.4 Active learning

```text
Top predicted only
vs random
vs heuristic exploit/diversity/disagreement
vs Bayesian batch acquisition
```

### 12.5 Generalization protection

```text
no replay
vs replay
vs replay + KL
vs replay + KL + anchor gate
```

### 12.6 Target-specific adaptation

```text
base model
vs verifier-only adaptation
vs router adaptation
vs LoRA adaptation
```

---

## 13. 关键实验设计

## 13.1 闭环实验

Round 0：

- frozen base model；
- 计算 ranking；
- random baseline；
- 获取第一批实验数据。

Round 1：

- reward/ranker；
- DPO/listwise；
- blind next-round test。

Round 2：

- EN-GRPO；
- active learning；
- process verifier。

Round 3：

- verifier-guided search；
- target-specific adaptation；
- test-time scaling evaluation。

### 关键要求

每轮都保留：

- historical anchor；
- random baseline；
- unchanged reference policy；
- blinded experimental evaluation。

否则无法判断提升来自算法还是样本选择偏差。

---

## 14. 工程实现建议

### 14.1 模型组件

推荐拆成独立模块：

```python
BaseGenerator
ProcessVerifier
FinalRewardModel
TeacherRouter
AcquisitionModel
TargetAdapter
ExperimentNormalizer
PolicyTrainer
```

不要把所有能力一开始塞入一个 end-to-end checkpoint。

### 14.2 Adapter-first

首轮实验数据少，优先：

- LoRA；
- low-rank router update；
- reward head；
- verifier head；
- guidance module。

当累计到足够跨 target 数据后，再周期性 merge 到 backbone。

### 14.3 Replay buffer

至少分五类：

```text
general foundation replay
historical experimental replay
hard negatives
OOD anchors
latest active-learning round
```

并按固定比例混合，避免最新一轮数据完全覆盖旧能力。

### 14.4 Versioning

每个实验结果必须可追溯：

```text
model checkpoint
sampling config
teacher versions
verifier version
assay protocol
batch
analysis code version
```

因为未来最重要的资产不是单个 checkpoint，而是“哪种模型状态 → 哪种实验设计 → 哪种真实结果”的闭环数据。

---

## 15. 资源与成本

资源高度依赖 base model 大小和是否训练 backbone，因此分三级。

### Tier 1 — MVP

目标：验证 experimental preference alignment。

- 1 个任务族；
- 96–384 constructs / round；
- adapter + reward/ranker；
- 不训练大 backbone；
- 1–8 张高端 GPU 即可完成绝大部分后训练验证。

### Tier 2 — Full Route 06

加入：

- process verifier；
- test-time search；
- Bayesian acquisition；
- 多 target；
- 384–1,000 constructs / round。

主要成本会逐渐从训练转移到：

- teacher inference；
- large-scale candidate generation；
- structure verification；
- wet-lab throughput。

### Tier 3 — Generalist Integration

与 Route 01–05 全面联合训练时才需要：

- 多节点 H100/H200/B200 级训练；
- distributed rollout；
- 大规模 replay；
- multi-task reward model；
- asynchronous experiment ingestion。

原则是：**Route 06 的 MVP 不应该等待最终大模型完成。**

---

## 16. 风险与缓解

### 风险 1：assay 噪声大于模型提升

缓解：

- replicate；
- randomized plate layout；
- batch-aware hierarchical model；
- preference uncertainty；
- blinded validation。

### 风险 2：数据量太少导致 RL 不稳定

缓解：

- 先 ranker / DPO；
- adapter-only；
- computational preference pretraining；
- conservative KL；
- replay。

### 风险 3：过拟合单一 target family

缓解：

- family-held-out；
- multi-target replay；
- target-specific adapter sandbox；
- global merge gate。

### 风险 4：reward model 被 exploit

缓解：

- orthogonal assay；
- hard-negative replay；
- reward ensemble；
- uncertainty penalty；
- final endpoint 与 training reward 部分解耦。

### 风险 5：verifier search 只会挑 proxy-friendly 样本

缓解：

- verifier 用真实实验持续校准；
- 保留 random arm；
- 比较 computational success 与 wet-lab success 的 scaling 曲线；
- 对高 verifier / 低实验样本重点回灌。

### 风险 6：test-time scaling 成本太高

缓解：

- uncertainty-triggered compute；
- early reject；
- Mixture-of-Depths；
- few-step flow distillation；
- 只对 hard targets 开启高预算模式。

---

## 17. Go / No-Go 标准

### Gate A — Reward Model

继续条件：

- family-held-out ranking 明显优于单 teacher；
- uncertainty 能富集失败样本；
- calibration 可接受。

否则：不进入 RL。

### Gate B — Preference Optimization

继续条件：

- 下一轮盲测 primary endpoint 或 hit rate 改善；
- guardrail 不恶化；
- diversity 不显著下降。

否则：回到 reward 数据与 preference construction。

### Gate C — EN-GRPO

继续条件：

- 相比 DPO/listwise 有额外增益；
- 不出现明显 reward hacking；
- OOD 下降在预算范围内。

否则：保持 DPO，不强行使用 RL。

### Gate D — Process Verifier

继续条件：

- 中间 timestep 对最终成功具有可预测性；
- early pruning 不显著损害最佳候选召回；
- verifier-guided search 优于同 FLOPs random sampling。

否则：verifier 仅作为 final ranking 模块。

### Gate E — Test-Time Scaling

成功标准：

\[
SuccessRate_{2x}>SuccessRate_{1x}
\]

且在 4× 或 8× 预算下仍有正向收益，特别是在 hard-target subset 上。

---

## 18. 预计效果

### 短期

证明：

> 实验 preference 可以稳定改变生成分布，并提高下一轮真实实验 hit rate。

### 中期

证明：

> process verifier + adaptive search 可以在不重新训练大型 backbone 的情况下，通过增加 test-time compute 提高 hard-target 成功率。

### 长期

形成：

```text
Multi-Teacher Prior
        ↓
Generalist Generator
        ↓
Process Verifier
        ↓
Adaptive Search
        ↓
Wet-Lab Preference
        ↓
Experimental Group RL
        ↓
Bayesian Active Learning
        └─────────────↺
```

模型能力的上限逐步从“最好计算 teacher 的能力”转变为“模型 + 搜索 + 真实实验反馈”的联合上限。

---

## 19. 预期方法学创新点

如果最终完成，建议不要把论文创新表述成“Protein DPO”或“Protein RL”。更强的技术 claim 是：

### Innovation 1 — Experimental-Normalized Group Preference Optimization

针对多 target、多 assay、异质实验噪声设计 uncertainty-aware group-relative objective，使真实实验结果能够稳定用于蛋白生成模型的 RL 后训练。

### Innovation 2 — Process-Supervised Protein Design Verifier

首次系统性学习蛋白质生成 trajectory 中间状态的成功概率和 progress signal，用于 early rejection、branching 和 search。

### Innovation 3 — Verifier-Guided Test-Time Scaling

将蛋白质设计从固定计算生成转为可按 target 难度动态增加搜索和 refinement 预算，并验证 success–compute scaling relationship。

### Innovation 4 — Bayesian Experimental Feedback Loop

把实验选择从 top-score screening 升级成同时优化 predicted performance、information gain、teacher disagreement、diversity 和实验成本的 batch experimental design。

### Innovation 5 — Safe Target-Specific Adaptation

对 hard target 临时更新 adapter/router/verifier，使模型获得 task-specific test-time learning 能力，同时通过 sandbox 和 generalization gate 防止破坏 generalist backbone。

---

## 20. 最终成功标准

Route 06 被认为真正成功，需要同时达到：

1. 连续 2–3 轮盲法实验相对 frozen baseline 提高 hit rate 或 primary endpoint；
2. guardrail assay 不出现系统性恶化；
3. family-held-out / target-held-out 不出现明显反向；
4. general capability 下降控制在预设预算内，建议首版 <5%；
5. uncertainty 能有效富集失败、高价值或 teacher-conflict 样本；
6. active learning 相比 top-score-only 策略减少达到同等效果所需的实验数；
7. verifier-guided search 在相同 FLOPs 下优于 random best-of-N；
8. hard-target subset 出现可重复的 test-time scaling；
9. 每个成功实验 hit 的总成本随迭代下降；
10. 模型逐步发现计算 teacher 不认可、但真实实验表现更优的设计。

第 10 点尤其重要：如果模型最终只能重复 teacher 的偏好，则 Route 06 没有真正突破 teacher ceiling；只有出现经过盲法实验验证的“teacher-disagreement winner”，才能证明实验闭环产生了新的设计知识。

---

## 21. 推荐实施顺序

不建议一次实现全部模块，优先顺序为：

```text
P0  数据 schema + random control + experimental ranker
 ↓
P1  Pairwise/Listwise preference + adapter DPO
 ↓
P2  EN-GRPO + uncertainty normalization
 ↓
P3  Active learning / Bayesian batch acquisition
 ↓
P4  Process verifier
 ↓
P5  Verifier-guided beam / best-of-N search
 ↓
P6  Target-specific adaptation
 ↓
P7  MoD / adaptive flow / generalist integration
```

其中 P0–P2 就可以验证 Route 06 的核心商业与科学价值；P3–P5 构成最值得发表的方法学创新；P6–P7 则把 Route 06 扩展为下一代 test-time scalable protein design system。
