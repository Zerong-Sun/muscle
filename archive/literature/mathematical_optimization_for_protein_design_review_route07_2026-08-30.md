# 从生成模型到几何黑箱优化：数学优化前沿对蛋白质设计的启示与 Route 07 研究路线

**版本：2026-08-30**  
**文档类型：学术综述 / 数学方法学综述 / 蛋白质 AI 技术路线评估**  
**研究主题：Mathematical Optimization × Protein Design**

---

## 摘要

过去数年，蛋白质 AI 的主要叙事是“生成”：蛋白语言模型学习序列分布，扩散模型或流模型学习结构分布，随后通过条件生成、guidance、ranking 或实验反馈得到满足目标的候选。然而，从优化理论看，蛋白质设计更自然地属于一个**高维、强约束、非凸、离散–连续耦合、评价昂贵且存在模型误差的黑箱优化问题**。生成模型并没有消除优化问题，而是在很大程度上学习了一个可行域先验，使优化能够从整个组合空间收缩到“像蛋白、能折叠、结构合理”的低维区域。由此，一个更具统一性的研究视角是：

\[
\boxed{
\text{Protein Design}
=
\text{Black-box Optimization on Learned Biological Geometry}
}
\]

本文系统调研 2024–2026 年数学优化、统计机器学习、最优传输、随机控制、黎曼几何、零阶优化、分层空间、鲁棒优化及其与蛋白质设计交叉的最新工作，并重新评估哪些数学思想仍有真正的方法学空白。综述表明，普通的 Riemannian flow matching、SE(3)/SO(3) 几何、torsion torus、Schrödinger bridge、Pareto optimization、Bayesian optimization、ADMM/proximal constrained diffusion 以及 latent-manifold optimization 已经在蛋白质或相邻生物设计问题中出现，因此不能再仅以“把某数学工具首次用于蛋白”作为核心创新。

相比之下，本文识别出五个更有潜力的空白：(1) **stratified mixed discrete–continuous protein geometry**：将序列变化视为 strata 之间的 jump，将构象变化视为 stratum 内的连续流；(2) **Riemannian zeroth-order experimental optimization**：只利用湿实验 function evaluations，在蛋白可行几何上估计内禀梯度；(3) **function-aware learned Riemannian metric**：让距离本身编码功能敏感性、能量柔性和不确定性，而非固定使用 SE(3) 几何；(4) **optimal-control process intelligence**：把生成过程中的 verifier、guidance、branching、stopping 和 compute allocation 统一为价值函数与随机最优控制问题；(5) **distributional and robust protein optimization**：不优化单个候选或单个 proxy，而在蛋白分布与模型不确定性集合上优化实验成功概率、鲁棒性和多样性。

基于文献重叠度、数学原创性、实现难度和潜在论文层级，本文建议新增一条独立于原 Route 03–06 的 **Route 07 — Geometric Black-Box Protein Optimization**。其最值得首先验证的版本不是从头训练超大模型，而是在已有 protein generator 上构建一个**低维内禀方向上的 robust Riemannian zeroth-order optimizer**，并检验“实验查询复杂度是否主要依赖 intrinsic design dimension 而不是 ambient sequence–structure dimension”。若这一假设成立，它可能同时产生方法学创新和一个更深的蛋白设计结论：高维蛋白功能景观中，实际可工程化的改善方向可能集中于低维 design subspace。

---

# 1. 为什么要把蛋白质设计重新表述为优化问题

## 1.1 经典计算蛋白设计本来就是优化

在深度生成模型出现之前，计算蛋白设计通常写成：

\[
s^\star
=
\arg\min_s
E(s, X^\star(s)),
\]

其中：

\[
X^\star(s)
=
\arg\min_X E(s,X).
\]

即外层选择序列，内层寻找构象或侧链 packing；本质上是一个组合优化与连续优化嵌套的问题。

现代生成模型改变的是搜索方式，而不是问题本质。

---

## 1.2 现代蛋白设计更一般的数学形式

设：

- \(s\in\mathcal A^L\)：氨基酸序列；
- \(X\)：主链、侧链或全原子构象；
- \(c\)：设计条件，例如 target、motif、ligand；
- \(R_{\rm exp}(s,X,c)\)：真实实验功能；
- \(\mathcal F\)：可折叠、化学合理、满足结构约束的可行集合。

理想问题为：

\[
\max_{s,X}
R_{\rm exp}(s,X,c)
\quad
\text{s.t.}
\quad
(s,X)\in\mathcal F.
\]

但真实情况下：

\[
R_{\rm exp}
\]

没有解析表达式，没有梯度，每次函数查询可能意味着一次合成、表达、纯化和功能实验。

因此它是：

> **expensive noisy black-box constrained optimization。**

---

# 2. 生成模型实际上做了什么：学习可行域，而不是消灭优化

一个生成模型：

\[
p_\theta(s,X)
\]

可被理解为对蛋白可行域的概率近似。

它将一个巨大搜索空间：

\[
|\mathcal A|^L
=
20^L
\]

压缩为高概率区域：

\[
\mathcal M_\theta
\subset
\mathcal A^L\times\mathcal X.
\]

于是设计问题从：

\[
\max_{x\in\mathcal X_{\rm ambient}}R(x)
\]

变成：

\[
\max_{x\in\mathcal M_\theta}R(x).
\]

这解释了为什么“生成模型 + 优化”比单独生成更具有统一性：生成模型负责学习**可行几何**，优化算法负责在可行几何中寻找高功能区域。

2026 年的 Diffeomorphic Optimization 已经非常明确地采用类似观点：生成模型给出从复杂数据流形到简单 base space 的可微映射，在 base space 做梯度优化等价于近似的 Riemannian gradient descent，并已直接应用于 protein secondary-structure targeting、peptide affinity 和 Rosetta energy optimization。

因此，“蛋白位于低维流形、在生成模型 latent/base space 中优化”这一最直接版本已经不是空白。

---

# 3. 第一类数学工具：Riemannian Geometry——重要，但已经成为基础设施

## 3.1 为什么蛋白天然需要非欧几何

一个 residue frame 常可表示为：

\[
(R_i,t_i)
\in
SO(3)\times\mathbb R^3.
\]

整个 backbone 则接近：

\[
SE(3)^N.
\]

侧链 torsion 则位于：

\[
\mathbb T^k
=
(S^1)^k.
\]

因此普通欧氏插值会错误处理旋转周期性、坐标等价和几何约束。

---

## 3.2 已有蛋白先例

### ReQFlow — ICML 2025

ReQFlow 使用 unit quaternion 和球面插值描述 residue rotation，并通过 rectification 大幅减少 backbone generation sampling steps。

### FlowPacker — Bioinformatics 2025

FlowPacker 将 side-chain torsion 作为 torus 上的变量，使用 torsional Riemannian flow matching。

### Riemannian Variational Flow Matching — ICLR 2026

RG-VFM 指出，在曲率空间中：

- endpoint prediction；
- velocity prediction；
- noise prediction；

不再像欧氏空间那样近似等价。工作进一步分析了 RFM 缺失的 curvature-dependent Jacobi-field penalty，并在 protein generation 上验证。

### Constrained Diffusion for Protein Design — ICLR 2026

该工作把 proximal feasibility updates 与 ADMM decomposition 引入 protein diffusion，处理硬结构、键、chirality、motif、pocket 等约束，并实现精确 constraint satisfaction。

---

## 3.3 因此哪些 claim 已经不能做

以下方向本身已不足以成为 headline：

- “Protein generation on SE(3)”；
- “Riemannian flow matching for protein”；
- “torsional manifold generation”；
- “使用 proximal projection 保证结构约束”；
- “将 ADMM 引入 protein diffusion”。

它们更适合作为 Route 07 的数学基础模块。

---

# 4. 真正更深的问题：蛋白空间可能不是一个 manifold

经典 manifold hypothesis 假定数据位于一个固定维度的光滑流形：

\[
\mathcal M\subset\mathbb R^D.
\]

但蛋白的序列–结构空间明显更复杂。

固定序列 \(s\) 下：

\[
X\in \mathcal M_s
\]

可能构成一个连续构象流形。

突变后：

\[
s\rightarrow s'
\]

得到另一个：

\[
\mathcal M_{s'}.
\]

因此整体更自然地表示为：

\[
\mathcal X
=
\bigsqcup_{s}
\mathcal M_s.
\]

这是多个不同流形的并。

---

# 5. Stratified Space：比单一流形更符合蛋白设计

2026 年的 **A Deep Generative Approach to Stratified Learning** 系统研究了：

> 数据不是一个 manifold，而是多个不同内禀维度 strata 的并。

该工作建立了在 stratified spaces 上学习概率分布和内禀维度的理论，并在 molecular dynamics 数据上验证。

蛋白特别符合这一形式，因为不同状态可能具有：

- 不同 sequence；
- 不同 chain length；
- 不同 oligomerization state；
- 不同 domain topology；
- 不同 disulfide connectivity；
- 不同 conformational basins；
- 不同 ligand-bound state。

这些对象甚至可能不具有相同维数。

---

# 6. Route 07 的第一个核心数学对象：Stratified Protein Space

可定义：

\[
\mathfrak P
=
\bigcup_{\alpha\in\mathcal I}
\mathcal M_\alpha,
\]

其中每个：

\[
\mathcal M_\alpha
\]

表示一个特定 sequence/topology/connectivity 下的连续构象空间。

于是蛋白设计有两类运动。

### Stratum 内运动

\[
X_t\in\mathcal M_\alpha,
\]

通过连续动力学：

\[
dX_t
=
v_\theta(X_t,t)dt
+
\sigma dW_t^{\mathcal M}.
\]

### Strata 间跳跃

例如 amino-acid mutation：

\[
\alpha\rightarrow\beta
\]

通过离散 jump rate：

\[
q_{\alpha\beta}(X,t).
\]

最终系统是：

> **hybrid jump–diffusion on stratified biological space。**

---

# 7. 为什么 2026 年 hybrid jump-diffusion 特别值得关注

2026 年 7 月刚出现 **Sticky Jump Diffusions**，从数学上统一：

- masked discrete diffusion；
- continuous diffusion；
- hybrid diffusion。

它说明离散 jump 与连续 diffusion 不必是两个随意拼起来的模型，而可以来自统一的连续时间 Markov 过程和 flux-balance 反演。

对蛋白而言，这提供一个非常自然的映射：

\[
\text{amino-acid mutation}
\leftrightarrow
\text{jump},
\]

\[
\text{conformational relaxation}
\leftrightarrow
\text{diffusion/flow}.
\]

当前蛋白 joint sequence–structure models 已经很多，但大多仍然把 sequence channel 和 structure channel 作为不同 representation heads 或不同 flow components。

更深的研究问题是：

> 能否把 sequence mutation 和 conformational dynamics 建模为同一个 hybrid stochastic process 的两种运动机制？

这是 Route 07 很值得保留的长期理论方向。

---

# 8. Schrödinger Bridge：有价值，但直接版本已经开始进入蛋白/肽设计

Schrödinger Bridge 可写成：

\[
\min_{P}
KL(P\|P_{\rm ref})
\]

subject to endpoint marginals。

它寻找相对于 reference stochastic process 最小控制代价的概率路径。

2026 年的 **Minimal-Action Discrete Schrödinger Bridge Matching for Peptide Sequence Design** 已将 peptide sequence 写成 amino-acid edit graph 上的 continuous-time Markov process，并使用 pretrained PLM 定义 biologically informed reference process。

因此：

> “用 Schrödinger bridge 做 protein sequence generation”

已经不适合作为独立 headline。

但它可作为 Route 07 中：

> **跨 strata 最小 action jump process**

的数学工具。

---

# 9. 第二个核心方向：Riemannian Zeroth-Order Optimization

这是本文认为最值得近期验证的方向。

## 9.1 为什么 zero-order 与湿实验完全匹配

真实蛋白实验只提供：

\[
y(x)
=
R_{\rm exp}(x)+\epsilon.
\]

没有：

\[
\nabla R_{\rm exp}(x).
\]

因此 directed evolution 从优化理论看就是典型：

> zeroth-order optimization。

传统 two-point estimator：

\[
\hat g(x)
=
\frac{d}{2\mu}
[f(x+\mu u)-f(x-\mu u)]u.
\]

但蛋白不允许任意：

\[
x+\mu u
\]

因为扰动很容易离开合理蛋白空间。

---

# 10. Riemannian Zeroth-Order Estimator

在 manifold 上：

\[
u\in T_x\mathcal M.
\]

构造：

\[
x^+
=
\operatorname{Retr}_x(\mu u),
\]

\[
x^-
=
\operatorname{Retr}_x(-\mu u).
\]

只查询：

\[
R(x^+),R(x^-).
\]

估计：

\[
\widehat{\operatorname{grad}_{\mathcal M}R}(x)
=
\frac{d}{2\mu}
[R(x^+)-R(x^-)]u.
\]

再更新：

\[
x_{k+1}
=
\operatorname{Retr}_{x_k}
\left(
\eta
\widehat{\operatorname{grad}_{\mathcal M}R}
\right).
\]

这提供了一个非常直接的：

> **wet-lab experimental gradient ascent on learned protein geometry。**

---

# 11. 2026 年 Riemannian ZO 的数学进展

### ICLR 2026：Structure-Preserving Riemannian Zeroth-Order Gradient Estimation

该工作研究 geodesically incomplete manifolds 上的 zero-order estimator，并给出 intrinsic MSE 和 convergence analysis。

核心意义是：

> estimator error 可以由 manifold intrinsic geometry 描述，而不是 ambient embedding dimension。

### 2026-08-27：PRISM-ZO

刚发表的 **Projection-robust zeroth-order optimization on manifolds under heavy-tailed oracle noise** 又加入两个非常适合湿实验的要素：

1. low-dimensional random tangent subspace；
2. median-of-means / Huber robust aggregation。

设 ambient dimension 为 \(D\)，manifold dimension 为 \(d\)，但只在：

\[
m\ll d
\]

维 tangent subspace 中做 query。

这与实验成本受限的蛋白工程高度吻合。

---

# 12. 为什么“Projected Riemannian ZO”可能非常适合蛋白

一个长度 300 的蛋白即使只用 sequence 表示，也有巨大的组合维数。

但真实功能改善可能只涉及：

- active-site first shell；
- second shell；
- flexible loop；
- interface hot spot；
- allosteric sector。

也就是说局部有效设计方向可能集中在：

\[
m\ll D
\]

的低维子空间。

因此最关键的科学假设可以写成：

\[
\boxed{
\text{Protein functional optimization has low intrinsic query dimension.}
}
\]

如果成立，实验查询复杂度应该更多由：

\[
m
\]

决定，而不是完整 ambient dimension。

这是一个很强、可证伪、同时具有数学和生物意义的假设。

---

# 13. 如何把 96-well 实验重新设计成“梯度测量”

假设每轮有 96 个实验。

传统 active learning：

> 独立选出 96 个预测最优候选。

Riemannian ZO 可以选择 48 个 tangent directions：

\[
u_1,\ldots,u_{48}.
\]

每个方向构造一对：

\[
x_i^+,\quad x_i^-.
\]

实验得到：

\[
R_i^+,R_i^-.
\]

于是每一对都提供一个 directional derivative estimate：

\[
D_{u_i}R
\approx
\frac{R_i^+-R_i^-}{2\mu}.
\]

整个实验板实际上变成：

> **一个 noisy experimental gradient measurement device。**

这是比普通 active learning 更明确的优化解释。

---

# 14. 怎样生成“合法的 tangent perturbation”

这是最重要的蛋白特异性技术问题。

## 14.1 结构空间方向

对 backbone frame：

\[
u_i
\in
\mathfrak{se}(3)
\]

并通过 exponential map/retraction 得到新 frame。

## 14.2 torsion directions

对：

\[
\phi,\psi,\chi
\]

使用 torus tangent perturbation。

## 14.3 sequence directions

序列本身没有普通线性 tangent space。

可以考虑三个方案。

### A. PLM latent tangent

在 protein language model embedding manifold 中定义：

\[
u\in T_z\mathcal M_{\rm latent}
\]

然后 decode 到 discrete sequence。

### B. mutation graph tangent surrogate

把局部允许 mutation 看作 graph directions：

\[
e_{i,a\to b}.
\]

### C. simplex / information geometry

将每位 amino-acid distribution：

\[
p_i\in\Delta^{19}
\]

放在概率 simplex 上，用 Fisher–Rao / mirror geometry 优化，再离散化。

长期看，C 最干净；短期 PoC 可先用 A 或 B。

---

# 15. 不应该各向同性随机 perturbation

最新 zero-order 理论中越来越重视：

> directional alignment。

在蛋白里尤其明显。

随机动一个表面 residue 和扰动 catalytic Lys 的信息价值完全不同。

因此可定义 proposal：

\[
u
\sim
q_\phi(u|x)
\]

而不是均匀采样。

\(q_\phi\) 可以来自：

- Process Verifier；
- teacher disagreement；
- sequence conservation；
- DMS sensitivity；
- MD flexibility；
- active-site annotation；
- epistemic uncertainty。

这会把 Route 04 的 verifier 与 Route 07 的 zero-order optimizer 直接连接起来。

---

# 16. 第三个核心方向：学习 Riemannian Metric，而不是人工规定 Metric

经典 protein geometry 通常固定：

\[
g_0.
\]

例如：

- Euclidean translation；
- canonical SO(3) metric；
- torus metric。

但“几何距离相近”并不等于“功能相近”。

---

# 17. Functional Metric

假设两个结构 perturbation：

\[
\delta x_1,\delta x_2
\]

欧氏范数相同：

\[
\|\delta x_1\|
=
\|\delta x_2\|.
\]

如果：

- \(\delta x_1\)：surface loop 微小移动；
- \(\delta x_2\)：catalytic geometry 改变 0.5 Å；

它们的功能意义完全不同。

因此定义：

\[
g_x(v,v)
=
v^\top G_\phi(x,c)v.
\]

其中 metric 可以编码：

\[
G_\phi
=
G_{\rm structure}
+
\lambda_1G_{\rm function}
+
\lambda_2G_{\rm uncertainty}
+
\lambda_3G_{\rm energy}.
\]

那么 geodesic distance 变成：

> 功能意义下的设计距离。

---

# 18. Metric Flow Matching 与 2026 的 CDC-FM

### Metric Flow Matching

Metric Flow Matching 通过 data-induced Riemannian metric 构造 approximate geodesics，而不是使用欧氏直线 interpolation。

### Carré du champ Flow Matching — ICLR 2026

CDC-FM 使用空间依赖的 anisotropic covariance：

\[
\Sigma(x)
\]

代替 isotropic noise：

\[
\sigma^2I.
\]

其关键含义是：

> 数据空间的不同方向具有不同允许移动尺度。

这与蛋白功能敏感性极为吻合。

目前 CDC-FM 的验证包括 synthetic manifolds、point clouds、single-cell、motion、image；在本次检索中没有发现其已作为完整 protein design framework 发表。

---

# 19. Protein-specific Learned Metric 的创新点

真正值得做的不是：

> “把 CDC-FM 应用于蛋白。”

而是定义**functional-biophysical metric**：

\[
G_\phi(x,c)
\]

同时学习：

- structural likelihood；
- local stiffness；
- MD covariance；
- evolutionary tolerance；
- functional sensitivity；
- experimental uncertainty。

然后用于三个地方：

### Generation

\[
\operatorname{Geo}_{G_\phi}(x_0,x_1).
\]

### Optimization

\[
x_{k+1}
=
\operatorname{Exp}^{G_\phi}_{x_k}
(-\eta \operatorname{grad}_{G_\phi}R).
\]

### Zeroth-order perturbation

只沿 metric-aware tangent directions 进行实验 query。

这才会形成一个统一的方法学故事。

---

# 20. 一个非常有意思的连接：Metric 与 Natural Gradient

如果 sequence state 使用概率分布：

\[
p_i(a),
\]

最自然的几何不是 Euclidean，而是 Fisher–Rao：

\[
g_{FR}.
\]

那么 sequence optimization 可以变成 natural gradient / mirror descent。

2026 年 information-geometric GFlowNet 工作已经开始用 trajectory family 的 Fisher–Rao geometry 定义 forward-policy natural gradient。

这提示：

> sequence、structure 和 generative policy 甚至可以各自具有不同 natural metric，再通过 product/fiber geometry 联合。

这是长期数学化模型的可能方向。

---

# 21. 第四个核心方向：Optimal Control

扩散/流模型产生：

\[
X_t.
\]

传统 guidance 通常写成 heuristic：

\[
v_{\rm guided}
=
v_\theta+\lambda\nabla R.
\]

但：

\[
\lambda
\]

通常由人调。

随机最优控制提供了更自然的形式。

---

# 22. Stochastic Optimal Control Formulation

设 uncontrolled generative dynamics：

\[
dX_t
=
b_\theta(X_t,t)dt
+
\sigma dW_t.
\]

加入 control：

\[
dX_t
=
[b_\theta(X_t,t)+u_t]dt
+
\sigma dW_t.
\]

优化：

\[
\max_u
\mathbb E
\left[
R(X_T)
-
\frac{\lambda}{2}
\int_0^T
\|u_t\|^2dt
\right].
\]

第一项要求最终 protein 高功能。

第二项限制 control energy，避免生成 trajectory 过度离开 pretrained protein prior。

于是：

\[
\boxed{
\text{Protein design}
=
\text{minimum-control-energy steering of a biological prior}
}
\]

---

# 23. 2025–2026 的相关数学进展

### Adjoint Matching — ICLR 2025

将 flow/diffusion reward fine-tuning 正式写成 stochastic optimal control，并推导 memoryless noise schedule 与 regression-based adjoint training。

### Adaptive Diffusion Guidance via Stochastic Optimal Control

将 guidance strength：

\[
w_t(x,c)
\]

变成动态 control，而非固定超参数。

因此“把 diffusion guidance 写成 optimal control”本身已经不是空白。

---

# 24. 真正适合蛋白的升级：Process Intelligence = Value Function

我们之前 Route 04 中定义：

\[
V_\phi(x_t,t)
=
P(\text{final success}|x_t).
\]

数学上它接近 control value function：

\[
V(x,t)
=
\sup_{u}
\mathbb E
\left[
R(X_T)
-
\int_t^T c(u_s)ds
\mid X_t=x
\right].
\]

这意味着 Process Verifier 不应只作为一个 neural score。

它可以被定义为：

> **未来最优可获得功能的 value estimate。**

于是得到 HJB 类型关系：

\[
\partial_t V
+
\sup_u
\{
\mathcal L^u V-c(u)
\}
=0.
\]

---

# 25. 最重要的新连接：Value of Computation

Route 05 原本讨论 adaptive compute。

如果仅做 gating：

> uncertainty 高 → 多跑几层。

这是 heuristic。

更深的形式是定义：

\[
V(x,C)
\]

其中 \(C\) 表示剩余计算预算。

继续计算的边际价值：

\[
\frac{\partial V}{\partial C}.
\]

只有当：

\[
\frac{\partial V}{\partial C}
>
\lambda_{\rm compute}
\]

时继续：

- deeper inference；
- more all-atom refinement；
- more branches；
- more MD；
- more teacher calls。

否则 early stop。

于是：

\[
\boxed{
\text{Adaptive Compute}
=
\text{Optimal Stopping / Value-of-Computation Problem}
}
\]

这比普通 Mixture-of-Depths 更具有理论完整性。

---

# 26. MD 在这里也可以自然进入，而不是作为固定 pipeline

MD 是昂贵 oracle。

现有 pipeline 常常：

> 所有 top candidates 都跑固定长度 MD。

Optimal-control / value-of-computation 视角下，可以决定：

\[
\text{whether to run MD},
\]

\[
\text{how long to run MD},
\]

\[
\text{which region to refine},
\]

\[
\text{whether MD information changes design decision}.
\]

即把 MD 看成**可购买的信息**。

定义：

\[
VOI_{\rm MD}(x)
=
\mathbb E[
V_{\rm after\ MD}(x)
]
-
V_{\rm before\ MD}(x).
\]

只有：

\[
VOI_{\rm MD}>Cost_{\rm MD}
\]

时才调用。

这会把 AI + MD hybrid model 从工程经验提升为 decision-theoretic framework。

---

# 27. 第五个方向：Distribution Optimization——不要只优化单个蛋白

真实实验通常一次做 24、48、96、384 个候选。

因此目标并不是：

\[
x^\star
=
\arg\max_x R(x).
\]

而应该优化候选分布：

\[
\rho(x).
\]

一个自然目标为：

\[
\mathcal F(\rho)
=
-\mathbb E_{\rho}[R(x)]
+
\tau KL(\rho\|p_0)
-
\beta H(\rho).
\]

三项分别表示：

- 高功能；
- 保持接近 biological prior；
- 保持 diversity。

---

# 28. Wasserstein Gradient Flow

在概率测度空间中：

\[
\partial_t\rho_t
=
\nabla\cdot
\left[
\rho_t
\nabla
\frac{\delta\mathcal F}{\delta\rho}
\right].
\]

这描述：

> 整个 protein population 如何向高 fitness 区域移动。

它和 directed evolution 的 population intuition 很接近，却提供了连续 variational interpretation。

2026 年 **One-Step Generative Modeling via Wasserstein Gradient Flows** 又显示，可以先构造 distribution-level gradient flow，再把整体演化 distill 成 one-step generator。

---

# 29. 对蛋白最有价值的不是“一步生成”，而是 Population Optimization

可考虑：

\[
\rho_0
=
\text{pretrained protein prior}
\]

逐轮得到：

\[
\rho_1,\rho_2,\ldots.
\]

实验每轮不是寻找一个最高分蛋白，而是让：

\[
\rho_t
\]

同时：

- 提升 mean fitness；
- 保持 entropy；
- 覆盖多个 mode；
- 控制与 natural protein distribution 的距离。

这种 formulation 特别适合：

- 96-well batch design；
- multi-objective engineering；
- rugged fitness landscapes；
- experimental uncertainty。

---

# 30. Extreme-event View：优秀蛋白可能是“尾部事件”

很多蛋白设计问题真正关心的是：

> distribution 的极端高功能 tail。

2026 年 8 月的新工作 **CVaR-Penalized Wasserstein Gradient Flows** 研究了如何让生成模型更好覆盖 rare/extreme events。

这提示 protein optimization 可以采用：

\[
CVaR_\alpha(R)
\]

而不只是：

\[
\mathbb E[R].
\]

例如设计目标可以是：

> 最大化 top 1% candidates 的可靠功能，同时保持生成覆盖。

但该方向目前更适合作为 Route 07 的后续支线，而不是首个 PoC。

---

# 31. 第六类工具：Distributionally Robust Optimization

这是解决“proxy hacking / model cheating”的重要数学框架。

## 31.1 蛋白设计中的核心风险

模型优化的是：

\[
\hat R(x)
\]

而真正关心：

\[
R_{\rm exp}(x).
\]

当优化很强时，很容易发生：

\[
\hat R(x)\uparrow
\]

但：

\[
R_{\rm exp}(x)
\not\uparrow.
\]

即 Goodhart's law。

---

# 32. DRO 的基本形式

假设真实分布：

\[
P
\]

未知，仅知道：

\[
P\in\mathcal U.
\]

优化：

\[
\max_x
\min_{Q\in\mathcal U}
\mathbb E_Q[R(x)].
\]

若使用 Wasserstein ambiguity set：

\[
\mathcal U
=
\{
Q:
W(Q,\hat P)\le\epsilon
\}.
\]

那么优化目标是：

> 在一族可能的真实实验规律下都表现较好的 protein。

2024–2026 的 DRO 理论仍非常活跃，包括知识引导 Wasserstein ambiguity sets 和 distributionally robust Bayesian optimization。

---

# 33. Protein-specific DRO：Teacher Ambiguity Set

假设有：

\[
R_1=\text{AF/RF confidence},
\]

\[
R_2=\text{Rosetta},
\]

\[
R_3=\text{MD},
\]

\[
R_4=\text{PLM fitness},
\]

\[
R_5=\text{experimental surrogate}.
\]

普通方法：

\[
R
=
\sum_kw_kR_k.
\]

DRO 可写成：

\[
\max_x
\min_{w\in\mathcal W}
\sum_kw_kR_k(x).
\]

如果一个候选只在某个 predictor 上极好、其他 predictors 全部反对，它不会被过度选择。

---

# 34. 更进一步：实验更新 ambiguity set

Round 1：

\[
\mathcal U_1.
\]

实验回来后：

\[
\mathcal U_2.
\]

如果发现某类设计：

> RF3 经常过高估计，但 MD/实验失败，

则下一轮：

\[
\mathcal U
\]

自动调整。

这与前面定义的：

> teacher-disagreement winner / loser

高度一致。

因此 Route 03 的 heterogeneous teachers 可以获得一个新的数学解释：

> teachers 不是简单 ensemble，而是定义 epistemic ambiguity geometry。

---

# 35. Bayesian Optimization：仍有用，但不应成为主创新

蛋白领域已有大量 BO、latent BO、ML-guided directed evolution。

EVOLVEpro 已经在 *Science* 证明：

- PLM representation；
- few-shot regression；
- iterative experimental active learning；

能够在多个蛋白体系实现大幅功能优化。

因此：

> “PLM embedding + Bayesian/active learning”

已经很难成为方法学 flagship。

但 BO 仍可作为 Route 07 baseline。

---

# 36. Pareto / Multi-objective Optimization：已经进入蛋白领域

2025 年的 **Pareto-optimal sampling for multi-objective protein sequence design** 已系统处理多目标蛋白序列采样。

2026 AAAI 的 MAProt 进一步通过 Pareto negotiation 协调 ProteinMPNN、ESM、SaProt 等 agents。

因此以下并不足够新：

> “同时优化 stability + activity + novelty”。

真正值得做的是：

> **Pareto optimization on learned biological geometry under experimental uncertainty。**

但它更适合作为 Route 07 的扩展。

---

# 37. Bilevel Optimization：理论上非常自然，但单独 novelty 中等

蛋白问题天然具有双层形式：

\[
\max_s
R(s,X^\star(s))
\]

with

\[
X^\star(s)
=
\arg\min_XE(s,X).
\]

又或者：

\[
\max_x
R_{\rm exp}(x;\theta^\star)
\]

其中：

\[
\theta^\star
=
\arg\min_\theta L_{\rm surrogate}.
\]

2025–2026 stochastic/nonconvex bilevel optimization 理论发展迅速，也出现 derivative-free bilevel 方法。

但是 sequence design + structural relaxation 在传统 protein design 中已经具有类似嵌套思想。

因此：

**Bilevel optimization 很适合作为统一分析工具，但不是当前最推荐的 headline。**

---

# 38. 约束优化：ADMM / Proximal 已被蛋白直接采用

ICLR 2026 的 constrained diffusion 已将：

- proximal update；
- ADMM decomposition；
- hard geometry constraint；

直接用于蛋白设计。

因此 Route 07 若使用：

\[
\min R(x)+I_{\mathcal F}(x)
\]

以及 proximal operator：

\[
\operatorname{prox}_{I_{\mathcal F}},
\]

它只能作为 feasibility engine。

不能宣称：

> “首次将严格数学约束加入 protein diffusion。”

---

# 39. 如何把这些数学方向按创新空间分类

| 数学方向 | 蛋白直接先例 | 当前独立创新空间 | 推荐角色 |
|---|---:|---:|---|
| SE(3)/SO(3) manifold | 很多 | 低 | 基础设施 |
| Riemannian Flow Matching | 已有 | 低 | 基础设施 |
| torsion torus | 已有 | 低 | 基础设施 |
| Proximal / ADMM constraints | ICLR 2026 | 低 | Constraint solver |
| Schrödinger Bridge | peptide 已有 | 中低 | Jump prior |
| Latent manifold optimization | 已有 | 中低 | Baseline |
| Pareto optimization | 已有 | 中低 | Multi-objective module |
| Bayesian/active learning | 很成熟 | 低 | Baseline/acquisition |
| Bilevel optimization | 邻近很多 | 中 | Analysis tool |
| Learned functional metric | 少见 | 高 | 核心创新 |
| Process optimal control | 蛋白中不系统 | 高 | 核心创新 |
| Riemannian ZO wet-lab optimization | 未见完整同构 | 很高 | **近期主线** |
| Stratified sequence–structure geometry | 未见完整同构 | 很高 | **理论主线** |
| Hybrid jump–diffusion protein model | 未见完整同构 | 很高 | 长期主线 |
| Wasserstein population optimization | 少见 | 高 | Batch design |
| Protein-specific DRO | 少见 | 高 | Proxy robustness |

---

# 40. 最值得提出的新 Route：Route 07 — Geometric Black-Box Protein Optimization

建议不要把 Route 07 定义成：

> “另一个蛋白 flow model。”

而是：

> **一个把蛋白设计统一为 learned biological geometry 上的 noisy black-box optimization 的方法体系。**

核心形式：

\[
\boxed{
\mathfrak P
=
\text{stratified protein state space}
}
\]

\[
\boxed{
g_\phi
=
\text{learned functional metric}
}
\]

\[
\boxed{
V_\psi
=
\text{process/value model}
}
\]

\[
\boxed{
R_{\rm exp}
=
\text{zeroth-order oracle}
}
\]

最终求：

\[
\max_{x\in\mathfrak P}
R_{\rm exp}(x)
\]

with minimal：

\[
\text{oracle calls}
+
\text{compute}
+
\text{prior deviation}.
\]

---

# 41. Route 07 的统一架构

```text
             Pretrained Protein Generator
                        │
                        ▼
              Learned Protein Geometry
              /                     \
        Strata / jumps          Riemannian metric
              \                     /
                       │
                       ▼
                 Process Value Model
                       │
              ┌────────┼────────┐
              ▼        ▼        ▼
           search    compute   MD/physics
              │        │        │
              └────────┼────────┘
                       ▼
              Tangent Perturbations
                       │
                       ▼
                 Wet-Lab Oracle
                R(x+), R(x-)
                       │
                       ▼
            Robust Riemannian ZO
                       │
                       ▼
            Intrinsic Search Direction
                       │
                 ┌─────┴─────┐
                 ▼           ▼
          update design   update metric/
                         verifier/generator
```

---

# 42. 最值得首先做的 PoC：不要先实现全部 Route 07

第一个工作应极度收敛。

## Hypothesis

\[
\boxed{
\text{Protein fitness improvement is concentrated in a low-dimensional intrinsic design subspace.}
}
\]

如果这个假设不成立，则很多后续 geometry-aware optimization 都没有意义。

---

# 43. PoC-1：公开 DMS Landscape

选择有完整实验 fitness landscape 的蛋白。

比较：

1. random mutation；
2. greedy directed evolution；
3. EVOLVEpro-style regression；
4. standard Bayesian optimization；
5. Euclidean zeroth-order；
6. latent-space zeroth-order；
7. **projected Riemannian zeroth-order**；
8. **verifier-guided projected Riemannian ZO**。

控制：

\[
\#\text{fitness queries}
\]

完全一致。

---

# 44. 最重要的评价指标不是 accuracy

应该画：

\[
BestFitness(N_{\rm query})
\]

而不是只报告 predictor \(R^2\)。

另外：

\[
Regret(N)
=
R^\star-R(x_N).
\]

以及：

\[
SuccessProbability(N).
\]

关键问题：

> 给定 96、192、384 次实验，谁最容易找到 top-1% 或 top-0.1% variant？

---

# 45. PoC-2：结构设计 Oracle

使用 frozen generator：

- FrameFlow；
- ReQFlow；
- RFdiffusion-like model；
- ProteinZen / other all-atom model。

目标函数可选：

- Rosetta energy；
- motif RMSD；
- interface score；
- pocket geometry；
- MD-derived stability proxy。

先不要训练新 generator。

只研究：

\[
\text{optimizer}.
\]

---

# 46. PoC-3：真实 96-well Wet-Lab

如果前两个成立，做真正 experimental gradient experiment。

选择：

- assay 便宜；
- expression 简单；
- 单个标量 readout；
- 可一次测 96–384 variants；

的蛋白体系。

每轮：

\[
48
\]

组 paired tangent perturbations。

三轮：

\[
96\times3=288
\]

variants 就可以比较：

- random；
- EVOLVEpro；
- Riemannian ZO。

---

# 47. 一个可发表的理论问题：Query Complexity 与 Intrinsic Dimension

传统 ZO complexity 通常受 dimension 影响。

我们最想证明的是：

\[
N_{\rm query}
=
\tilde O
\left(
\frac{d_{\rm eff}}{\epsilon^2}
\right)
\]

而不是依赖：

\[
D_{\rm ambient}.
\]

其中：

\[
d_{\rm eff}
\]

是 learned tangent subspace / intrinsic functional dimension。

如果数学上能给出：

- convergence；
- noisy oracle bound；
- manifold curvature dependence；
- projection error；
- decoder/retraction error；

再在蛋白实验中验证：

\[
d_{\rm eff}\ll D,
\]

这会形成非常完整的理论–实验论文。

---

# 48. Heavy-Tailed Experimental Noise 特别值得纳入理论

蛋白实验噪声未必 Gaussian。

例如：

- expression batch effect；
- failed wells；
- detection saturation；
- purification failure；
- outliers。

因此 PRISM-ZO 中：

- median-of-means；
- Huber aggregation；

尤其适合。

可定义：

\[
\hat g_{\rm robust}
=
\operatorname{GeoMedian}
\{
\hat g_1,\ldots,\hat g_K
\}.
\]

并比较普通 mean estimator。

这可能让数学贡献更贴近真实 wet-lab，而不是理想ized Gaussian oracle。

---

# 49. Route 07 与 Route 03–06 的关系

Route 07 不应完全替代前面路线，而是提供数学骨架。

## Route 03 — Heterogeneous Teachers

可提供：

\[
q(u|x)
\]

用于选择重要 tangent directions；

也可定义 DRO ambiguity set。

## Route 04 — Process Verifier

升级为：

\[
V(x,t,C)
\]

value function。

## Route 05 — Adaptive Compute

升级为：

\[
\text{value of computation / optimal stopping}.
\]

## Route 06 — Wet-lab Feedback

升级为：

\[
\text{zeroth-order noisy experimental oracle}.
\]

因此一个更加统一的体系是：

\[
\boxed{
03\rightarrow07\rightarrow04/05\rightarrow06
}
\]

而不是四五个互相独立模型。

---

# 50. 数学上最强的长期版本

完整状态空间：

\[
x=(s,X).
\]

其中：

\[
s
\]

离散，

\[
X
\]

连续。

定义 hybrid generator：

\[
dX_t
=
b_\theta(s_t,X_t,t)dt
+
\sigma dW_t,
\]

同时：

\[
s_t
\rightarrow
s'_t
\]

按：

\[
q_\theta(s'|s,X,t)
\]

跳跃。

局部 metric：

\[
g_\phi(s,X,c).
\]

value：

\[
V_\psi(s,X,t,C).
\]

实验只提供：

\[
R_{\rm exp}(s,X)+\epsilon.
\]

最终优化：

\[
\sup_\pi
\mathbb E
\left[
R_{\rm exp}(X_T,s_T)
-
\lambda C_{\rm compute}
-
\gamma C_{\rm experiment}
-
\eta C_{\rm control}
\right].
\]

这是一个：

> **partially observed, hybrid, geometrically constrained, stochastic optimal control / black-box optimization problem。**

从数学角度已经远比“训练一个 protein diffusion model”丰富。

---

# 51. 哪些数学系方向最适合合作

如果找合作者，我会优先找以下方向。

### 第一类：Riemannian Optimization / Differential Geometry

关键词：

- optimization on manifolds；
- Riemannian zeroth-order；
- quotient/product manifolds；
- retractions；
- geodesics；
- curvature；
- information geometry。

### 第二类：Stochastic Optimization

关键词：

- zeroth-order；
- derivative-free；
- stochastic approximation；
- heavy-tailed oracle；
- sample complexity；
- nonconvex optimization。

### 第三类：Optimal Transport / Gradient Flows

关键词：

- Wasserstein gradient flow；
- Schrödinger bridge；
- dynamic OT；
- JKO scheme；
- particle optimization。

### 第四类：Stochastic Control

关键词：

- HJB；
- optimal stopping；
- stochastic control；
- value of information；
- risk-sensitive control。

### 第五类：Robust Optimization

关键词：

- Wasserstein DRO；
- distributional ambiguity；
- CVaR；
- robust Bayesian optimization。

---

# 52. 论文潜力判断

## A. 纯数学/算法 PoC

如果完成：

> Riemannian ZO + protein benchmarks + theory

且理论足够干净：

**ICML / ICLR / NeurIPS：高潜力。**

---

## B. Learned Functional Metric

如果证明：

\[
G_\phi
\]

比固定 SE(3) metric 显著提高：

- optimization query efficiency；
- functional geometry；
- OOD generalization；

则：

**ICML / ICLR / Nature Machine Intelligence：较高潜力。**

---

## C. Wet-Lab Riemannian ZO

如果多种蛋白体系证明：

\[
\text{same experimental budget}
\Rightarrow
\text{higher fitness gains},
\]

则：

**Nature Methods：很有潜力。**

---

## D. Nature / Science 级别

真正有主刊潜力的不是：

> “我们提出 Riemannian zero-order optimizer。”

而是证明一个新的领域级结论，例如：

\[
\boxed{
\text{functional protein landscapes possess low-dimensional,
transferable intrinsic design directions}
}
\]

并且利用这一发现：

- 多个 protein families；
- multiple functions；
- very low experimental budgets；
- prospective wet-lab；

显著优于现有 active learning / directed evolution。

这才可能将算法论文提升为：

> “发现蛋白可工程化空间的一个基本结构”。

---

# 53. 推荐研究优先级

| 排名 | 方向 | 新颖度 | 可行性 | 数学深度 | 湿实验价值 | 综合 |
|---:|---|---:|---:|---:|---:|---:|
| 1 | Projected Robust Riemannian ZO | 4.5/5 | 4/5 | 4.5/5 | 5/5 | **最高** |
| 2 | Function-Aware Learned Metric | 4.5/5 | 3.5/5 | 4.5/5 | 4/5 | **很高** |
| 3 | Process Value / Optimal Control | 4/5 | 4/5 | 4.5/5 | 4/5 | **很高** |
| 4 | Stratified Hybrid Protein Space | 5/5 | 2/5 | 5/5 | 3/5 | 高风险高回报 |
| 5 | Wasserstein Population Optimization | 4/5 | 3.5/5 | 4/5 | 4/5 | 高 |
| 6 | Protein-specific DRO | 4/5 | 4/5 | 3.5/5 | 4.5/5 | 高 |
| 7 | Bilevel Protein Optimization | 3/5 | 3/5 | 4/5 | 3/5 | 中 |
| 8 | Schrödinger Bridge | 2.5/5 | 3/5 | 4/5 | 3/5 | 中 |
| 9 | Generic Pareto/BO | 2/5 | 5/5 | 2.5/5 | 4/5 | 工具型 |

---

# 54. 最建议现在立项的题目

## 题目方向 A

**Intrinsic-Dimension-Aware Riemannian Zeroth-Order Optimization for Experimental Protein Engineering**

核心 claim：

> Experimental protein optimization can be made query-efficient by estimating fitness ascent directions in a low-dimensional tangent subspace of a learned protein manifold.

---

## 题目方向 B

**Learning Functional Geometry for Protein Design**

核心 claim：

> The appropriate geometry for protein design is not purely structural; distances should reflect functional sensitivity and uncertainty.

---

## 题目方向 C

**Protein Process Intelligence as Stochastic Optimal Control**

核心 claim：

> Guidance, test-time search, adaptive depth, atomistic refinement and optional MD are all instances of allocating control/computation according to future expected experimental value.

---

## 题目方向 D

**Hybrid Jump–Diffusion on Stratified Sequence–Structure Spaces**

核心 claim：

> Sequence mutations and conformational changes are discrete and continuous components of a single stochastic process on a stratified biological state space.

这是最数学化但风险最高的一篇。

---

# 55. 一个更具体的最小可行算法：PRZO-Protein

可以暂时命名：

> **PRZO-Protein — Projected Riemannian Zeroth-Order Protein Optimization**

### 输入

- pretrained encoder/generator \(G_\theta\)；
- initial protein \(x_0\)；
- experimental/simulator oracle \(R\)；
- budget \(B\)。

### 每轮

1. 编码：
   \[
   z_k=E(x_k)
   \]

2. 构造局部 tangent basis：
   \[
   U_k=[u_1,\ldots,u_m]
   \]

3. 根据 uncertainty/verifier 进行方向加权。

4. 生成 paired perturbations：
   \[
   z_i^\pm
   =
   \operatorname{Retr}_{z_k}(\pm\mu u_i)
   \]

5. Decode：
   \[
   x_i^\pm=G(z_i^\pm)
   \]

6. 测试：
   \[
   y_i^\pm=R(x_i^\pm)
   \]

7. robust gradient estimation：
   \[
   \hat g_k
   =
   \operatorname{RobustAgg}
   \left[
   \frac{y_i^+-y_i^-}{2\mu}u_i
   \right]
   \]

8. 更新：
   \[
   z_{k+1}
   =
   \operatorname{Retr}_{z_k}(\eta \hat g_k)
   \]

9. 重新估计 local geometry。

---

# 56. 必须做的 Ablation

必须区分究竟什么有效：

### Geometry

- Euclidean；
- fixed Riemannian；
- learned metric。

### Direction

- isotropic random；
- low-rank PCA；
- verifier-guided；
- DMS-informed。

### Estimator

- one-point；
- two-point；
- median-of-means；
- Huber。

### Search space

- raw sequence；
- PLM latent；
- sequence–structure joint latent。

### Oracle

- clean simulator；
- Gaussian noise；
- heavy-tailed noise；
- real wet-lab。

---

# 57. 最关键的失败风险

## 57.1 Learned latent space 未必真是 smooth manifold

decoder 可能产生 discontinuity。

需要测：

\[
\|z-z'\|
\]

和：

\[
d_{\rm protein}(G(z),G(z'))
\]

是否局部平滑。

---

## 57.2 Sequence 离散化破坏 finite difference

\[
z+\mu u
\]

与：

\[
z-\mu u
\]

可能 decode 成几乎相同或巨大差异的 sequences。

需要：

- temperature-controlled decoding；
- structured mutation decoder；
- categorical geometric relaxation。

---

## 57.3 高功能 landscape 可能极其 rugged

局部 ZO 可能陷入 local optimum。

因此需要：

- multiple starts；
- trust region；
- population search；
- occasional jumps。

---

## 57.4 Experimental noise 很大

因此 robust estimator 是必要组件，而不是装饰。

---

## 57.5 结构 prior 不等于功能 geometry

这也是 learned functional metric 的研究理由。

---

# 58. 结论

截至 2026 年，蛋白质 AI 已经广泛吸收：

- Riemannian geometry；
- SE(3) flow；
- torsional flow；
- constrained proximal sampling；
- Schrödinger bridges；
- Bayesian optimization；
- Pareto optimization；
- active learning。

因此，“把某个经典数学优化工具搬到蛋白领域”已经越来越难形成真正高水平的创新。

更有价值的方向是重新定义问题本身：

\[
\boxed{
\text{Protein design is not merely generation;}
}
\]

\[
\boxed{
\text{it is noisy black-box optimization on a learned,
mixed discrete–continuous biological geometry.}
}
\]

在这个视角下，最值得优先研究的是：

\[
\boxed{
\text{Projected Robust Riemannian Zeroth-Order Optimization}
}
\]

因为它第一次把几个蛋白工程中的真实约束同时对齐：

- 高维但可能低内禀维度；
- 序列/结构必须留在合理蛋白区域；
- 实验没有梯度；
- 实验次数昂贵；
- 实验噪声可能 heavy-tailed；
- 每轮实验天然是 batch；
- 生成模型可以提供可行域与局部几何。

长期则进一步发展为：

\[
\boxed{
\text{Stratified Protein Geometry}
+
\text{Learned Functional Metric}
+
\text{Optimal-Control Process Intelligence}
+
\text{Experimental Zeroth-Order Learning}
}
\]

若最终能够证明：

> 不同蛋白的实验功能优化可以由远低于原始序列–结构维数的低维 tangent directions 高效驱动，

那么这项工作的价值将不仅是“又一个更好的优化器”，而可能揭示蛋白质工程空间本身的一条基础结构规律。这是 Route 07 最值得追求的科学问题。

---

# 参考文献

## A. 蛋白设计与优化综述

1. Albanese KI, Barbe S, Tagami S, et al. **Computational protein design.** *Nature Reviews Methods Primers*. 2025. https://doi.org/10.1038/s43586-025-00383-1

2. Koh HY, Zheng Y, Yang M, et al. **AI-driven protein design.** *Nature Reviews Bioengineering*. 2025. https://doi.org/10.1038/s44222-025-00349-8

3. Zhu Y, Kong Z, Wu J, et al. **Generative AI for controllable protein sequence design: A survey.** *npj Drug Discovery*. 2026. https://doi.org/10.1038/s44386-026-00054-5

4. **Flow matching meets biology and life science: a survey.** *npj Artificial Intelligence*. 2026. https://doi.org/10.1038/s44387-025-00066-y

---

## B. 蛋白几何、流形与约束生成

5. Yue A, Wang Z, Xu H. **ReQFlow: Rectified Quaternion Flow for Efficient and High-Quality Protein Backbone Generation.** *ICML*. 2025. https://proceedings.mlr.press/v267/yue25c.html

6. Lee JS, Kim PM. **FlowPacker: protein side-chain packing with torsional flow matching.** *Bioinformatics*. 2025;41:btaf010. https://doi.org/10.1093/bioinformatics/btaf010

7. Zaghen O, Eijkelboom F, Pouplin A, et al. **Riemannian Variational Flow Matching for Material and Protein Design.** *ICLR*. 2026. https://proceedings.iclr.cc/paper_files/paper/2026/hash/39c5871aa13be86ab978cba7069cbcec-Abstract-Conference.html

8. Christopher JK, Seamann A, Cui J, Khare S, Fioretto F. **Constrained Diffusion for Protein Design with Hard Structural Constraints.** *ICLR*. 2026. https://iclr.cc/virtual/2026/poster/10007753

9. Winkler L, Leaver-Fay A, Kleinhenz J, Kessel P. **Diffeomorphic Optimization.** arXiv:2607.00947. 2026. https://arxiv.org/abs/2607.00947

10. Viliuga V, et al. **Flexibility-conditioned protein structure design with flow matching.** *ICML*. 2025. https://proceedings.mlr.press/v267/viliuga25a.html

---

## C. Stratified Geometry 与 Hybrid Processes

11. Martinez R, Tang R, Lin L. **A Deep Generative Approach to Stratified Learning.** arXiv:2604.10650. 2026. https://arxiv.org/abs/2604.10650

12. Jutras-Dubé P, Pynadath P, Lu J, Gao Y, Zhang R. **Sticky Jump Diffusions: A Unifying View of Masked, Continuous, and Hybrid Diffusion.** arXiv:2607.10951. 2026. https://arxiv.org/abs/2607.10951

13. Baule A. **Generative modelling with jump-diffusions.** arXiv:2503.06558. 2025. https://arxiv.org/abs/2503.06558

14. Goel S, Chatterjee P. **Minimal-Action Discrete Schrödinger Bridge Matching for Peptide Sequence Design.** arXiv:2601.22408. 2026. https://arxiv.org/abs/2601.22408

---

## D. Riemannian Zeroth-Order Optimization

15. Ma S, Huang H. **Riemannian Zeroth-Order Gradient Estimation with Structure-Preserving Metrics for Geodesically Incomplete Manifolds.** *ICLR*. 2026. https://proceedings.iclr.cc/paper_files/paper/2026/hash/76227351e1f1bf6dfc6daa00f2d939b9-Abstract-Conference.html

16. Ma Y, Li C, Zhang S. **Projection-robust zeroth-order optimization on manifolds under heavy-tailed oracle noise.** *Journal of King Saud University Computer and Information Sciences*. 2026;38:805. https://doi.org/10.1007/s44443-026-01272-7

17. Ma Y, Li C, Wang Z, Li Q. **Zeroth-Order Riemannian Adaptive Regularized Proximal Quasi-Newton Optimization Method.** *Axioms*. 2026;15(3):203.

---

## E. Learned Metrics 与 Geometry-Aware Generative Modeling

18. Kapuśniak K, Potaptchik P, Reu T, et al. **Metric Flow Matching for Smooth Interpolations on the Data Manifold.** arXiv:2405.14780. 2024. https://arxiv.org/abs/2405.14780

19. Bamberger J, Jones I, Duncan D, Bronstein M, Vandergheynst P, Gosztolai A. **Carré du champ flow matching: better quality-generalisation tradeoff in generative models.** *ICLR*. 2026. https://proceedings.iclr.cc/paper_files/paper/2026/hash/dbc9f9d486bd1714896111b0fcd78cd1-Abstract-Conference.html

20. Baheri A. **Geometry-Grounded Flow Matching on Compact Manifolds.** *PMLR GRaM*. 2026;326:32–44. https://proceedings.mlr.press/v326/baheri26a.html

---

## F. Stochastic Optimal Control

21. Domingo-Enrich C, Drozdzal M, Karrer B, Chen RTQ. **Adjoint Matching: Fine-Tuning Flow and Diffusion Generative Models with Memoryless Stochastic Optimal Control.** *ICLR*. 2025. https://proceedings.iclr.cc/paper_files/paper/2025/hash/852f50969a9e523ec41d26f2f68bd456-Abstract-Conference.html

22. Azangulov I, Potaptchik P, Li Q, et al. **Adaptive Diffusion Guidance via Stochastic Optimal Control.** 2025/2026. https://arxiv.org/abs/2505.19367

---

## G. Wasserstein Gradient Flows 与 Distribution Optimization

23. Han J, Li P, Guo Q, Xu R, Ermon S, Candès EJ. **One-Step Generative Modeling via Wasserstein Gradient Flows.** arXiv:2605.11755. 2026. https://arxiv.org/abs/2605.11755

24. Gamage T, Gu H, Zhang Z, Chen Z, Katsoulakis M, Rey-Bellet L. **Fine-Tuning Generative Models for Extreme Events via CVaR-Penalized Wasserstein Gradient Flows.** arXiv:2608.11544. 2026.

25. Nguyen DH, Sakurai T, Mamitsuka H. **Wasserstein Gradient Flow over Variational Parameter Space for Variational Inference.** *AISTATS*. 2025. https://proceedings.mlr.press/v258/nguyen25d.html

---

## H. Distributionally Robust Optimization

26. Kuhn D, Shafiee S, Wiesemann W. **Distributionally Robust Optimization.** *Acta Numerica*. 2025 / arXiv:2411.02549. https://arxiv.org/abs/2411.02549

27. Wang Z, Wang Z, Liu M, Si N. **Knowledge-Guided Wasserstein Distributionally Robust Optimization.** *ICML*. 2025. https://proceedings.mlr.press/v267/wang25df.html

28. Micheli F, Balta EC, Tsiamis A, Lygeros J. **Wasserstein Distributionally Robust Bayesian Optimization with Continuous Context.** *AISTATS*. 2025. https://proceedings.mlr.press/v258/micheli25a.html

---

## I. Protein Active Learning、Pareto 与实验优化

29. Jiang K, et al. **Rapid in silico directed evolution by a protein language model with EVOLVEpro.** *Science*. 2025. https://doi.org/10.1126/science.adr6006

30. Luo J, Ding K, Luo Y. **Pareto-optimal sampling for multi-objective protein sequence design.** *iScience*. 2025;28:112119. https://doi.org/10.1016/j.isci.2025.112119

31. Zhu M, Rao J, Chen X, Yuan Q, Yang Y. **Advancing Protein Design via Multi-Agent Reinforcement Learning with Pareto-Based Collaborative Optimization.** *AAAI*. 2026. https://doi.org/10.1609/aaai.v40i2.37142

32. Cho Y, Dauparas J, Tsuboyama K, et al. **Stable de novo protein design via joint conformational landscape and sequence optimization.** *Nature Communications*. 2026;17:8. https://doi.org/10.1038/s41467-025-66526-w

---

## J. Bilevel / Derivative-Free Optimization

33. Staudigl M, Weissmann S, van Leeuwen T. **Derivative-free stochastic bilevel optimization for inverse problems.** *Computational Optimization and Applications*. 2026;93:967–1020. https://doi.org/10.1007/s10589-025-00745-1

34. Chen L, Ma Y, Zhang J. **Near-Optimal Nonconvex-Strongly-Convex Bilevel Optimization with Fully First-Order Oracles.** *JMLR*. 2025;26(109):1–56. https://www.jmlr.org/papers/v26/23-1104.html

35. Giovannelli T, Kent GD, Vicente LN. **Inexact bilevel stochastic gradient methods for constrained and unconstrained lower-level problems.** *Journal of Global Optimization*. 2025;92:569–614. https://doi.org/10.1007/s10898-025-01502-8

---

## 文献边界说明

本文的“尚未发现直接同构蛋白工作”指：在截至 **2026-08-30** 的本轮检索中，没有检索到将对应数学 formulation 完整作为 full-protein design 核心方法并系统验证的公开工作。该判断不等价于专利意义上的 novelty opinion，也不保证不存在尚未被数据库索引的预印本、会议投稿或内部研究。

若将 Route 07 正式作为论文项目，应在定稿前分别对以下关键词执行专项 prior-art review：

- `"Riemannian zeroth-order" protein`
- `"derivative-free manifold" protein engineering`
- `"stratified space" protein generation`
- `"jump diffusion" protein sequence structure`
- `"learned Riemannian metric" protein`
- `"optimal control" protein diffusion design`
- `"distributionally robust" protein design`
- `"intrinsic dimension" protein fitness landscape`

并同步检索 Google Scholar、Semantic Scholar、arXiv、bioRxiv、OpenReview、PubMed 与专利数据库。
