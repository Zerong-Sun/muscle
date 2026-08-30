# Route 07 PRD — Geometric Black-Box Protein Optimization

版本：v1.0｜优先级：P1｜首批创新 PoC

## 1. 核心假设

虽然蛋白质序列空间极高维，但一个已具基本功能的 parent 周围，高价值功能变化可能集中在预训练表示流形的低维切空间。真实 assay 不可微，但用正负配对变体的差分可以估计 Riemannian zeroth-order 方向，并在局部 trust region 中稳健更新。

本路线简称 PRZO-Protein。其创新边界不是泛化“流形优化”，而是：

- 物理/序列约束下可解码的 tangent perturbation；
- 与 96-well 实验天然匹配的 antithetic paired directions；
- assay noise、构建失败和不等方差下的 robust estimator；
- 用实验检验功能子空间低内在维，而非事先假定。

## 2. 数学对象

给 parent 表示 `z`、切方向 `u_i` 和半径 `δ`，构造 `x_i+ = Decode(Retr_z(+δu_i))` 与 `x_i-`，估计：

`g = (1/m) Σ_i ((y_i+ - y_i-) / 2δ) · u_i`

再按局部 metric、sequence/structure constraints 和 trust radius 投影更新。metric 可来自 encoder Jacobian、局部 Fisher 或结构敏感度，但必须和 Euclidean latent baseline 对照。

## 3. 三阶段实验

### A. DMS 回放

- 选择 5–10 个具有单/双/多突变测量的 DMS；
- 模拟仅观察 24/48/96 个点；
- 测试估计方向与真实局部 improvement 的一致性；
- 估计有效维度与半径敏感性。

### B. 计算 oracle 前瞻

- parent 周围产生 48 对扰动；
- 用独立 structure/property oracle 盲评；
- 与 random、BO、CMA-ES、evolutionary search、surrogate gradient matched queries。

### C. 湿实验

- 首题选酶活、稳定性或表达；
- 每轮 96 wells = 48 paired directions；
- 3–5 轮 trust-region update；
- 留出 10–20% 随机/规则对照和重复孔。

## 4. 模型与数据

不预训练大模型。复用 protein encoder/generator；训练轻量 local decoder、feasibility projector、noise model。需 parent structure/sequence、assay、构建可行性和至少少量 local variant 数据。

必须验证 perturbation 后的 sequence identity、结构合理性、突变数分布和 decode success；不可让 decoder 先筛掉负向样本导致估计偏差。

## 5. 指标与阶段门

Primary：best-found assay/query、simple/cumulative regret、达到固定提升所需实验数、direction stability。  
Mechanistic：effective dimension、gradient cosine、paired variance reduction、trust-region acceptance。  
Guardrail：diversity、decode/build failure、结构/开发性、parent distance。

Go：至少 3 个 DMS task 上 matched-query 优于强 BO/进化基线；计算前瞻同方向；96-well 一轮可稳定估计方向。  
No-Go：metric 无增益、方向跨 replicate 不稳定、decode selection bias 无法校正、有效维接近全空间。

## 6. 资源

0.5k–5k H100 等效 GPU-hours；1–8 GPU；3–5 人；6–10 周 DMS/计算 PoC，3–6 月含三轮湿实验。V100 足够承担此路线绝大部分 AI 工作。

## 7. 参考

- [Riemannian zeroth-order optimization, ICLR 2026](https://proceedings.iclr.cc/paper_files/paper/2026/hash/76227351e1f1bf6dfc6daa00f2d939b9-Abstract-Conference.html)
- [Diffeomorphic Optimization for Protein Design](https://arxiv.org/abs/2607.00947)
- [EVOLVEpro](https://doi.org/10.1126/science.adr6006)
- [Teacher/Baseline 注册表](../../prd/08-Teacher模型与Baseline注册表.md)
- [当前路线图](../../prd/09-Route03至10创新项目路线图.md)
