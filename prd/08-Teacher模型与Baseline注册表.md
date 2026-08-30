# Route 03–10 Teacher 模型、Baseline 与独立裁判注册表

版本：v1.0  
日期：2026-08-30  
范围：当前项目仅 Route 03–10；Route 00–02 不立项、不训练

## 0. 结论先行

本项目不需要先训练 Route 00/01/02，也不需要做一个“全能 teacher”。推荐采用按监督类型分工、相互独立的 teacher pool：

| 角色 | 首选 | 备选/对照 | 不应兼任 |
|---|---|---|---|
| Binder/complex trajectory teacher | Proteina-Complexa | BoltzGen、RFD3 | 唯一最终裁判 |
| All-atom/motif trajectory teacher | RFD3、La-Proteina | Protpardelle-1c | 唯一结构 verifier |
| Sequence/inverse-folding teacher | LigandMPNN/ProteinMPNN | DPLM、BoltzGen IF | 最终功能真值 |
| Sequence–structure multimodal teacher | DPLM-2/2-Bit | ESM3-open（仅非商业） | 全原子几何真值 |
| Structure/complex label teacher | RF3、Boltz-2 | Protenix-v2 | 同时做 holdout judge |
| 独立 holdout judge | Protenix-v2 + Chai-1 | OpenFold3-preview2 | 训练蒸馏 teacher |
| Dynamics/ensemble teacher | BioEmu-v1.2 | BioEmu-v1.1、真实 MD | 蛋白—配体/多链真值 |
| 实验 surrogate baseline | ProteinNPT/PRAXIS-style、SaProt/DPLM embeddings | ESM2/ESM3 | 湿实验替代品 |

推荐第一阶段实际安装 10 个模型/家族：

1. Proteina-Complexa；
2. RFD3；
3. BoltzGen；
4. La-Proteina；
5. Protpardelle-1c；
6. DPLM-2 650M + DPLM 650M；
7. LigandMPNN/ProteinMPNN；
8. Protenix-v2；
9. Chai-1 与 Boltz-2 中至少一个；
10. BioEmu-v1.2。

若资源有限，最小六件套是：**Complexa + RFD3 + DPLM-2 650M + LigandMPNN + Protenix-v2 + BioEmu-v1.2**。

## 1. 概念边界

### Teacher

其输出会进入 student loss、process-value label、representation alignment 或训练数据选择。必须确认 checkpoint/output 许可允许训练衍生模型。

### Baseline

只用于 matched-budget 对比。baseline 需要官方 checkpoint/config，但输出不必进入训练。一个强 baseline 可以同时是 teacher，实验报告中必须拆开。

### Independent judge

只在冻结 benchmark 或最终 top-k 上评估，不参与 teacher weighting、candidate selection、reward shaping 和阈值调参。否则会形成 oracle circularity。

### Experimental/physical oracle

实验和收敛审计后的物理计算具有更高证据等级，但仍有 protocol、batch、force-field 和 sampling bias，不称为绝对 ground truth。

## 2. A 级：建议立即采用的生成 teacher

### 2.1 Proteina-Complexa

官方：[代码与文档](https://github.com/NVIDIA-BioNeMo/Proteina-Complexa)｜[项目页](https://research.nvidia.com/labs/genair/proteina-complexa/)｜[ICLR 2026](https://openreview.net/forum?id=qmCpJtFZra)

- **能力：** joint sequence/backbone/side-chain complex generation；protein binder、ligand binder、AME/motif；best-of-N、beam、MCTS、Feynman–Kac 等 test-time search。
- **开放状态：** 2026 年已公开代码、训练说明及三组 checkpoint；`complexa download` 从 NGC 获取。
- **许可证：** code Apache-2.0；weights 为 NVIDIA Open Model License，可商用、可创建 derivative model，但须遵守 attribution、Trustworthy AI 与第三方组件条款。
- **可导出监督：** flow/latent state、search tree/trajectory、AF2/RF3/force-field rewards、终局结构和序列。是 Route 04 最合适的主 teacher。
- **计算：** 单个 generation/evaluation job 用 1 GPU，通过 job 并行扩展；正式搜索建议 A100/H100 80GB 起步。官方报告在 100-GPU 规模搜索上优化缓存后端到端提速约 5×，说明它更适合作为离线 trajectory factory，而非每 step 在线 teacher。
- **注意：** 官方 pipeline 内部已用 AF2/RF3 reward，不能再只用 RF3 作为最终裁判；必须用 Protenix-v2/Chai-1/实验 holdout。

**用途：** Route 03 binder ability、Route 04 process/search、Route 05 dense all-atom teacher。  
**Baseline：** Complexa base sampling、best-of-N、beam、MCTS、FK steering。

### 2.2 RFdiffusion3（RFD3）

官方：[RosettaCommons Foundry](https://github.com/RosettaCommons/foundry)｜[RFD3 文档](https://github.com/RosettaCommons/foundry/blob/production/models/rfd3/README.md)｜[论文](https://doi.org/10.1101/2025.09.18.676967)

- **能力：** 复杂约束下的 all-atom biomolecular interaction design；可输出 diffusion trajectory；支持 classifier-free guidance 和原子级条件。
- **开放状态：** Foundry 提供训练、推理代码和 checkpoint installer；`dump_trajectories=True` 可直接得到 Route 03/04 监督。
- **许可证：** Foundry 仓库标注 BSD-3-Clause；正式蒸馏前仍应把下载 checkpoint 随附条款与 commit hash 存档，不能只依赖 GitHub 页面总许可证。
- **计算：** 官方安装文档给出的 checkpoint 约 3 GB，实用工作负载建议约 3 GB 以上显存；这是最低门槛，不代表长链/大 batch 的正式吞吐。V100 可跑，H100 主要提高 trajectory 产量。
- **优势：** 条件表达丰富、trajectory 易取、与 Foundry 的 RF3/MPNN I/O 对齐。
- **风险：** 与 RF3、ProteinMPNN 同一生态，误差相关性高；三者组合不能称为三个独立证据源。

**用途：** Route 03 几何 teacher、Route 04 第二 generator 泛化、Route 05 all-atom/condition label。  
**Baseline：** RFD3 默认 sampler、固定 step、CFG/no-CFG。

### 2.3 BoltzGen

官方：[代码与权重](https://github.com/HannesStark/boltzgen)｜[论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12697729/)

- **能力：** protein、peptide、nanobody、antibody 对 protein/small-molecule 等多类型 binder design；设计、inverse folding、folding、affinity、filtering 为一体。
- **开放状态：** training/inference code、weights、designs 均已发布；截至核查最新 release 为 v0.3.2（2026-05-01）。
- **许可证：** MIT，论文明确训练代码、推理代码和模型权重均开放。
- **监督：** generation outputs、inverse-fold logits、folding/affinity scores、pipeline rejection reason；可修改源码导出 diffusion states。
- **计算：** 首次下载约 6 GB artifacts；官方建议真实项目生成 10k–60k intermediate designs，A100 是参考硬件。analysis 步骤建议约 64 GB host RAM；用 job array 并行单 GPU 工作负载。
- **风险：** 它的 pipeline 内部 scorer 与生成训练相关；最终实验候选不能只按 BoltzGen 自身 affinity/ranking 选。

**用途：** Route 03 异构 binder teacher、Route 06 可用生成器、Route 04 跨 generator 验证。  
**Baseline：** BoltzGen 官方全 pipeline，matched `num_designs` 和最终 budget。

### 2.4 La-Proteina

官方：[代码与 checkpoint](https://github.com/NVIDIA-BioNeMo/la-proteina)｜[论文](https://arxiv.org/abs/2507.09466)

- **能力：** partially latent flow matching，联合生成 sequence 与完整原子结构；支持 50–800 aa、unconditional 和 all-atom motif scaffolding。
- **开放状态：** LD1–LD4 与 autoencoder checkpoints 已发布。
- **许可证：** code Apache-2.0；weights NVIDIA Open Model License；其他材料 CC-BY-4.0。
- **监督：** latent flow velocity、autoencoder latent、sequence/all-atom endpoint；适合 Route 03 trajectory 和 Route 05 coarse/fine bridge。
- **计算：** 长链和 triangular-update variant 建议 A100/H100 80GB；实际以 100/300/600/800 aa 四档 pilot 记录 samples/s 和峰值显存。
- **风险：** 与 Complexa 同一模型谱系，不能把二者 agreement 当独立验证。

**用途：** Route 03/05 teacher，Route 10 joint dynamics baseline。  
**Baseline：** LD2 all-atom unconditional、LD4 motif。

### 2.5 Protpardelle-1c

官方：[代码与权重](https://github.com/ProteinDesignLab/protpardelle-1c)｜[预印本](https://www.biorxiv.org/content/10.1101/2025.08.18.670959v1)

- **能力：** unconditional、partial diffusion、motif、multichain/hotspot、all-atom refinement；多组专用 checkpoint。
- **开放状态：** 代码、训练入口和 Zenodo 权重完整；MIT repository license。
- **规模/速度：** 代表模型约 22M 参数；论文摘要报告 A100-80GB 约 40 分钟采样 3,000 个 MotifBench backbones，约为旧 RFdiffusion 对照的数量级加速。
- **价值：** 极适合当“小而强”的 matched-compute baseline、Route 04 rollout generator 和 Route 05 sparse/local teacher；不能因为小就只当弱基线。
- **注意：** 不同 checkpoint 任务不同，必须固定 `cc58/cc83/cc91/...`，不可混报。

## 3. A 级：序列、表示与联合模态 teacher

### 3.1 DPLM / DPLM-2 / DPLM-2-Bit

官方：[ByteDance DPLM](https://github.com/bytedance/dplm)｜[DPLM-2](https://arxiv.org/abs/2410.13782)

- **能力：** DPLM 做 sequence generation/representation；DPLM-2 联合 sequence–structure token，支持 co-generation、folding、inverse folding、motif；Bit 版本改善 structure-token 建模。
- **规模：** 150M、650M、3B；第一阶段固定 650M，3B 只作 scaling check。
- **许可证：** Apache-2.0；官方提供 pretraining/inference 和 checkpoints。
- **监督：** amino-acid logits、structure-token logits、denoising states、joint embeddings；适合 Route 03 competence、Route 07 tangent representation、Route 10 discrete baseline。
- **官方训练参考：** DPLM-2 650M 用 8 GPU、每卡 8,192 tokens，总约 64k tokens/batch，100k steps；这是复现参考，不代表本项目需要从头预训练。
- **计算建议：** 650M inference/embedding 用 24–48GB 卡；长序列/trajectory batch 建议 40–80GB。V100 32GB 可做小 batch，但吞吐基线需单独测。

### 3.2 LigandMPNN / ProteinMPNN

官方：[Foundry 统一实现](https://github.com/RosettaCommons/foundry)｜[LigandMPNN](https://github.com/dauparas/LigandMPNN)｜[ProteinMPNN 论文](https://www.science.org/doi/10.1126/science.add2187)

- **能力：** structure-conditioned sequence，LigandMPNN 显式利用 ligand/atomic context。
- **优点：** 小、快、logits 可直接蒸馏，是所有 all-atom generator 的必要 sequence baseline。
- **监督：** residue logits、entropy、固定/可设计 residue mask、ligand-context sensitivity。
- **风险：** sequence recovery 不等于实验功能；不得用 MPNN likelihood 作为唯一 success label。

首选 LigandMPNN 用于 enzyme/ligand/interface，ProteinMPNN 用于纯 backbone；每个 backbone 至少采 8–32 sequences 以估计 conditional entropy。

### 3.3 SaProt 650M

官方：[代码与权重](https://github.com/westlake-repl/Saprot)

- **能力：** amino acid + Foldseek 3Di structure alphabet 的 structure-aware PLM；ProteinGym zero-shot mutation baseline。
- **许可证：** repository MIT；使用 checkpoint 前保存对应 Hugging Face model card/license snapshot。
- **用途：** Route 06/07 的低成本 fitness/representation teacher，Route 09 observational encoder。
- **限制：** 依赖预测结构/3Di，误差会回流；不用于 all-atom 几何监督。

### 3.4 ESM3-open 1.4B

官方：[EvolutionaryScale ESM](https://github.com/evolutionaryscale/esm)｜[许可](https://www.evolutionaryscale.ai/policies/cambrian-non-commercial-license-agreement)

- **能力：** sequence、structure、function token 的 1.4B multimodal model。
- **许可证：** open checkpoint 为 Cambrian Non-Commercial；商业或潜在商业项目不能默认使用。
- **定位：** 仅作为学术 ablation/representation teacher；主线用 DPLM-2 + SaProt，避免项目被非商业条款锁住。
- **不能做：** 未经单独授权的商用、商业数据服务或商业 derivative model。

## 4. A 级：结构预测 teacher 与独立 judge

### 4.1 Protenix-v2 — 推荐主 holdout judge

官方：[代码、权重与文档](https://github.com/bytedance/Protenix)｜[v2 报告](https://www.biorxiv.org/content/10.64898/2026.04.10.717613v1)

- **版本：** v2 于 2026-04-08 发布，约 464M 参数；同时保留 v1 368M 和 Mini 系列。
- **能力：** protein、complex、antibody–antigen、ligand、DNA/RNA；MSA/template；confidence/structure outputs。
- **许可证：** code + model parameters Apache-2.0，可研究与商用。
- **定位：** 作为 Complexa/RFD3/RF3/Boltz 训练体系之外的主 holdout；最终报告固定 training cutoff 版本，不能用 2025-updated checkpoint 去评估含同时间结构而不做泄漏分析。
- **计算：** pair representation 对 token 数非常敏感；短 monomer 可用 24–48GB，复杂体系建议 80GB。正式预算按 200/500/1,000 tokens 实测。

### 4.2 Chai-1 — 第二独立 holdout

官方：[代码与权重](https://github.com/chaidiscovery/chai-lab)

- **许可证：** code 和 weights Apache-2.0，可研究与商用。
- **硬件：** 需要 CUDA + BF16；官方推荐 A100/H100-80GB 或 L40S-48GB，小 complex 可用 A10/A30/RTX 4090；单次 inference 仅单 GPU，可多进程横向并行。
- **能力：** protein、ligand、DNA/RNA、restraints/covalent bonds。
- **注意：** 2026-08 有用户报告相同 seed 仍可能因 CUDA kernel 非确定性产生结构差异；本项目应固定 GPU/software 并重复 2–3 次，而非假定 bitwise reproducible。

### 4.3 Boltz-2 — affinity/structure teacher，但需独立校准

官方：[代码与权重](https://github.com/jwohlwend/boltz)

- **许可证：** code + weights MIT，可研究与商用。
- **能力：** all-atom complex structure + affinity head；是 Route 08 快速 affinity fidelity，也可给 Route 03 property label。
- **计算：** VRAM 高度依赖 token/MSA/complex；24GB 对部分 antibody/complex 会 OOM，80GB 更稳。不能用固定“每样本成本”，必须按 token bucket benchmark。
- **风险：** BoltzGen 训练/筛选会使用 Boltz 系模型；若 BoltzGen 是 generator，Boltz-2 不能是唯一 judge。

### 4.4 RF3 — 开放且 trajectory-compatible 的训练 label

官方：[Foundry RF3](https://github.com/RosettaCommons/foundry/blob/production/models/rf3/README.md)

- **能力：** general biomolecular folding/complex prediction；与 RFD3/MPNN 共享 Foundry I/O。
- **定位：** 适合批量 teacher label 和 Complexa reward compatibility；不适合评判 RFD3/Complexa-derived candidates 的唯一独立裁判。
- **许可：** Foundry repository BSD-3-Clause；checkpoint 条款同样在下载时存档。

### 4.5 OpenFold3-preview2 — shadow judge

官方：[OpenFold 模型页](https://openfold.io/science.html)｜[OpenFold3](https://github.com/aqlaboratory/openfold-3)

- **状态：** preview2/PyPI 于 2026-03 发布，仍是 research preview，不作为唯一主 judge。
- **许可证：** OpenFold 项目公开为 Apache-2.0、可研究与商用。
- **用途：** shadow evaluation、发现 Protenix/Chai/Boltz 共同盲点；运行稳定和 benchmark 复现后再升级。

### 4.6 AlphaFold3 — 明确排除出蒸馏池

官方：[代码与条款](https://github.com/google-deepmind/alphafold3)｜[禁止用途](https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_PROHIBITED_USE_POLICY.md)

- weights gated，主要为符合条件的非商业机构；
- 条款明确禁止用 Output 训练/创建类似 biomolecular structure prediction 的 Derived Models，包括 distillation；
- 可在许可允许的独立学术 benchmark 中单独报告，但输出不进入 student loss、reward 或 teacher cache；
- 若项目有商业主体或商业目的，不应默认部署。

## 5. A 级：动力学与物理 teacher

### BioEmu-v1.2

官方：[代码、权重与数据](https://github.com/microsoft/bioemu)｜[模型卡](https://github.com/microsoft/bioemu/blob/main/MODEL_CARD.md)｜[Science](https://doi.org/10.1126/science.adv9817)

- **版本：** v1.0 31.4M、v1.1 31.4M、v1.2 35.7M；v1.2 增加 MD 与 1.3M folding-ΔG 数据，是 Route 08 首选。
- **许可证：** MIT；inference code、weights 和主要训练数据入口开放。
- **输出：** monomer backbone-frame equilibrium ensemble；可接 HPacker 与短 MD relaxation。
- **优点：** 小模型、单序列一次 embedding 后可高速采样；适合作为低成本 ensemble fidelity。
- **限制：** 不支持多链、显式 ligand 和完整 side chain；不能替代真实 MD/free energy；对大构象变化和训练分布外体系需 uncertainty/MD escalation。

Route 08 使用顺序：BioEmu 1.2 → selected samples side-chain/relax → short MD → adaptive/enhanced MD → experiment。v1.1 作为 published-paper reproduction baseline，v1.2 作为更强 applied teacher，二者不要混报。

## 6. B 级：只做 baseline 或备份

| 模型 | 用途 | 为什么不是主 teacher |
|---|---|---|
| FrameFlow | backbone/motif flow baseline | 非 all-atom、能力较窄，但表示清楚 |
| MultiFlow | joint sequence–structure baseline | 重要历史 baseline，性能不是 2026 最强 |
| Protpardelle 原版 | all-atom historical baseline | 官方仓库已 deprecated，改用 1c |
| Proteina | long-backbone flow baseline | 权重研究/非商业限制；Complexa/La-Proteina 更直接 |
| DPLM-2 3B | scaling ablation | 成本高，650M 更适合高吞吐 teacher data |
| ESM3/ESMC | academic representation ablation | 非商业许可 |
| AlphaFold3 | external academic reference | 禁止用于类似结构模型蒸馏 |
| OpenDDE-preview | emerging cofold shadow baseline | 2026-07 preview，成熟度和 benchmark 仍不足 |
| HelixFold3 | optional academic judge | CC-BY-NC-SA，主线有更开放替代 |
| [kongdee/colamb](https://huggingface.co/kongdee/colamb) | 预留发布地址 | 截至 2026-08-30 只有 README 与 `.gitattributes`，`usedStorage=0`，无 checkpoint/config/model index，不能作 teacher、baseline 或算力依据 |

专有模型 Chai-2、AlphaProteo、PXDesign API、IsoDDE 等若无可审计权重/输出许可，只能作为论文结果或服务对照，不能默认进入 teacher cache。

## 7. Route 03–10 的具体 teacher 配置

### Route 03 — Competence-Routed Distillation

**训练 teacher：** RFD3 + BoltzGen + La-Proteina/Protpardelle-1c + DPLM-2 + LigandMPNN；结构标签用 RF3 或 Boltz-2。  
**holdout：** Protenix-v2 + Chai-1。  
**关键监督：** task×region×time teacher weight、trajectory、logits、abstention、cross-teacher disagreement。  
**禁忌：** RFD3+RF3+MPNN agreement 不得解释为三个独立体系。

### Route 04 — Protein Process Intelligence

**主 trajectory teacher：** Complexa；直接复用 base/best-of-N/beam/MCTS/FK。  
**跨模型验证：** RFD3 trajectory + Protpardelle-1c rollout；BoltzGen 作为 binder pipeline 对照。  
**终局 label：** Protenix-v2/Chai-1 score vector + 少量实验。  
**最小模型组合：** Complexa + Protenix-v2 即可启动，不依赖 Route 00/01/02。

### Route 05 — Foveated Adaptive Multiresolution

**dense fine teacher：** La-Proteina/Complexa/RFD3。  
**coarse teacher：** DPLM-2 sequence/structure token、Protpardelle-1c backbone。  
**局部全原子 label：** Protpardelle-1c all-atom、LigandMPNN、relaxation。  
**judge：** Protenix-v2 + Chai-1。

### Route 06 — Experiment-Calibrated Self-Improvement

**generator：** BoltzGen 或当前 Route 03/04 checkpoint。  
**surrogate ensemble：** SaProt/DPLM embeddings + assay-specific head；PRAXIS/ProteinNPT-style UCB 是 baseline。  
**structure labels：** Protenix-v2/Chai-1/Boltz-2 disagreement。  
**真值：** prospective assay；任何计算模型都不是最终 teacher。

### Route 07 — Geometric Black-Box Optimization

**manifold encoder：** DPLM-2 650M + SaProt 650M 双表示；可选 ESM3 academic ablation。  
**decoder/projector：** DPLM 650M 或 LigandMPNN；结构约束用 Protenix-Mini/RF3。  
**baseline：** Euclidean latent ZO、BO、CMA-ES、EVOLVEpro-style surrogate。  
**首选：** DPLM/SaProt，避免对非商业 ESM3 产生依赖。

### Route 08 — Adaptive Multi-Fidelity

**F0/F1：** DPLM/SaProt、Protenix-v2/Boltz-2。  
**F2：** BioEmu-v1.2 ensemble + side-chain/relax。  
**F3+：** short/long/enhanced MD、FEP/QM；真实物理计算是升级 fidelity，不称为 neural teacher。  
**holdout：** experiment；BioEmu 不适用于 multichain/ligand 的直接终局判断。

### Route 09 — Interventional World Model

**observational encoder：** DPLM-2/SaProt + Protenix structure features。  
**experimental baseline：** ProteinNPT/PRAXIS-like shared-memory UCB。  
**teacher：** 多 campaign 的结构化实验与 intervention，不是另一个 foundation model。  
**禁忌：** 用 PLM embedding 的可分性冒充因果机制。

### Route 10 — Stratified Hybrid Dynamics

**sequence jump baseline：** DPLM/DPLM-2。  
**structure flow baseline：** FrameFlow/MultiFlow。  
**joint/all-atom teacher：** La-Proteina + Protpardelle-1c。  
**evaluation：** Protenix-v2/Chai-1 + independent refold；生成 time 不等于物理 time。

## 8. 算力分档与云 GPU 依据

这些是模型运行分档，不是训练新模型总预算。真正报价以前执行统一 pilot。

| 档 | 典型模型 | 推荐卡 | V100 结论 |
|---|---|---|---|
| S：轻量 | RFD3、MPNN、Protpardelle-1c、BioEmu | T4/A10/L4/V100 16–32GB | 可用；适合大量单任务并行 |
| M：PLM/中型 joint | DPLM-2 650M、SaProt 650M | A10/L4 24GB、A100 40GB | 32GB 可小 batch；16GB 风险高 |
| L：全原子生成 | Complexa、La-Proteina、BoltzGen | A100/H100 80GB；部分 48GB | 能跑不等于经济；吞吐/内核明显落后 |
| XL：complex predictor | Protenix-v2、Chai-1、Boltz-2、OpenFold3 | L40S 48GB 或 A100/H100 80GB | 长 complex 易 OOM；不建议作为主力 |

### 统一 pilot manifest

每个模型在同一节点跑：

- monomer 100/300/600 aa；
- protein complex 300+150 与 600+300 aa；
- ligand 或 motif 任务各一个；
- batch/sample 为 1、4、16；
- 3 个 seeds，cold start 与 warm cache 分开。

记录：checkpoint bytes、host RAM、peak VRAM、load time、MSA time、seconds/sample、energy、trajectory bytes/sample、失败率和输出数。只有这些实测结果能成为阿里/腾讯采购的最终算力依据。

### 初始缓存规模

- 轻量/PLM/预测 teacher 权重：约 50–150 GB；
- 全 teacher 环境、数据库与容器：建议 1–2 TB NVMe；
- 轨迹数据：首个 Route 04 PoC 预计 2–10 TB，需压缩/分层保留；
- MSA/结构数据库若本地完整部署需另行估算，不应和 checkpoint storage 混为一谈。

## 9. 准入与冻结规则

每个 teacher 进入训练前必须生成 `TeacherCard`：

- model/repo/version/commit/checkpoint SHA256；
- code、weights、data、output 四层许可证；
- allowed_use：inference、training-on-output、derivative-model、commercial；
- input/task/length/chemistry coverage；
- output schema 与可导出的 layer/trajectory；
- GPU、CUDA、container digest、peak VRAM、seconds/sample；
- known leakage/cutoff、benchmark overlap；
- known failure slices；
- role：teacher、baseline、judge 三选一或明确分离。

同一论文中的所有正式实验冻结 teacher commit、checkpoint 和 config。后续版本可以进入新实验，但不得静默覆盖旧 cache。

## 10. 最终采购与实现建议

第一批机器不为“训练 teacher”购买，而为 **teacher inference + trajectory generation + small student PoC** 购买：

- 2–4 张 H100/A100 80GB：Complexa、La-Proteina、Protenix/Chai/Boltz complex；
- 4–8 张 24–48GB 卡或便宜 V100 32GB：RFD3、MPNN、DPLM-2 650M、Protpardelle-1c、BioEmu；
- 1–2 TB 本地 NVMe + 对象存储；
- 64–128 GB host RAM/节点，BoltzGen analysis 与大 trajectory I/O 更稳。

如果只能租一种卡，选 H100/A100 80GB，减少模型兼容分叉；如果 V100 32GB 的小时价低于 H100 的约 1/4，才值得把 S/M 档大量 teacher inference 分流到 V100。最终阈值必须由统一 pilot 的 `cost per usable labeled trajectory` 决定，而不是峰值 TFLOPS。
