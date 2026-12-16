# GPU 到手即运行：前置任务、仓库部署与首期执行规划

版本：v1.0
日期：2026-08-31
适用范围：Route 03–10；首期只执行 Teacher Gate 与 Route 04/07/08 科学信号验证
上游计划：[研发时间、资源与里程碑规划](10-Route03至10研发时间资源与里程碑规划.md)
预算：[V100 资源、成本、收益与实验项目预算](11-V100资源成本收益与实验项目预算.md)

## 0. 最终目标与准确性边界

本阶段的交付目标不是提前宣称模型“已经能跑”，而是把 GPU 到手前能完成的资料、接口、配置、自动检查、运行顺序和失败恢复全部版本化。用户租到 GPU 后，只需提供一份非秘密 handoff profile 和安全的 SSH/下载凭据，即可按固定流程：

```text
实例信息 → host preflight → 固定源码/权重/许可 → 构建镜像
        → launch preflight → wave 00 → 审核 → wave 01/02 → Gate T
```

“可以直接跑”的严格定义是 `runtime preflight --level launch` 返回 `pass`。以下内容不能在当前无 NVIDIA GPU、无 checkpoint、无私有 holdout key 的 Mac 上伪造完成：

- checkpoint 文件及 SHA256；
- 容器真实 RepoDigest；
- GPU/CUDA/kernel 兼容性和峰值显存；
- 由责任人签署的许可快照与 output-use 结论；
- 私有 holdout 加密和真实 GPU 结果。

这些项已经有明确接口、命令和 blocker；缺任何一项都会在模型运行前失败，而不会生成看似成功的假证据。

## 1. 当前仓库已经准备好的内容

| 模块 | 当前状态 | 已完成 |
|---|---|---|
| 模型资料 | 仓库侧通过 | 七个官方 repo 固定到 40 位 commit，已实际 clone/checkout 并验证必要路径 |
| Checkpoint 获取 | 计划完成、字节待下载 | 每个模型的官方 locator、命令、token、目录和 checksum policy 已登记 |
| 统一接口 | 通过 | `AdapterInput/Result/Spec` JSON Schema、Candidate/Trajectory/Run/Cost schema |
| Host runner | 通过 | 多 GPU 分组、逐 attempt 持久化、重试、resume、orphan adoption、artifact hash |
| 安全隔离 | 通过 | Judge 隔离、容器无网络、checkpoint 只读、secret 只从 host env 注入 |
| 云部署 | 通过（未 apply） | 腾讯 Terraform、现有主机 Ansible、V100 32GB/80GB 两档参数化 |
| GPU handoff | 通过 | V100 与 large-memory profile 模板，repo/host/launch 三层检查 |
| 首期编排 | 通过 | wave 00/01/02、可覆盖实际 GPU 数、固定 seed/cache/batch |
| 数据与评估 | 部分完成 | Complexa + MotifBench 已固定并得到 74 conditions；还缺 426+ 经审计条件 |
| 测试 | 本机通过 | Ruff、strict Mypy、53 项单测、81.05% 覆盖率；mock 只验证工程，不进入 Gate |

模型源码验证证据见 [model-source-verification.json](../../p0/evidence/model-source-verification.json)，完整获取目录见 [models.yaml](../../p0/materials/models.yaml)。

## 2. GPU 到手前必须完成的任务总表

### 2.1 科学问题冻结

| 任务 | 输入 | 输出 | Owner | 截止点 |
|---|---|---|---|---|
| 冻结第一 primary task | binder / enzyme / motif 三选一 | 一页 TaskCard | Program Lead | 租 GPU 前 |
| 冻结 primary metric | success、cost、OOD 和实验指标 | metric registry | Evaluation Lead | 租 GPU 前 |
| 指定独立 judge | Protenix-v2 + Chai-1 | JudgeCard 与隔离规则 | Evaluation Lead | checkpoint 前 |
| 冻结商业使用要求 | 学术/潜在商业/商业 | 资产准入边界 | Program + Legal | 下载权重前 |
| 冻结首个实验对象 | target、assay、长度、配体/多链 | TargetCard | Wet-lab Lead | Week 2 前 |

默认建议：计算主任务 `protein binder`，迁移任务 `motif scaffolding`；第一个 prospective 项目选 `enzyme 96-well`。若用户改变 primary task，benchmark、teacher 权重和湿实验预算必须同步更新，不能只换名称。

### 2.2 Benchmark 与 holdout

当前固定公开源只有 74 个有效 conditions，不能靠重复 seed 或复制任务凑到 500。GPU 到手前需要：

1. 从 RCSB/PXMeter/公开 binder 与 motif 集合生成 600–1,000 个候选条目；
2. 审查链、目标/设计链角色、长度、配体、hotspot/motif、实验日期和 source license；
3. 计算 sequence/structure/family cluster，删除 target/family 桥接泄漏；
4. 由独立 holdout owner 选择并持有 `age` 私钥；
5. 保留 500–2,000 个唯一 conditions，其中至少 100 个加密 holdout；
6. 冻结后不允许训练团队查看 holdout 明文。

这一步是当前唯一需要科学判断、不能仅靠自动下载完成的前置项。自动工具已经能 fetch、ingest、deduplicate、group-preserving split、encrypt 和 audit，但候选条目的生物学有效性必须人工签字。

### 2.3 模型、许可与 checkpoint

七个模型按以下顺序处理：

| 顺序 | 模型 | 官方入口 | 获取方式 | 首期硬件 |
|---:|---|---|---|---|
| 1 | LigandMPNN | [官方仓库](https://github.com/dauparas/LigandMPNN) | pinned `get_model_params.sh` | V100 |
| 2 | DPLM-2 650M | [官方仓库](https://github.com/bytedance/dplm) | HF `airkingbd/dplm2_650m` | V100 32GB |
| 3 | RFD3 | [官方文档](https://github.com/RosettaCommons/foundry/blob/production/models/rfd3/README.md) | `foundry install rfd3` | V100 32GB |
| 4 | BioEmu v1.2 | [官方仓库](https://github.com/microsoft/bioemu) | package/HF cache | V100 32GB |
| 5 | Protenix-v2 | [官方仓库](https://github.com/bytedance/Protenix) | official CLI cache | 80GB 优先 |
| 6 | Chai-1 | [官方仓库](https://github.com/chaidiscovery/chai-lab) | `CHAI_DOWNLOADS_DIR` | BF16、48–80GB；V100 不批准 |
| 7 | Proteina-Complexa | [官方仓库](https://github.com/NVIDIA-BioNeMo/Proteina-Complexa) | `complexa download`/NGC | 80GB 优先 |

每个模型必须生成四件证据：

```text
code commit
checkpoint aggregate SHA256 + per-file inventory
container RepoDigest
dated license/output-use snapshot + reviewer
```

`muscle-p0 materials hash-checkpoint` 使用相对路径、文件大小和单文件 SHA256 生成稳定 aggregate hash。不得用文件名、下载 URL 或 ETag 代替权重哈希。

### 2.4 云和运行信息

用户租到实例后需提供以下非秘密字段：

```yaml
provider: tencent | aliyun | other
region:
instance_type:
billing_mode: on_demand | monthly | spot
hourly_instance_price_rmb:  # 整台实例价格
expected_gpu_count:
allowed_gpu_name_patterns:
minimum_gpu_memory_mib:
minimum_driver_major:
minimum_host_memory_gib:
minimum_work_disk_free_gib:
work_dir:
checkpoint_dir:
cache_dir:
required_models:
```

另通过安全渠道提供：SSH host/user/key path、HF/NGC token 是否已注入、COS bucket 与临时权限。不要把 secret 值发进 Git、YAML、聊天截图或 shell history；只需要告诉 Codex secret 已放在哪个 host environment/secret manager。

### 2.5 运行与成本护栏

GPU 启动前还要设置：

- 单实例小时价和本轮 `maximum_wall_hours`；
- 每 wave 预算上限与人工 kill owner；
- 磁盘 80%/90% 告警；
- GPU 无利用率 20 分钟告警；
- checkpoint/cache/COS 同步策略；
- spot 回收时的 checkpoint 周期；
- 失败重试最多 2 次，第三次必须人工分类；
- 每个模型先 batch 1，不允许直接跑 batch 16。

### 2.6 GPU 前仍需要完成的“计算型准备工作”

这些任务不训练模型，但会直接决定真实 GPU 利用率和结论是否可信：

| 准备计算 | 资源 ROM | 输出 | 是否必须在租 GPU 前完成 |
|---|---:|---|---|
| 七个 repo 固定/路径验证 | <2 CPU-hour，<10GB | source verification | 已完成 |
| 600–1,000 条 RCSB/公开候选抓取 | 2–8 CPU-hour，5–20GB | candidate manifest | 是 |
| sequence 30/50/70/90% clustering | 20–200 CPU-hour，20–100GB | sequence cluster IDs | 是 |
| Foldseek/结构聚类 | 50–500 CPU-hour，20–200GB | structure cluster IDs | 是，允许租 CPU 机 |
| leakage graph + deterministic split | <4 CPU-hour | public/holdout assignment | 是 |
| schema/lineage/mock 全链路 | <2 CPU-hour | CI + mock ledger | 已完成 |
| 七组 checkpoint 下载 | 50–200GB 网络量 | immutable weight tree | 可在 GPU 主机开通后、正式计费前窗口完成 |
| 七个独立镜像构建 | 6–24 CPU-hour，150–400GB | digest-pinned images | 可用 CPU build host；GPU 上只做 ABI smoke |
| MSA/embedding 小缓存 | 50–500 CPU-hour，50–300GB | network-free pilot inputs | Wave 01 前完成 |
| checkpoint/image/COS 校验 | 1–4 CPU-hour | SHA inventory | 必须在 launch preflight 前完成 |

建议先用本地/低价 CPU 实例完成 benchmark clustering 和镜像构建，把昂贵 GPU 主机留给 CUDA ABI、显存和真实推理。首期数据盘至少 500GB；七模型全量、镜像、MSA 和轨迹并存时应准备 2TB。

## 3. GPU 到手后逐步部署

### Step 1：复制 handoff profile

V100：

```bash
cp p0/runtime/gpu-handoff.example.yaml p0/private/gpu-handoff.yaml
```

80GB 以上：

```bash
cp p0/runtime/gpu-handoff-large-memory.example.yaml p0/private/gpu-handoff.yaml
```

填入实例真实信息，但不写 secrets。

### Step 2：主机基础设施

如果使用 Terraform，先 `terraform plan`，逐项核对实例小时价、地域、磁盘、带宽和 SSH `/32`，经用户确认后才 apply。已有实例则把 IP 写入未跟踪 Ansible inventory：

```bash
ansible-playbook -i infra/p0/ansible/inventory.ini infra/p0/ansible/playbook.yaml
```

Playbook 只格式化 inventory 明确指定、未挂载、≥1.9TB 的数据盘；任何不确定设备名都必须先 `lsblk`，不能猜。

### Step 3：一键仓库/主机准备

```bash
infra/p0/prepare-gpu-host.sh p0/private/gpu-handoff.yaml
```

该命令会：

1. 建立 Python 3.11 环境并安装锁定项目；
2. 校验 handoff、模型目录和 repo readiness；
3. 检查 Linux、x86_64、RAM、磁盘、GPU、显存、驱动和 NVIDIA Docker runtime；
4. 下载七个固定 Git commit，不下载权重；
5. 抓取固定 benchmark source 并生成 source conditions；
6. 生成 wave 00 的 GPU 分配计划。

任何主机检查失败，脚本立即退出且不给真实 run_id。

### Step 4：许可、权重与镜像冻结

先打印不含 secret 的获取计划：

```bash
muscle-p0 materials plan
```

依次完成每个 checkpoint 下载，随后：

```bash
muscle-p0 materials hash-checkpoint \
  --path /mnt/muscle/checkpoints/ligandmpnn \
  --output outputs/p0/materials/ligandmpnn-checkpoint.json
```

每个模型单独构建镜像，镜像必须实现：

```text
/opt/muscle-adapter infer /work/input.json /work
```

输出必须符合 [AdapterResult Schema](../../p0/schemas/AdapterResult.schema.json)。把 checkpoint aggregate SHA、image RepoDigest、训练 cutoff 和许可 reviewer 写回 ModelCard；同一 image digest 同时写入 adapter spec。Tag `latest` 可以保留作人类标签，但真实运行只接受 `@sha256:`。

### Step 5：冻结 benchmark

```bash
muscle-p0 benchmark ingest --rcsb-manifest /secure/approved-rcsb.jsonl --overwrite
muscle-p0 benchmark freeze \
  --conditions outputs/p0/benchmark/source-conditions.jsonl \
  --sealed-output /secure/holdout-v1.age \
  --holdout-uri cos://PRIVATE_BUCKET/holdout/holdout-v1.age
muscle-p0 benchmark audit
```

`MUSCLE_HOLDOUT_AGE_RECIPIENT` 只包含公钥 recipient；私钥不上传 GPU 主机。

### Step 6：严格 launch preflight

```bash
muscle-p0 runtime preflight \
  --profile p0/private/gpu-handoff.yaml \
  --level launch \
  --output outputs/p0/runtime/launch-preflight.json
```

该级别要求所有 required models 的 card、checkpoint 目录、digest-pinned local image 和 frozen benchmark 同时通过。只有这里为 `pass` 才进入真实 pilot。

### Step 7：运行首个 wave

```bash
infra/p0/run-first-wave.sh \
  p0/private/gpu-handoff.yaml \
  p0/pilot/wave00-v100-interface.yaml \
  p0/pilot/smoke-conditions.jsonl
```

脚本自动选择 `run` 或 `resume`，按 GPU 分组，结束后写 JSONL ledger、candidate、trajectory、Parquet 和 cost summary。

## 4. 首期实际运行顺序

### Wave 00：接口与硬件真值，6–12 小时

模型：LigandMPNN、DPLM-2 650M、RFD3、BioEmu v1.2。
硬件：1–4×V100 32GB 或更高；batch 1、seed 11、cold cache。

目的不是比较模型，而是确认：

- 容器看见的 GPU UUID 与 host 一致；
- checkpoint mount 只读、网络关闭后仍可运行；
- input/result JSON 符合 schema；
- candidate/trajectory/artifact 内容寻址正确；
- OOM、timeout、磁盘、损坏输出能正确分类；
- 每个 attempt 结束立即落 ledger，进程中断后可 resume；
- 得到第一版 seconds/sample、peak VRAM 和 usable labels/hour。

通过条件：零 silent failure、零 lineage 缺失、重复 resume 不增加重复记录。失败时只修接口/环境，不调模型科学参数。

### Wave 01：大显存 teacher/judge smoke，12–24 小时

模型：Proteina-Complexa、Protenix-v2、Chai-1、RFD3 对照。
硬件：80GB-class；Chai-1 需要 CUDA BF16，V100 不运行。

逻辑：生成 teacher 与独立 judge 必须同时可用，但不能形成循环。Complexa/RFD3 的内部 reward 不能再作为唯一成功判据；Protenix/Chai 只能读冻结结果，不能参与训练、选择、reward 或阈值调参。

通过条件：两名 judge 可独立复现；短/中 complex 不 OOM；相同输入重复 2–3 次并记录非确定性；teacher 输出可导出但没有泄漏到 judge 配置。

### Wave 02：重复性、吞吐和边界，24–72 小时

所有已通过模型运行 batch 1/4、3 seeds、cold/warm，长度 100/300/600 和 complex 300+150/600+300。

产出：

- peak VRAM 与可运行长度边界；
- cold start、warm cache 和 MSA 时间拆分；
- `samples/GPU-hour`、`usable labels/GPU-hour`；
- failure/retry rate；
- identical-config timing CV；
- 100–500 条可读 trajectory smoke；
- 真实卡时与人民币成本账本。

Gate T 要求至少六个模型和两名 judge 有真实 GPU 证据，重复测速 CV <20%，benchmark、许可、lineage 和成本全部完整。

## 5. Gate T 后首批科学计算

Gate T 通过后，不直接训练 M1。前三条科学线并行：

### 5.1 Route 07：DMS 几何黑箱优化

工作原理：预训练蛋白表示把序列映射到带结构先验的连续流形；在局部切空间做成对扰动，用少量 fitness query 估计方向，再投影/解码回有效序列。它和普通随机突变的差异是搜索方向受表示几何约束；和 BO 的差异是不用在高维空间维护昂贵的全局 surrogate。

首期：3–5 个 DMS landscape，query budget 32/96/192/384；比较 random、BO、进化、Euclidean ZO 和 Riemannian/projected ZO。

创新点：

- 将 protein representation geometry 显式用于 zeroth-order perturbation；
- 把 paired validity、decode failure 和 assay noise 纳入同预算评价；
- 可直接连接 96-well prospective，最快形成真实反馈。

### 5.2 Route 04：生成过程价值

工作原理：终局 verifier 只知道“最后好不好”，process-value model 学习中间 state 未来成功概率及失败位置。对同一个 anchor 采 4–8 个后续 continuation，形成反事实分布；policy 再决定 early stop、继续、回退或 branch。

首期：Complexa trajectory 为 source，RFD3/Protpardelle 为 held-out generator；比较 fixed steps、best-of-N、uncertainty stop、terminal-only value 和 counterfactual/distributional value。

创新点：

- 不是简单 reward model，而是带时间、区域和失败类型的 process supervision；
- 关键主张是跨 generator 迁移，不只优化某个 sampler；
- 直接优化 `unique success/GPU-hour`，把推理时计算纳入模型能力。

### 5.3 Route 08：自适应多保真

工作原理：每个候选不再统一执行“结构预测→BioEmu→MD→FEP”。Controller 根据不确定性、候选类型和历史 decision-change，选择 fidelity action，使固定 `B_physics` 下实验效用最大。

首期：Protenix/Boltz 类 predictor 作为 F0/F1，BioEmu/relaxation/短 MD 为 F2/F3，少量实验为 F4；比较 AI-only、uniform、fixed top-k、uncertainty 和 learned adaptive。

创新点：

- 学习的是高保真计算的边际信息价值，而不是另一个 affinity score；
- 明确允许模型决定“不做长 MD”；
- 以实验增量和 decision-change/cost 评价，避免用轨迹长度伪装收益。

### 三条线如何组合

```text
Route 04：从生成过程里更早淘汰失败样本
      ↓
Route 08：只给仍有歧义的候选购买高保真物理
      ↓
Route 07：在实验 query 预算内选择最有信息的变体
      ↓
Route 06：把真实实验写回下一轮 acquisition 和 calibration
```

这比先训练一个大统一模型更省钱，因为每一层都可以单独证明是否有增量价值。

## 6. 项目的核心创新主张

| 创新层 | 主张 | 必须用什么证据证明 | 不能用什么替代 |
|---|---|---|---|
| Process intelligence | 中间状态能预测并改善最终成功/成本 | 跨 generator、matched compute | 只看 terminal self-score |
| Competence routing | teacher 可信度随样本、区域和时间变化 | OOD/disagreement 超 best teacher | 平均 ensemble 提升 |
| Geometric optimization | 表示流形能减少真实 query | held-out DMS + prospective plate | encoder 自分数 |
| Adaptive fidelity | 高保真只对部分候选有决策价值 | 固定物理预算 + 实验增量 | 全量短 MD |
| Experimental learning | 系统跨轮变得更准且更便宜 | ≥3 prospective rounds | 单轮 best hit |
| Auditable system | 结果可追溯、可恢复、成本可复算 | immutable lineage + ledger | notebook 截图 |

创新强度最高的是 Route 04 的跨生成器 process value、Route 08 的 value-of-information controller，以及后续 Route 03 的 region×time competence routing。Route 07 是风险最低、最可能先拿到实验结果的创新线。

## 7. 准确性与防错机制

### 7.1 运行前

- Git repo 只接受 40 位 commit；
- checkpoint 逐文件 SHA256 + aggregate hash；
- 正式镜像只接受 RepoDigest；
- schema `extra=forbid`，未知字段直接失败；
- launch preflight 同时验证卡、权重、镜像、benchmark 和本地 Docker image；
- JudgeCard 强制 `output_training_allowed=false`。

### 7.2 运行中

- 每 GPU 内串行，不同 GPU 并行；
- run/candidate/trajectory/artifact 使用内容寻址 ID；
- 每个 attempt 完成立即持久化；
- 中断 attempt 移到 `_interrupted`，不覆盖；
- OOM、storage、permission、checksum、timeout 分开分类；
- 默认容器 `--network none`；
- unsupported task 返回 `not_applicable`，不算失败也不伪造成功。

### 7.3 运行后

- ledger 从 immutable run ledger 重算，不接受手填汇总；
- Parquet/DuckDB 用于交叉核对；
- identical config 重复测速 CV <20%；
- mock GPU 结果被 Gate 明确排除；
- benchmark public bytes、manifest 和 holdout ciphertext 各自校验 SHA；
- 训练团队不能解封 holdout 或修改 primary metric。

## 8. 每个阶段的停止条件

| 阶段 | 停止条件 | 处理 |
|---|---|---|
| Host | GPU/driver/runtime/磁盘任一 fail | 不下载权重、不计费跑模型 |
| Freeze | license/output-use 不明确 | 模型 quarantine，不进入 teacher view |
| Wave 00 | interface、lineage、resume 有错误 | 不进入大模型/大 batch |
| Wave 01 | judge 不独立或大显存 OOM | 缩短 bucket/换卡，不调成功阈值 |
| Wave 02 | timing CV≥20% 或 usable throughput 太低 | 查 I/O/cache/kernel；重新报价 |
| Gate T | 任何核心证据缺失 | 不开始正式 trajectory/KD |
| Gate S | 04/07/08 少于两条通过 | 收缩为单路线论文，不训练 M1 |

## 9. 仓库运行入口

| 入口 | 用途 |
|---|---|
| [P0 README](../../p0/README.md) | 命令总入口 |
| [GPU handoff](../../p0/runtime/README.md) | 用户需要提供的信息 |
| [模型资料目录](../../p0/materials/models.yaml) | 固定 repo、checkpoint、许可和硬件要求 |
| [V100 wave 00](../../p0/pilot/wave00-v100-interface.yaml) | 首个真实接口 wave |
| [80GB wave 01](../../p0/pilot/wave01-large-memory-smoke.yaml) | teacher/judge smoke |
| [Repeatability wave 02](../../p0/pilot/wave02-repeatability-throughput.yaml) | 吞吐、成本、边界 |
| [Prepare script](../../infra/p0/prepare-gpu-host.sh) | 主机一键准备 |
| [First-wave script](../../infra/p0/run-first-wave.sh) | 严格 preflight 后运行/恢复 |
| [Terraform/Ansible](../../infra/p0/README.md) | 腾讯云或已有主机部署 |
| [Schema index](../../p0/schemas/index.json) | 所有输入输出接口 |

## 10. 租 GPU 时需要发给 Codex 的最小信息

```text
1. 云厂商、region、instance type、GPU 型号/数量/显存；
2. 整台实例小时价、按量/月租/竞价；
3. 公网或内网 SSH 地址、SSH user、key 已安全放置的位置；
4. OS 镜像、driver/CUDA（不知道也可以，preflight 会查）；
5. 数据盘设备名和容量；
6. COS/OSS bucket 名，临时凭据是否已在主机注入；
7. HF_TOKEN/NGC_API_KEY 是否已注入，不需要发送 token 值；
8. 这次允许跑 wave 00，还是已有 80GB 卡可跑 wave 01；
9. 本轮最高预算和最晚停止时间；
10. 是否要求未来商业使用。
```

收到这些信息后，执行路径已经固定，不需要重新设计项目。第一条真实命令永远是 host preflight；第一批模型永远从 LigandMPNN/DPLM-2/RFD3/BioEmu 的 batch-1 smoke 开始；只有真实证据通过后才扩大模型、长度、batch 和预算。

## 11. 外部资料依据

- [Proteina-Complexa 官方安装与 `complexa download`](https://github.com/NVIDIA-BioNeMo/Proteina-Complexa)；
- [RFD3 官方 `foundry install rfd3`](https://github.com/RosettaCommons/foundry/blob/production/models/rfd3/README.md)；
- [DPLM-2 官方 checkpoint 加载](https://github.com/bytedance/dplm)；
- [LigandMPNN 官方运行与权重入口](https://github.com/dauparas/LigandMPNN)；
- [BioEmu v1.2 官方采样入口](https://github.com/microsoft/bioemu)；
- [Protenix 官方安装/推理说明](https://github.com/bytedance/Protenix/blob/main/docs/training_inference_instructions.md)；
- [Chai-1 官方安装、BF16 与 `CHAI_DOWNLOADS_DIR`](https://github.com/chaidiscovery/chai-lab)。
