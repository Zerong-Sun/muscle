# 明日 GPU 上线前：发布审计、提前部署与执行清单

版本：v1.0
日期：2026-08-31
关联文档：[GPU 到手即运行规划](12-GPU到手即运行前置任务与首期执行规划.md)

## 0. 当前 Go/No-Go 结论

- **仓库发布：GO。** 代码、schema、材料目录、部署模板、三阶段计划、恢复和成本接口已就绪。
- **购买 V100 做 Wave 00：GO，但只建议按量。** 先测接口、显存、兼容性和吞吐，不预付长期包月。
- **直接训练大模型：NO-GO。** Benchmark、许可、checkpoint、镜像和真实 GPU lineage 未冻结。
- **80GB Wave 01：条件 GO。** 只有 Wave 00 无 silent failure 且采购到 BF16 可用卡后执行。

项目暂定 primary task 为 `protein_binder`，迁移任务为 `motif_scaffolding`，首个湿实验为
`enzyme_96_well`；该默认值只允许驱动工程 smoke 和数据整理，正式 benchmark 冻结前仍需负责人签字。
机器可读版本见 [primary-task.yaml](../../p0/experiments/primary-task.yaml)。

## 1. 今晚已经完成、无需等 GPU 的事项

| 项目 | 状态 | 证据/入口 |
|---|---|---|
| 七模型官方源码版本 | 完成 | `p0/materials/models.yaml` |
| Checkpoint 获取与哈希接口 | 完成 | `muscle-p0 materials plan/hash-checkpoint` |
| 统一输入输出与 lineage schema | 完成 | `p0/schemas/index.json` |
| Judge 与训练视图隔离 | 完成 | ModelCard + adapter authorization |
| V100/80GB handoff | 完成 | `p0/runtime/*.example.yaml` |
| Repo/host/launch 三层预检 | 完成 | `muscle-p0 runtime preflight` |
| Wave 00/01/02 编排 | 完成 | 20/29/492 cases |
| 多 GPU、断点恢复、账本 | 完成 | pilot runner + ledger |
| 腾讯 Terraform、通用主机 Ansible | 完成、未 apply | `infra/p0` |
| 发布审计命令 | 完成 | `infra/p0/pre-gpu-release-check.sh` |

今晚任何时候都可以重新运行：

```bash
infra/p0/pre-gpu-release-check.sh
```

## 2. 今晚必须由项目负责人定义的五件事

这些决定不能由代码替代。若今晚不修改，明天按括号内默认值执行：

1. **云和预算：** 按量计费；Wave 00 最长 12 小时；达到预算上限立即停机。
2. **首轮 GPU：** V100 32GB 只跑 LigandMPNN、DPLM-2、RFD3、BioEmu，不跑 Chai。
3. **科学主任务：** protein binder；transfer 为 motif scaffolding。
4. **使用边界：** 当前默认为研究验证；商业使用未批准前，相关模型进入 quarantine。
5. **实验对象：** target/assay 尚未确定；不影响 Wave 00，但阻塞 prospective 和 benchmark v1。

需要填写：

- `p0/private/gpu-handoff.yaml`：购买后实例真值；该目录不会上传 Git。
- `p0/experiments/target-card.example.yaml` 的私有副本：target、assay、阳性/阴性对照和成本。
- `p0/experiments/primary-task.yaml` 的 approval 字段：三名负责人签字。

## 3. 下单前逐项核对

不要只看“GPU”三个字。付款页面必须记录：

- GPU 精确型号、数量和单卡显存；V100 必须确认 32GB，而不是 16GB；
- 整台实例小时价、活动价有效期、是否竞价、回收通知时间；
- x86_64 Ubuntu 22.04、NVIDIA driver、Docker/NVIDIA Container Toolkit 可用性；
- CPU、主机内存、系统盘、数据盘和公网带宽；
- 数据盘设备名是否能明确识别，绝不猜测后格式化；
- 同地域 COS/OSS、外网下行和公网 IP 的费用；
- 安全组 SSH 只开放到自己的 `/32`；
- 自动续费关闭，设置预算告警和最晚关机时间。

推荐最低配置：1–4×V100 32GB、64GiB RAM、500GiB 可用数据盘。七模型和 80GB Wave 需要
256GiB RAM 与约 2TB 数据盘。若页面显示 T4 16GB，即使价格低也不能替代本计划 V100 档。

## 4. GPU 到手后的固定执行序列

### T+0：保存实例真值，不保存 secret

```bash
cp p0/runtime/gpu-handoff.example.yaml p0/private/gpu-handoff.yaml
```

填写 GPU、价格、region、实例类型、磁盘和路径。HF/NGC/云密钥只注入主机环境或 secret manager。

### T+15 分钟：主机检查

```bash
infra/p0/prepare-gpu-host.sh p0/private/gpu-handoff.yaml
```

失败时停止，不下载大权重。检查 Linux/x86_64、GPU UUID、显存、驱动、Docker runtime、RAM 和磁盘。

### T+1–4 小时：材料冻结

1. 按 `muscle-p0 materials plan` 下载当前 Wave 所需权重；
2. 对每个 checkpoint 生成逐文件和聚合 SHA256；
3. 审核并保存许可/output-use 快照；
4. 每个模型构建独立镜像，记录真实 RepoDigest；
5. 更新 ModelCard 与 adapter spec，禁止正式运行 floating tag。

### T+4–6 小时：Launch preflight

```bash
muscle-p0 runtime preflight \
  --profile p0/private/gpu-handoff.yaml \
  --level launch \
  --output outputs/p0/runtime/launch-preflight.json
```

只有结果为 `pass` 才允许 Wave 00。

### T+6–18 小时：Wave 00

```bash
infra/p0/run-first-wave.sh \
  p0/private/gpu-handoff.yaml \
  p0/pilot/wave00-v100-interface.yaml \
  p0/pilot/smoke-conditions.jsonl
```

Wave 00 只回答“环境和接口是否真实可用”：零 silent failure、完整 lineage、可恢复、峰值显存和
seconds/sample。不能用 smoke 分数宣称模型优劣。

## 5. 明天仍然阻塞正式训练的事项

| 阻塞 | 当前状态 | 关闭方式 |
|---|---|---|
| Benchmark v1 | 74/至少500 | 人工审查并增加至少426个有效条件 |
| Holdout | 无 owner/key | 独立 owner 持有 age 私钥，冻结至少100条 |
| 许可 | 七模型待签字 | 法务/负责人生成 dated snapshot |
| Checkpoint | 无真实字节 | 下载、逐文件 SHA、聚合 SHA |
| 镜像 | 无真实 digest | 目标 CUDA 环境构建并记录 RepoDigest |
| Target/assay | 未确定 | 完成 TargetCard 和实验对照 |
| GPU 证据 | 无 | Wave 00/01/02 真实运行 |

这些 blocker 不应通过复制数据、编造 hash、使用 `latest` 或把 mock 标为真实来关闭。

## 6. GitHub/Hugging Face 发布边界

可以上传：源码、PRD、schema、非秘密 example、固定 commit、公开来源、测试和不含真实候选的证据报告。

不得上传：

- `p0/private/`、SSH key、云密钥、HF/NGC token；
- `terraform.tfvars`、`*.tfstate`、holdout 私钥或明文；
- 未经许可再分发的第三方 checkpoint；
- 私有 target/assay、未公开序列和湿实验原始数据；
- `outputs/`、本地 cache、容器层和临时下载。

Hugging Face 当前作为代码/方法与未来自有权重的发布镜像。七个第三方 teacher 权重只保存官方
locator 和校验信息，不镜像上传。未来训练出自有 checkpoint 后，先创建独立 model revision、补齐
model card、license、training data summary 和 evaluation，再启用 Git LFS 上传。

## 7. 明日购买后发给 Codex 的信息

发实例真值，不发 secret 值：云厂商、region、instance type、GPU 型号/数量/显存、整机小时价、
SSH host/user/key 路径、OS、数据盘设备与容量、COS/OSS bucket、token 是否已注入、预算上限和最晚
关机时间。收到后第一步固定为 host preflight，不会直接执行高成本训练。
