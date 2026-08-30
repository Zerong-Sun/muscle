# P0 GPU infrastructure

目标主机分两档：

- V100 首期接口档：x86_64 Ubuntu 22.04、1–4×V100 32GB、64+ GiB RAM、≥500GiB 可用工作盘；
- 大显存 Gate T 档：4×80/96GB NVIDIA GPU、256–512+ GiB RAM、2TB 工作盘和私有对象存储。

腾讯云大显存档可选 `PNV6.16XLARGE640`，但它是邀测规格，先由售前确认库存和权限；否则使用
4×A100/H100/H800 80GB 或 H20 96GB。V100 档可用 GN10Xp 32GB，但不运行 Chai-1、M1 或
Route 05 正式训练。

已有实例的标准入口：

```bash
infra/p0/prepare-gpu-host.sh p0/private/gpu-handoff.yaml
```

## Provision

1. 复制 `terraform.tfvars.example` 为未跟踪的 `terraform.tfvars`，填写 region-specific image、
   可用区、SSH key 和唯一 COS bucket 名。`image_id` 必须是已经包含 NVIDIA driver 550+ 的
   x86_64 Ubuntu 22.04 GPU 镜像；playbook 会拒绝旧驱动，不会静默替换云厂商驱动。
2. 首期默认 `POSTPAID_BY_HOUR`；使用临时云凭据运行 `terraform init && terraform plan`；人工核对
   规格、小时价、磁盘和 SSH CIDR。只有稳定利用率明确后才改 `PREPAID`。
3. 由项目发起人确认采购后才能 `terraform apply`。
4. 把 Terraform 输出 IP 写入未跟踪的 Ansible inventory，运行：

```bash
ansible-playbook -i inventory.ini ansible/playbook.yaml
```

Playbook 只会格式化 inventory 中显式指定、未挂载且不小于 `minimum_work_disk_bytes` 的数据盘；
默认 1.9TB，V100 小型接口档可经人工核对后改为 500GB 级。先用 `lsblk` 核对
腾讯云实际设备名。`minimum_gpu_count`、`minimum_gpu_memory_mb` 和 `minimum_driver_major` 必须与
handoff profile 一致。GPU 指标每分钟写入工作盘，同时启用 node exporter。COS 回传默认关闭；先把
权限为 `0600` 的 `/etc/muscle-p0/rclone.conf` 与 `cos.env`（仅含 `MUSCLE_COS_DEST`）通过密钥注入，
再把 `enable_cos_sync=true`，不得把凭据放进 inventory 或 Git。

5. 在主机 `/mnt/muscle/checkpoints` 安装权重，构建七个独立镜像，记录 repo commit、checkpoint
   SHA256 和 image digest 后更新 `p0/model_cards` 与 `p0/adapters`。

Terraform 不保存腾讯云密钥；holdout 私钥也不得上传实例。COS bucket 默认 private，SSH 仅开放
给 `ssh_allowed_cidr`。

## Adapter image contract

每个镜像必须提供 `/opt/muscle-adapter infer /work/input.json /work`，并在 `/work/result.json`
写入统一 `AdapterResult`。镜像构建规范见 `adapters/README.md`。未固定 digest 的镜像会在运行前
被拒绝。
