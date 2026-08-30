# GPU handoff contract

用户租到 GPU 后，只需要复制一个 example 为未跟踪文件 `p0/private/gpu-handoff.yaml`，填写非秘密
的实例信息，并通过安全渠道提供 SSH key 路径/临时凭据。任何云密钥、HF/NGC token、COS secret
和 holdout 私钥都不得写进该 YAML 或 Git。

V100 32GB 使用 `gpu-handoff.example.yaml`，只批准 wave 00。80GB 以上卡使用 large-memory 模板，
在 wave 00 通过后再运行 wave 01/02。`hourly_instance_price_rmb` 是整个实例每小时价格，不是每卡价。

三层检查：

```bash
muscle-p0 runtime preflight --profile p0/private/gpu-handoff.yaml --level repo
muscle-p0 runtime preflight --profile p0/private/gpu-handoff.yaml --level host
muscle-p0 runtime preflight --profile p0/private/gpu-handoff.yaml --level launch
```

- `repo`：只验证仓库、固定源码、模型卡和首期 wave；在本机可运行。
- `host`：增加 Linux、GPU、驱动、Docker、显存、内存和磁盘检查。
- `launch`：进一步要求 checkpoint、许可快照、训练 cutoff、镜像 digest 和冻结 benchmark 完整。

只有 `launch=pass` 才允许真实 pilot。Mock 运行不受这一门控制，但永远不计入 Gate T。
