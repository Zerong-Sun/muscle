# P0 Teacher Readiness

本目录是 Gate T 的版本化控制面。公开 manifest、模型卡、schema 和证据报告可以进入 Git；
checkpoint、原始 trajectory、运行输出、云凭据、holdout 明文和解密密钥禁止进入 Git。

## 快速开始

GPU 采购前先执行完整发布审计：

```bash
infra/p0/pre-gpu-release-check.sh
```

该脚本验证代码、类型、测试覆盖率、模型资料目录、两档 handoff、三阶段计划和 Gate 报告；Gate
因缺少真实权重/GPU 而返回 FAIL 是当前预期状态，不会被误报为工程测试失败。

```bash
python3.11 -m venv .venv
.venv/bin/pip install -e '.[dev]'
.venv/bin/muscle-p0 registry validate
.venv/bin/muscle-p0 doctor
.venv/bin/muscle-p0 registry export-schema
.venv/bin/muscle-p0 materials validate
.venv/bin/muscle-p0 runtime preflight \
  --profile p0/runtime/gpu-handoff.example.yaml --level repo
```

## GPU 到手后的入口

先把 [V100 或大显存 handoff 模板](runtime/README.md)复制到未跟踪的
`p0/private/gpu-handoff.yaml`，再运行：

```bash
infra/p0/prepare-gpu-host.sh p0/private/gpu-handoff.yaml
muscle-p0 materials plan
# 完成 checkpoint/license/image/benchmark freeze 后：
muscle-p0 runtime preflight --profile p0/private/gpu-handoff.yaml --level launch
infra/p0/run-first-wave.sh p0/private/gpu-handoff.yaml
```

固定模型源码和 checkpoint 获取说明见 [materials/models.yaml](materials/models.yaml)；首期按
`wave00-v100-interface → wave01-large-memory-smoke → wave02-repeatability-throughput` 推进。
V100 只批准 wave 00；Chai-1 和 Complexa/长 complex 使用 80GB-class。

全新工作目录复现可使用已提交的 `uv.lock`：`uv sync --extra dev --locked`。

本地 mock 只验证 orchestration，永远不计入 Gate T：

```bash
.venv/bin/muscle-p0 pilot plan \
  --conditions p0/pilot/smoke-conditions.jsonl
.venv/bin/muscle-p0 pilot run \
  --plan outputs/p0/pilot/plan.jsonl \
  --conditions p0/pilot/smoke-conditions.jsonl \
  --mock
.venv/bin/muscle-p0 ledger summarize --runs outputs/p0/pilot/runs.jsonl
.venv/bin/muscle-p0 gate report
```

真实 4-GPU 主机使用 `pilot run ... --workers 4`；runner 按 `gpu_index` 分组，保证同一 GPU
上的任务串行、不同 GPU 并行，并在每个 attempt 完成后立即持久化 ledger。

Benchmark source 已固定到 Git commit，可重复抓取和解析：

```bash
.venv/bin/muscle-p0 benchmark fetch
.venv/bin/muscle-p0 benchmark ingest
# 加入项目审核过的 RCSB JSONL 扩展集
.venv/bin/muscle-p0 benchmark ingest --rcsb-manifest /secure/rcsb-conditions.jsonl
.venv/bin/muscle-p0 benchmark freeze \
  --conditions outputs/p0/benchmark/source-conditions.jsonl \
  --sealed-output /secure/holdout-v1.age \
  --holdout-uri cos://PRIVATE_BUCKET/holdout/holdout-v1.age
```

固定的 Complexa + MotifBench 公共源当前产生 74 个去重 conditions；必须从经审计 RCSB manifest
补足至少 500 个，工具才允许 freeze。不得用 seed 或重复任务补齐。

七个官方 Git commit 已于 2026-08-31 固定并验证。真实执行前仍必须把七张卡片的
`checkpoint_sha256`、`container_digest`、许可快照和训练 cutoff 替换为下载/审核实测值，
并把 adapter image 固定到 `sha256` digest。

## Holdout

`benchmark freeze` 将 holdout JSONL 直接通过 stdin 交给 `age`，不在磁盘写明文。
密文应直接上传私有 COS；仓库只记录密文 URI、公开集哈希和 holdout 明文哈希。
项目发起人持有 age 私钥，工具和 Codex 都不代管密钥。
