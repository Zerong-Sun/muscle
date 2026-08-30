# P0 Teacher Readiness

本目录是 Gate T 的版本化控制面。公开 manifest、模型卡、schema 和证据报告可以进入 Git；
checkpoint、原始 trajectory、运行输出、云凭据、holdout 明文和解密密钥禁止进入 Git。

## 快速开始

```bash
python3.11 -m venv .venv
.venv/bin/pip install -e '.[dev]'
.venv/bin/muscle-p0 registry validate
.venv/bin/muscle-p0 doctor
.venv/bin/muscle-p0 registry export-schema
```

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

真实执行前必须把七张卡片的 `commit`、`checkpoint_sha256`、`container_digest`、许可快照
和训练 cutoff 替换为实测值，并把 adapter image 固定到 `sha256` digest。

## Holdout

`benchmark freeze` 将 holdout JSONL 直接通过 stdin 交给 `age`，不在磁盘写明文。
密文应直接上传私有 COS；仓库只记录密文 URI、公开集哈希和 holdout 明文哈希。
项目发起人持有 age 私钥，工具和 Codex 都不代管密钥。
