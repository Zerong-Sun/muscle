# P0 六维验证与修复清单

验证日期：2026-08-31（Asia/Shanghai）

## 验证结论

| 维度 | 结果 | 验证摘要 |
|---|---|---|
| 需求完整性 | 通过（外部前置条件除外） | schema、七模型资料目录、adapter contract、benchmark、pilot、preflight、ledger、Gate 和云模板均已落地。 |
| 逻辑正确性 | 通过 | 修复冻结哈希、split 泄漏、Gate 交叉校验、成本账本一致性和 lineage 校验。 |
| 边界情况 | 通过 | 覆盖小 benchmark、重复输出、错误 manifest、unsupported、损坏输出、中断恢复和重试耗尽。 |
| 代码质量 | 通过 | Ruff、严格 Mypy、不可变输出、原子写入、内容寻址和锁定依赖均通过。 |
| 测试覆盖 | 通过 | 53 项测试通过，总覆盖率 81.05%，CI 门槛为 80%。 |
| 实际运行 | 通过（工程链路） | 738-case、7-model mock matrix 使用 4 workers 完成；5,166 candidates、360 trajectories；resume 0 重复。 |

真实 GPU、私有 holdout 和模型权重未在本机提供，因此不把工程链路通过解释为 Gate T 通过。

## 已修复清单

- [x] 修复 benchmark 哈希输入包含 computed field、落盘 JSON 不包含该字段导致的必然 hash mismatch。
- [x] 将 target、family、sequence cluster、structure cluster 构造成连通分量，避免桥接关系跨 split 泄漏。
- [x] benchmark freeze 增加输出预检、事务回滚、密文 SHA256 和外部 URI/source snapshot 校验。
- [x] Gate 同时核验 manifest、公开 JSONL 字节哈希、规模、holdout 和最新模型训练 cutoff。
- [x] 模型 commit、checkpoint、container digest 增加强格式约束，并校验 adapter digest 与模型卡一致。
- [x] 增加安全的 host environment secret 透传；缺少声明变量时在启动容器前失败。
- [x] 真实 GPU 证据必须同时包含非 mock GPU 类型、GPU count 和 GPU UUID。
- [x] 成本账本由 run ledger 重算并逐字段核对；陈旧或篡改账本直接判 Fail。
- [x] RunRecord 固化 commit、checkpoint、container、训练 cutoff 和许可快照，并校验 artifact 可读性与哈希。
- [x] resume 支持完整 orphan attempt 收养、partial attempt 保留、重复 attempt 拒绝和 secondary ledger 幂等补全。
- [x] pilot 增加按 GPU 分组的多 worker 执行，同一 GPU 串行、不同 GPU 并行，完成即持久化。
- [x] 七个 adapter 均增加 fixture 正规化和 unsupported batch 测试；补充损坏输出、秘密缺失及 Judge 隔离测试。
- [x] 腾讯云 CBS/COS 增加 `prevent_destroy`，数据盘格式化保留显式设备、容量和挂载状态保护。
- [x] 新增 locked fresh-environment 复现、wheel/sdist 构建、Terraform provider validate 和 Ansible syntax check。
- [x] 七个官方模型 repo 固定到 40 位 commit，实际 clone/checkout 并验证必要源码和许可证路径。
- [x] 新增 checkpoint 获取目录、确定性目录哈希、V100/80GB handoff、三层 preflight 和三阶段 wave。

## 实际验证记录

- `ruff check src tests`：通过。
- `mypy src/muscle_p0`：通过。
- `pytest --cov=muscle_p0 --cov-fail-under=80`：53 passed，81.05%。
- 全新 `uv.lock` 环境：依赖安装、静态检查和测试通过。
- 完整 mock pilot：738 runs，7 models，4 workers，0 failed；mock 指标未计入真实 Gate 成本。
- Resume：executed 0，candidate/trajectory 行数保持 5,166/360。
- DuckDB/Parquet round-trip：738 rows，通过。
- Terraform 1.8.5 + Tencent provider 1.83.27：`validate` 通过。
- Ansible：`syntax-check` 通过。
- Python 包：sdist 和 wheel 构建通过。
- Evidence index：所有列出 artifact 的 SHA256 均与文件一致。
- V100 wave 00 mock：20 runs、4 models、2 workers、0 failed；resume executed 0；mock 仍不计 Gate。
- 三阶段计划生成校验：wave 00/01/02 分别为 20/29/492 cases；30 个 P0/infra YAML 均可解析。
- 本轮 Terraform 1.8.5 + Tencent provider 1.83.27 在独立临时目录重新 `validate` 通过；Ansible Core 2.17.14 `syntax-check` 通过。
- `infra/p0/pre-gpu-release-check.sh` 端到端通过；V100/80GB repo preflight 均为 pass，Gate 外部阻塞按预期返回退出码 2。
- 全新 Python 3.11 环境安装、53 项测试和 wheel 构建通过；1 个 Notebook JSON、31 个 YAML、147 个内部链接通过。
- 待上传文件的私钥/API token 模式扫描未发现命中；高熵扫描结果均为已登记 commit/SHA 或测试夹具。

## 仍需外部资源关闭的 Gate 项

- 当前公开固定源只有 74 个有效 conditions，需补充至少 426 个经审计条目后才能冻结 benchmark v1。
- 七个真实模型的 code commit 已冻结；checkpoint、镜像 digest、训练 cutoff 和许可快照尚待云端安装/责任人审核后冻结。
- 尚无真实 80/96GB GPU pilot、真实 trajectory、重复性、成本和完整 lineage 证据。

因此最终 Gate T 保持 **FAIL**；这是预期且可审计的结果，不是待隐藏的测试失败。
