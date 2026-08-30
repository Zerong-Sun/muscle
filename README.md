# Muscle

Muscle 是一个面向下一代蛋白质设计模型的研发规划仓库。目标不是笼统地“训练一个更大模型”，而是在明确的任务、数据、算力和实验约束下，建立可验证、可并行、可逐步升级的蛋白质设计系统。

## 当前结论（2026-08-30 重构）

本轮项目范围固定为 **Route 03–10**。Route 00、01、02 不立项、不训练、不占用预算；对应目录仅作为历史构想归档。Teacher cache、统一 I/O、冻结 benchmark 和成本日志属于实验支持，不是需要先训练的独立路线。

“best model” 必须先限定比较面。第一阶段建议把目标定义为：

- 在 novel-target binder 与 motif scaffolding 上，计算指标达到或超过公开强基线；
- 在独立 verifier、时间切分和低同源切分上保持优势；
- 最终以湿实验 hit rate、亲和力、表达和稳定性确认，而不是只优化单个计算 proxy；
- 同时保留 inverse folding、unconditional co-design 等通用能力，量化 generalist tax。

推荐执行顺序：

1. Route 04（过程价值）、Route 07（几何黑箱优化）、Route 08（自适应多保真）并行做首批 PoC。
2. Teacher 许可、轨迹产量和独立裁判通过准入后，启动 Route 03 competence distillation。
3. Route 05 仅在 Route 03/04 的能力路由与过程价值成立后扩规模。
4. 有稳定实验吞吐后启动 Route 06；有 5–20 个可比 campaign 后启动 Route 09。
5. Route 10 独立做小体系理论 PoC，不阻塞主线。

## 文档入口

- [Route 03–10 创新项目路线图（当前决策入口）](prd/09-Route03至10创新项目路线图.md)
- [Route 03–10 研发时间、资源与里程碑执行规划](prd/10-Route03至10研发时间资源与里程碑规划.md)
- [Teacher 模型、Baseline 与独立裁判注册表](prd/08-Teacher模型与Baseline注册表.md)
- [路线选择矩阵](prd/01-路线选择矩阵.md)
- [统一评估框架](prd/02-统一评估框架.md)
- [训练时长与算力估算](prd/03-训练时长与算力估算.md)
- [并行执行方案](prd/04-并行执行与阶段门.md)
- [技术资料与证据](prd/05-技术资料与证据.md)
- [Route 03–06 技术路线综述](prd/06-Route03至06技术路线综述.md)
- [2026 创新路线总规划（历史范围，已被新路线图取代）](prd/07-2026创新路线总规划.md)
- [路线目录](routes/README.md)

## P0 Teacher Readiness 工具链

仓库现在包含可执行的 Gate T 控制面：不可变 schema、Teacher/Judge 注册表、benchmark 冻结、
七模型命令适配器、pilot 计划与恢复、DuckDB/Parquet 成本台账、腾讯云部署模板和证据报告。
入口见 [P0 README](p0/README.md)。

当前模型 commit、checkpoint、容器 digest 和真实 GPU pilot 尚未由云端环境冻结，因此 Gate T 必须
保持 `NEEDS_REVIEW`；本地 mock 结果不会计入 Gate。

原有规划文档和 Route 00–02 目录保留在仓库中，作为本轮拆分与收敛的历史输入，不代表当前执行范围。

## 重要边界

- 所有工期和算力均为规划估算，不是论文披露的固定成本。
- 估算默认使用 H100 80GB 等效算力；正式预算必须通过 1% 数据和短序列 pilot 校准。
- 不把同一个模型同时当训练 teacher、主要筛选器和最终裁判。
- 任何进入训练的数据都必须保留来源、许可证、版本、时间戳和同源簇信息。
