# 第三阶段修复清单｜80 次决策复算一致，全流程成本仍缺凭证

2026 年 12 月 26 日，核查对象为四组评价程序和已封存的历史记录。**修复后 80 次决策与原回执逐项一致，20 项四组对照均在评价预算内。** 软件核查通过。全流程等预算合格数和新增独立确认数仍为 0。[复算结果](verification/complete.json) · [验收规则](../phase2/README.md#acceptance)

[六项核查](#fixes) · [实跑结果](#results) · [待核证据](#limits) · [复核与来源](#sources)

<a id="fixes"></a>

## 六个方面发现了什么，如何确认修复有效

| 检查项 | 问题 | 修复与验收结果 |
|---|---|---|
| 需求完整性 | 原回执已封存，无法在保留原件的同时重新执行并比对四组结果。 | 已修复。[执行程序](execute.py) 只接受新目录。新旧记录分开保存，逐项对照任务、组别、输入和决策。完整成本仍待核。 |
| 逻辑正确性 | 原程序没有单列超限任务。仅据成功执行次数容易高估有效对照数。 | 已修复。[核查程序](audit_run.py) 复算入选和并列结果，按实耗复核超限标记。模拟一组超限时，整项四组退出预算内统计，保留其余 19 项，未重试。 |
| 边界情况 | 原版接受了长度为 32 的字符串、空白编号、布尔概率和额外结果字段。浮点舍入还可能使零概率项入选。 | 已修复。[输入校验](worker.py) 限制字段、类型和范围，拒绝重复键及非法数值。按实际概率总和定位区间，测试覆盖尾部零概率和临界值。 |
| 代码质量 | 程序版本与原始封存文件关联不清，异常退出后可能留下不完整的记录。 | 已修复。保留[原程序摘要](history/v3.1/SHA256SUMS)，执行前后核对文件，验证完整回执后才写完成记录。[中断、截断、计时异常与覆盖测试](test_execution.py) 均通过。 |
| 测试覆盖 | 仓库默认测试未收集评价目录内的五套测试，且多处模块同名。 | 已修复。[默认测试入口](../../../tests/test_evaluation_snapshots.py) 分进程运行各套测试，核对现行和历史摘要，并在临时目录完整复算。第三阶段执行测试由 9 项增至 15 项。 |
| 实际运行结果 | 仅核对旧回执无法检验修复后重新执行的结果。 | 已复跑。[80 份新回执](verification/receipts.jsonl) 均能匹配原决策。原计时和正式验收状态保持不变。 |

<a id="results"></a>

## 复算能支持哪些结论

本次使用 Python 3.11.5，在 macOS arm64 上对 20 个任务条件组合分别启动四个独立进程。每次评价的 CPU 时间上限为 1 毫秒，实测峰值为 226 微秒。原版、静态、动态、联合四组各运行 20 次，CPU 合计依次为 1.463、1.548、1.488、1.751 毫秒。复算计时受机器负载影响，原报告的经济性判断仍以首轮记录为准。[运行环境](verification/start.json) · [复算计时](verification/receipts.jsonl) · [首轮计时](accounting.csv)

核查仍支持[原有解释](README.md#path)。320 次配对中，159 次分数改变，130 次没有改变加权方向，其余 29 次均未改变当步首选。联合评价仅在 20 项中的 1 项改变最终选择，该项历史残活均值低 32 个百分点。[逐项差值](effects.csv)只覆盖已有读数。20 项来自 5 个来源，重复执行不增加独立证据。

在仅包含待提交文件的副本中运行仓库测试，**782 项通过，58 项跳过，另有 11 个子测试通过**。跳过项依赖未安装的本地归档、模型或外部数据。五套评价测试共 44 项，由默认测试中的五个入口调用，不再与 782 相加。覆盖率为 81%，统计范围仅为 `muscle_p0`，门槛为 80%。[测试入口](../../../tests/test_evaluation_snapshots.py) · [仓库检查配置](../../../.github/workflows/p0-ci.yml)

<a id="limits"></a>

## 哪些证据仍待核实

- **全流程预算未通过。** 本轮只核对匿名历史输入的评价开销，10 项使用历史输出，另 10 项使用归档分布的统计抽样。项目负责人在正式验收前核对各组同硬件的完整成本记录。凭证缺失期间保留 `full_budget_confirmed=false`。
- **独立确认仍为 0。** 评估负责人在正式统计前核对实测揭示前的名单记录和来源独立性。历史复算无法补证锁定时间，B04、B05 继续封存，`release=false`。[项目计划](../../../prd/project_review.md#plan)
- **复核范围。** 本次提交包含回放所需的历史快照。历史说明中涉及的本地生成脚本和原始输出未全部纳入，未重新运行生成模型。

<a id="sources"></a>

## 如何复核本次结果

在本目录用 Python 3.11 运行 `python3 -B audit_run.py --repeat verification`，再运行 `python3 -B -m unittest test_execution`。若要独立复算，使用 `python3 -B execute.py --output repeat-local`，目标目录须尚未创建。运行中断时保留已有日志，缺少完成记录的目录不计入成功运行。

- 原件见 [before.json](before.json)、[receipts.jsonl](receipts.jsonl)、[sealed.json](sealed.json) 和 [history/v3.1/SHA256SUMS](history/v3.1/SHA256SUMS)。原清单中的未变文件仍在本目录，旧版测试另存为 [test_execution.py.txt](history/v3.1/test_execution.py.txt)。
- 修复版见 [execute.py](execute.py)、[worker.py](worker.py)、[audit_run.py](audit_run.py)、[test_execution.py](test_execution.py) 和 [SHA256SUMS](SHA256SUMS)。
- 复算凭证见 [verification/start.json](verification/start.json)、[verification/receipts.jsonl](verification/receipts.jsonl) 和 [verification/complete.json](verification/complete.json)。
