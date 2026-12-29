# G　耐受窗口查询方法

2026-12-29。40 个回调组中，仅对 Hong 表 1 的 10 组配置演示阈值。3 组通过，7 组失败，其他 30 组未配置阈值。15 个验收案例全部符合预期。复核前后 55 次回放判定一致。

[运行](#run) · [规则与结果](#result)

<a id="run"></a>
## 如何查询？

在项目根目录使用 Python 3.11 或以上版本。最后一项需要本地 A 的逐项实测记录。

```sh
g=evaluations/2026-12-29/ph_window_runs/G
OUT=$(mktemp -d)
.venv/bin/python "$g/window.py" --query '{"study":"Hong_2025","material":"DENO","exposure_ph":3.4,"hours":1,"stage":"post_return","min_recovery_pct":90,"composition":"SEC_aggregate_pct","op":"le","composition_limit_pct":5}'
.venv/bin/python "$g/window.py" --out "$OUT"
.venv/bin/python -m pytest "$g/test_window.py"
.venv/bin/python "$g/forward.py" --out "$OUT"
```

示例结果为通过。改成 3.45 时实测未知。pct 指百分数，时间为小时，空白回调延迟不等于零。查询按阶段、时间和分离步骤检查上下文，缺省条件仅在匹配唯一时沿用。参照类型、批次和配方需要精确匹配。未支持的筛选字段返回未知。仅认定上述两张回调表的默认阶段，其余记录需显式给出阶段。

<a id="result"></a>
## 为什么缺组分仍能判失败？

先核匹配唯一性和参照，再分别检验有效必需项。回收率已低于下限时，即使缺组分也判失败且显示缺项。全部必需项有效且通过才放行。超百的回收指标不能用于通过。单体和聚集体不相互换算。留出时排除冲突、超界和不可用指标，真值缺失单列。有复核表时以复核标记为准。本轮 35 项自动测试均通过，含 10 项条件和质量标记回归测试。未修改旧酶活接口。

[案例输入](../../../../prd/alkali/ph_window_tasks/inputs/G_checks.csv) · [代码](window.py) · [测试](test_window.py) · [留出与误差](baselines.md) · [交接](handoff.json)。本地 observed_windows.csv 为 40 个原组，case_results.csv 为 15 条判定，均不参与拟合。[Siegmund 表 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407640/#t0003) · [Hong 表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12736099/#pharmaceuticals-18-01846-t001)。
