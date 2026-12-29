# H　独立验收与复算

[评测结论](decision.md) · [冻结预案](protocol.md) · [可复算脚本](check.py) · [检查记录](checks.json) · [交接](handoff.json)

预案在首轮 G 运行前提交到研究分支，版本为 9e3396a。已知的历史表没有被视为盲测。本地项目根目录执行 `.venv/bin/python evaluations/2026-12-29/ph_window_runs/H/check.py --out "$OUT"`。需要 A 与 D 的原表、E 的重叠清单、G 的两个诊断和本地附件。脚本独立重算两种估计与误差，不导入 G 的预测实现。split_manifest.csv 按任务、折和原记录展开。not_evaluable 仅作隔离登记，train 和 test 仅用于内部诊断。
