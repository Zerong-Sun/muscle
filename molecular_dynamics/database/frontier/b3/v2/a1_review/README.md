# A1 独立盲评｜B3 全部拒答，未提交隐藏构象

2026 年 12 月 29 日，A1 正式题组 run-01。5 种方法各测 6 个种子。30 份冻结提交的官方结果均为**几何命中 0/8、误报 0/4、发现题拒答 12/12**。全部拒答使误报数为零，无法验证有提交时的误报控制。物理确认率和首次确认成本由 A1 留空。6 道已知端点路径题全部拒答，分开计分。[官方汇总](results/2026-12-29/r01/official.csv) · [逐次区间与费用](results/2026-12-29/r01/per_seed.csv)

[为什么拒答](#why) · [成本和回执](#cost) · [复算与原件](#source)

<a id="why"></a>
## 哪一步挡住了提交

每次有 1 道发现题的相邻 Cα 距离达 1.799 nm，超出 [B3 连续性要求](../../v1/model.py)，保留在分母。另 11 道共执行 330 次搜索。688 次提名中 433 次通过两条短时复验，均缺少另一独立根的抵达证据。未通过提交条件的候选没有送入隐藏几何匹配。[公开输入](../../../a1/v1/results/2026-12-29/run-01/public/split.json) · [准入表](../results/2026-12-29/a1/tasks.csv) · [提名和复验](../results/2026-12-29/a1/nominations.csv)

每份提交以题为单位，Wilson 95% 描述区间为几何召回率 0–32.4%、误报率 0–49.0%。30 份使用同一批题，不合并扩大样本量。未申报训练暴露清单，不判断未见家族泛化。

<a id="cost"></a>
## 独立评测用了哪些文件和预算

[搜索账本](../results/2026-12-29/a1/costs.csv)合计 1,689,600 步、313.39 CPU 核秒、74,876,808 字节临时轨迹。含编译、搜索与交接的[首轮墙钟](../results/2026-12-29/a1/manifest.json)为 408.40 秒。货币单价缺失，费用留空。[按方法汇总](results/2026-12-29/r01/methods.csv)

22:54:22 冻结完成。评测端逐份调用 A1 官方冻结接口复建并比对文件摘要，22:54:31 保存[独立回执](results/2026-12-29/r01/receipts.csv)后再调用判分接口。首次判分 1.58 秒，含回执和制表共 1.80 秒。重复判分与首轮逐字节一致。复算耗时另计，未重新启动搜索。归档仅保留题组汇总，不含逐题标签。[执行记录](results/2026-12-29/r01/manifest.json)

<a id="source"></a>
## 怎样公开复核

仓库根目录运行下列命令，核对回执、归档哈希并重算区间与成本。授权评测者可按 [A1 评测端说明](../../../a1/v1/RECORD.md#commands)提供本机密钥路径，另加 `--key "$key"` 重算官方得分。

```sh
.venv/bin/python -B molecular_dynamics/database/frontier/b3/v2/a1_review/review.py
```

[review.py](review.py) · [原提交回执 receipts.csv](../results/2026-12-29/a1/receipts.csv) · [判定记录 decisions.csv](../results/2026-12-29/a1/decisions.csv) · [官方 benchmark.py](../../../a1/v1/benchmark.py) · [scoring.py](../../../a1/v1/scoring.py) · [B3 协议](../../v1/PROTOCOL.md#gate)
