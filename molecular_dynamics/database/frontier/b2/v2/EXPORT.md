# B2 v2 结构交接｜缩幅后新增 203 个不重复候选

2026 年 12 月 29 日，五个开发域各用两个种子。缩幅组的 640 个提案中，**203 个通过几何筛查且坐标未重复，其中 55 个被选中短跑**。另交付两组共用的 197 条短模拟记录。两张表仅开放结构复核，未写回 A2 主表。这些数据不能证明发现了新稳态，也不能估计平衡占比、跃迁时间或力。[逐域、逐种子核算](results/2026-12-29_B2_002/export_audit.csv)

[去重依据](#dedup) · [回读坐标](#read) · [复算和来源](#sources)

<a id="dedup"></a>
## 哪些候选可以作为新增结构

固定组沿用 [v1 原提案](../v1/results/2026-12-29_B2_001/proposals.parquet)中的 mixed 池。326 个碰撞提案中，按方案只对四类方法的 300 个提案重试，另 26 个保持原状。257 个在较小振幅通过，合格数从 314 增至 571。重试中有 717 次碰撞和 117 次主链筛查失败，同一提案可失败多次。原拒绝原因见 `source_rejection_reason`，依次尝试的结果见 `trial_reasons`，空字符串表示该次成功。[缩幅规则](protocol.json) · [完整记录索引](results/2026-12-29_B2_002/frozen.json)

[提案表 proposals.parquet](results/2026-12-29_B2_002/proposals.parquet)先按结构域，再按 Cα 坐标原始字节的 SHA-256 查重。依次检查 A2 登记的 internal 候选、B2 v1 两个完整池和本轮，优先指向最早通过筛查的记录。此规则只识别逐字节相同的坐标。

| 最终判定 | 提案数 | 读取方式 |
|---|---:|---|
| 新增且合格 | 203 | 取 `valid_structure=true` |
| 合格但重复 | 368 | 314 个原有合格提案和 54 个本轮重复，沿 `duplicate_of` 读取 |
| 仍有碰撞 | 69 | 沿用原坐标，与历史失败记录也重复，保留碰撞主因 |

因此 437 个重复已包含 69 个碰撞。仅用 `eligible` 会重复计算。五域的新增合格数分别为 1ha8A00 32 个、1kloA01 31 个、1kwgA03 53 个、1e8rA00 43 个、1gcyA02 44 个。[逐组核算](results/2026-12-29_B2_002/export_audit.csv)

<a id="read"></a>
## 怎样回读两组共用的短模拟

[segments.parquet](results/2026-12-29_B2_002/segments.parquet)中，固定组独用 67 条，缩幅组独用 72 条，另有 58 条共用。共 197 条，1,375 帧，未发生运行失败。按准备后全原子坐标摘要去重为 186 个起点。每组 400 个策略名额可复用同一分支，不能按名额重复计费。重启复验另计。

- `data_path` 和 `run_log` 相对[实验目录](results/2026-12-29_B2_002/)。从提案池 NPZ 用 `xyz[offset, ca]` 取单个 Cα 构象，索引从 0 开始。短模拟读取 `ca_xyz`，`placed` 是准备后的全原子起点。单位均为 nm。全原子轨迹 `xyz` 按单精度保存，Cα 数组为双精度，已核对转换后的逐帧一致性。
- `selections` 保留两组的策略、名额类型、顺序和步数。用 `arm` 区分组别。每 20 步保存一次，步长 0.002 ps。共用时按各策略的 `steps` 取相应前缀。每条实跑仅记一笔成本。
- 提案的 `parent_id` 指 v1 原提案。短模拟优先指向固定组，只有缩幅组使用时指向 v2 提案。两组编号见 `fixed_id` 和 `scaled_id`。短模拟独立检查几何，父提案重复不撤销新轨迹的结构资格。
- 保留 `source_split=development`，沿母体继承 `split=regression`、家族及拓扑。1gcyA02 与 1kwgA03 同属一个超家族，须一起留出。未知条件保持空值。时间步只标注保存位置，`valid_time`、`valid_population`、`valid_force` 全部关闭。[A2 证据约定](../../a2/v1/RECORD.md#fields)

<a id="sources"></a>
## 如何复算并核对原件

在仓库根目录执行。第一条复算命令写入空目录。测试另用临时目录重建并核对交接表、祖先、坐标索引和失败处理。无需启动模拟。

```sh
v2=molecular_dynamics/database/frontier/b2/v2
.venv/bin/python -B "$v2/export_b2.py" "$(mktemp -d)"
.venv/bin/python -B -m pytest -p no:cacheprovider -q "$v2/test_export_b2.py"
```

- [export_b2.py](export_b2.py) · [test_export_b2.py](test_export_b2.py) · [setup_b2.py](setup_b2.py) · [handoff.py](../v1/handoff.py)
- [A2 主表 records.parquet](../../a2/v1/results/2026-12-29/run-01/records.parquet) · [历史 pools.npz](../../internal/results/pools.npz) · [母体 conformations.npz](../../internal/results/conformations.npz) · [原始 PDB](../../internal/data/) · [v1 初始坐标](../v1/inputs/) · [v1 文件指纹 SHA256SUMS](../v1/SHA256SUMS)
- [缩幅与筛选 frozen.json](results/2026-12-29_B2_002/frozen.json) · [入选记录与短模拟 physical.json](results/2026-12-29_B2_002/physical.json) · [复用规则 simulate.py](simulate.py)
