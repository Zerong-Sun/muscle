# 耐碱评分统计库的只读查询与重建

这两份数据库收录同一批统计表。查询历史成绩时，先用 [data_overview](benchmark/data/overview.csv) 对照来源等权和全部合并两种口径。七个来源的 2,837 次比较中，固定参数在来源等权时得分最高，四项等权在全部合并时得分最高。迁移示例单独存表，损失单位随测量指标变化。

[只读查询](#只读查询) · [字段和单位](#字段和单位) · [重建与验收](#重建与验收) · [原件与来源](#原件与来源)

## 只读查询

从本说明所在目录运行下列 Python 代码。使用 [evaluation.sqlite](archive/evaluation.sqlite) 只需 Python 标准库。使用 [evaluation.duckdb](archive/evaluation.duckdb) 时，复用同一段 SQL 并换用下方连接方式。两份文件任选其一，切勿合并计数。

```python
import sqlite3
from contextlib import closing

sql = """
SELECT aggregation, method, sources, n,
       ROUND(100 * weighted, 2) AS weighted_pct,
       ROUND(loss, 3) AS loss_pp
FROM data_overview
WHERE scope = 'all' AND aggregation IN ('source_mean', 'all_pairs')
ORDER BY aggregation, method
"""
with closing(sqlite3.connect("file:archive/evaluation.sqlite?mode=ro", uri=True)) as db:
    print(*db.execute(sql).fetchall(), sep="\n")
```

```python
import duckdb

with duckdb.connect("archive/evaluation.duckdb", read_only=True) as db:
    print(*db.execute(sql).fetchall(), sep="\n")
```

预期返回六行。固定参数 `fixed` 的差距加权一致率在 `source_mean` 下为 74.97%，在 `all_pairs` 下为 71.74%。两行使用相同的比较集合，差别来自各来源在总分中的权重。数据见 [overview.csv](benchmark/data/overview.csv)。

## 字段和单位

| 查询目的 | 选择的表 | 关键字段 |
|---|---|---|
| 查方法和指标含义 | [methods](tables/methods.csv)、[metrics](tables/metrics.csv) | 方法用 `code` 检索，评分指标用 `metric` 检索。`formula` 为公式，`unit` 为单位，`reading` 说明如何解读 |
| 对照不同汇总方式 | `data_overview` | `scope` 为统计范围。`source_mean` 先在来源内计分再取平均。`all_pairs` 合并计数与差距后再算。`applicant_mean` 先在申请人组合内平均，再对组合等权 |
| 追溯每个来源 | `data_sources`、`evidence_sums` | `source` 为来源标识。`n` 为保留比较次数。`correct`、`tied`、`wrong` 分别为排对、预测并列、排反次数 |
| 核查差距界值 | `data_margins` | 实测差距严格超过 `margin` 的比较才保留。`pair_coverage` 为保留次数占比，`gap_coverage` 为保留差距总量占比 |
| 核查不确定性 | `data_intervals`、`data_reading_error` | 前者报告整来源重抽样的差值区间。后者给出读数偏移假设下的上下界。两者的 `lower`、`upper` 含义不同 |
| 区分外推与复用 | `data_transfer`、`xylanase_sources`、`xylanase_summary` | 第一张表留出整项研究单独核查。后两张表使用另一指标，按 `endpoint`、`unit` 和 `method` 识别适用范围 |

在 `data_overview` 中，`equal` 表示四项等权，`fixed` 表示固定参数，`simple_count` 表示简单计数。`ordinary` 为每次比较等权的一致率，`weighted` 按实测差距加权。两者均为 0 到 1 的比值，并列按半分计算。

`loss` 表示每次选择平均损失的实测差距。历史保留率的单位为百分点。木聚糖酶示例的单位为自然对数值，见 [xylanase_summary.csv](tables/xylanase_summary.csv)。分母为零时保留 `NULL`。SQL 的 `AVG` 会跳过空值，核对完整来源时要同时检查有效来源数。详细定义见 [统计判据](benchmark/criteria.md)。

## 重建与验收

先保留原目录和三组 CSV。使用 Python 3.10 或更高版本，验收环境为 Python 3.11.5 和 DuckDB 1.5.5。从本说明所在目录运行，第一条命令仅在缺少依赖时需要。

```sh
python3 -m pip install duckdb==1.5.5
python3 -B build_db.py --verify archive
python3 -B build_db.py rebuilt
python3 -B build_db.py --verify rebuilt
```

[build_db.py](build_db.py) 从脚本所在位置查找输入。重建时指定一个尚不存在的输出目录，例如 `rebuilt`。程序拒绝覆盖已有目录。若仅查看现有库，使用 `--verify` 即可核验，不会写入。

| 输入目录 | 生成的表名 | 示例 |
|---|---|---|
| [benchmark/data](benchmark/data/) | `data_` 加文件名主体 | `data_overview` |
| [benchmark/evidence](benchmark/evidence/) | `evidence_` 加文件名主体 | `evidence_sums` |
| [tables](tables/) | 保留文件名主体 | `xylanase_summary` |

[inventory.csv](archive/inventory.csv) 每张表一行。`table_name` 和 `source_csv` 对应表名与相对路径，`sha256` 对应 CSV 原始字节的 SHA-256，`rows` 和 `columns` 为数据行数与列数，`column_types` 以 JSON 记录各字段类型。

程序将空字段写为 `NULL`，将标识、保留前导零的编码和混合字段保留为文本。整数与小数分别使用 `BIGINT` 和 `DOUBLE`。重建后会重新读取源文件和清单，以只读方式逐库核对表名、列序、类型、记录数和类型转换后的全部值。重复记录按出现次数核对，不依赖查询返回顺序。SQLite 另做完整性检查。验收只核对归档内容，如需复算统计量，请按[历史复算说明](benchmark/README.md)操作。

## 原件与来源

- [overview.csv](benchmark/data/overview.csv)、[sums.csv](benchmark/evidence/sums.csv) 和 [criteria.md](benchmark/criteria.md) 记录 2026 年 12 月 20 日历史重评的结果、汇总计数和判据。
- [provenance.csv](benchmark/evidence/provenance.csv) 记录上游原件在原项目内的路径与摘要。迁移时保留该表即可追溯来源。重建查询库无需逐条原始观测。
- [methods.csv](tables/methods.csv) 与 [metrics.csv](tables/metrics.csv) 汇总方法和评价指标的定义。
- [xylanase_sources.csv](tables/xylanase_sources.csv) 与 [xylanase_summary.csv](tables/xylanase_summary.csv) 给出迁移示例的分来源和汇总统计。
- [build_db.py](build_db.py) 只导入上述三个目录中的 CSV，完整文件列表以 [inventory.csv](archive/inventory.csv) 为准。
