# 多环境蛋白质数据室 v0.6 查询与更新手册

2026 年 12 月 18 日的[本地库](../../../outputs/properties/v6/local/properties.duckdb)保留 v0.5 原始表，新增文献、处理组、物性、模拟、审计和回测视图。**新增题录不自动成为训练标签。** 首批文件以清单和 SHA-256 固定。后续批次按日期追加，校验通过后更新入口。无自动定时发布或外部上传。

[检索论文与附件](../../../evaluations/2026-12-18/v6/library.html) · [研究报告](../../../evaluations/2026-12-18/v6/README.md) · [release.json](../../../outputs/properties/v6/local/release.json)

**目录**　[查库](#query)　[数据边界](#levels)　[复核与恢复](#restore)　[增量更新](#update)　[归档与来源](#sources)

<a id="query"></a>

## 如何查询可比较的数据

从仓库根目录运行，直接读取已建好的 DuckDB。下例在本机查询明确处理组，不需要网络。

```bash
.venv/bin/python - <<'PY'
import duckdb
with duckdb.connect("outputs/properties/v6/local/properties.duckdb", read_only=True) as db:
    print(db.sql("""select pmcid, material, count(*) as arms
                    from v6_chem_treated group by 1,2 order by 1,2"""))
    print(db.sql("""select pmcid, title, co_mentions, condition_tables
                    from v6_extract_queue
                    order by co_mentions desc, condition_tables desc, pmcid limit 10"""))
PY
```

需要查看同处理组化学和功能读数时，以 `pmcid, material, arm` 三列关联。化学和功能分别为一对多，禁止直接相乘计算样本数。相同位点按测量方法、消化方法和分母区分。

```sql
SELECT p.pmcid, p.material, p.arm, r.method, r.site, r.raw_value, r.unit,
       r.denominator, p.sec_monomer_raw_pct, p.binding_pct, r.locator
FROM v6_three_readouts p JOIN v6_chem_readouts r USING (pmcid, material, arm)
WHERE p.role='treated' AND p.quality='reported' AND r.channel='chemical'
ORDER BY p.pmcid, p.material, p.arm, r.position_in_arm;
```

<a id="levels"></a>

## 哪些表可以一起使用

| 数据层 | 表或视图 | 使用限制 |
|---|---|---|
| 原件 | `v6_papers`、`v6_documents`、`v6_supplements` | 首批 171 篇、415 个主目录文件。最后一个视图汇总 244 份附件和主目录外 2 份补表，按 scope 识别来源 |
| 检索 | `v6_queries`、`v6_table_index`、`v6_extract_queue` | 检索式、正文表格位置、待复核队列。关键词同现不代表定量配对。首批题录保留入库状态，库内和网页另按 physics.csv 标记物性论文 |
| 化学与功能 | `v6_chemistry`、`v6_chem_readouts`、`v6_chem_treated`、`v6_three_readouts` | 主表 75 组。明确处理 23 组。三项读数 37 组，筛选明确处理后 20 组。限值保留关系符号。按月报告的时间不换算为小时 |
| 证据缺口 | `v6_proxy`、`v6_unmatched`、`v6_supplement_review` | 电荷峰代理、单侧读数、补表核对。不得补零或推测时点 |
| 压力 | `v6_physics`、`v6_md_series`、`v6_md_numeric`、`v6_md_summary` | 乳清蛋白混合物的实测、模拟原始时间序列、数值视图、与发表均值比对，严禁跨材料连接为监督对 |
| Tm | `v6_audit_papers`、`v6_audit_records`、`v6_s2_correction`、`v6_development_tm` | 仅最后一个视图按本轮规则筛出 240 行开发测量，tm_c 为统一来源的修订值 |
| 隔离 | `v6_hewl_quarantine`、`v6_papers.partition='reserved'` | 前者与旧验证亲本重叠。后者 4 篇只登记题录和文件，未提取结果。保留分区是使用约定，文件位于本地，未加密 |
| 评估 | `v6_folds`、`v6_structures`、`v6_transfer` | Tm 主分析筛选 cohort 为 screened_s2。跨材料结合任务独立报告，不能混合摄氏度和百分点误差 |

为保存原始格式，CSV 导入表的列采用字符串。计算前按列转换为数值，保留限值与原始分母。用 `v6_md_numeric` 读取数值，5 项螺旋计数异常标记为 `invalid_helix`。旧版表仍在库内，本次没有修改线上版本。

<a id="restore"></a>

## 如何核对原件并恢复缺失文件

本次 Python 3.11 工具环境已装在本地输出目录。迁移时先按[原数据库指南](../../README.md)准备基础环境和 v0.5 快照，再按[固定依赖](requirements.txt)恢复文献工具环境。所有命令从仓库根目录运行。

```bash
src=properties/sources/v6_literature
py=outputs/properties/v6/cache/env/bin/python
if [ ! -x "$py" ]; then
  .venv/bin/python -m venv outputs/properties/v6/cache/env
  "$py" -m pip install -r "$src/requirements.txt"
fi
"$py" "$src/maintenance.py" restore
"$py" "$src/measurements.py"
"$py" "$src/pressure.py"
.venv/bin/python properties/sources/v6_chemistry/verify.py --restore
PYTHONPATH=. .venv/bin/python evaluations/2026-12-18/v6/transfer.py
.venv/bin/python -m properties.literature
.venv/bin/python -m properties.literature --check
.venv/bin/python -m pytest tests/test_literature_v6.py
```

`restore` 逐项校验大小和 SHA-256，只下载缺失文件。已有文件不符、新文件与清单不符时停止。补充文件仅作资料，未执行宏或附件内程序。重跑核查脚本前若本地已有人工改动，应另存带日期的副本。审计和模型重算另见[开发集来源审计](../v6_audit/README.md)及[结构对照复算](../../../evaluations/2026-12-18/models_v6/README.md#s4)。

<a id="update"></a>

## 后续批次如何去重、追加和回滚

1. **每次更新前，数据维护人员核查旧来源。** 使用新的八位日期目录查询 PMC 标记。检查撤稿、开放状态、版本、DOI 与许可变化。若有变化，先核对原文和历史引用，隔离受影响的分析。使用同日缓存重试不会重复请求已成功的条目。
2. **完成题录筛查后，资料整理人员确定本批清单。** 沿用[检索式](queries.csv)与[筛选示例](selection_20261218.txt)，每行写主题代码和空格分隔的 PMC 纯数字编号。标题、标识、开放性与研究范围需复核。拟留出的材料在下载正文前放入 reserve 行。不得把所有检索命中直接转为训练数据。
3. **发布前，评估人员核对证据和分组。** 单篇文件缺失、同名 DOI、题名或 PMID 冲突、留出组进入正文索引均须先解决。论文追加与数值准入分开，新实验读数需另写带版本的提取规则、表号与核验测试。现有 75 组等数字是首批数据的回归约束。
4. **校验通过后，维护人员切换入口。** 建库程序在临时副本构建，输入不变时只核查。更新时旧库和清单保存在 `outputs/properties/v6/local/history/<原数据库摘要>/`。校验失败不替换旧库。若需回退，先校验历史目录中数据库与发布清单的一致性，以只读方式打开该副本，保留当前版本。

本机安装的 NCBI 文献工具位于下列目录。下一批使用新日期，避免覆盖首批。第一段先生成候选题录。

```bash
export NCBI_SKILLS="$HOME/.codex/plugins/cache/openai-curated-remote/life-sciences-literature/0.1.5/skills"
batch=$(date +%Y%m%d)
src=properties/sources/v6_literature
py=outputs/properties/v6/cache/env/bin/python
"$py" "$src/maintenance.py" refresh --snapshot "$batch"
"$py" "$src/search.py" "$batch"
"$py" "$src/screen.py" "$batch"
```

筛选后保存 `properties/sources/v6_literature/selection_YYYYMMDD.txt`。第二段下载、核验并更新。脚本对每个文件设置 210 MiB 上限，超出时保留失败状态，不写入已完成清单。检查后可调整本地资源上限并重试。资料库当前没有自动抓取订阅。

```bash
"$py" "$src/acquire.py" "$batch" &&
"$py" "$src/catalogue.py" "$batch" &&
.venv/bin/python -m properties.literature &&
.venv/bin/python -m properties.literature --check &&
.venv/bin/python evaluations/2026-12-18/v6/library.py --through "$batch"
```

<a id="sources"></a>

## 归档文件与来源

- [papers.csv](papers.csv)、[documents.csv](documents.csv)、[extras.csv](extras.csv)、[table_index.csv](table_index.csv)、[queries.csv](queries.csv)、[首批筛选清单](selection_20261218.txt)、[原件目录](../../../outputs/properties/v6/documents/20261218/)
- [search.py](search.py)、[screen.py](screen.py)、[acquire.py](acquire.py)、[catalogue.py](catalogue.py)、[maintenance.py](maintenance.py)、[建库脚本 literature.py](../../literature.py)、[增量校验测试](../../../tests/test_literature_v6.py)
- [measurements.py](measurements.py)、[sec.csv](sec.csv)、[hewl_quarantine.csv](hewl_quarantine.csv)、[md_check.csv](md_check.csv)、[pressure.py](pressure.py)、[physics.csv](physics.csv)、[化学读数核验说明](../v6_chemistry/README.md)
- [NCBI PubMed](https://pubmed.ncbi.nlm.nih.gov/)、[PMC 开放数据目录](https://pmc.ncbi.nlm.nih.gov/tools/cloud/)、[乳清蛋白物性表 1–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9689503/)、[压力模拟 S2 和 S3](https://journals.plos.org/plosone/article?id=10.1371%2Fjournal.pone.0255866)
