# B1 第六轮｜扩大到蛋白编号检索后，仍缺两组独立轨迹

2026-12-31，按结构域 1kwgA03、结构编号 1KWG 和蛋白编号 O69315 检索公开来源，并对当前工作区的归档做格式核查。**320 K 和 348 K 各新增 0/3 条。** 一项额外研究确实使用了 1KWG，但温度、体系和时长均不符合条件。未找到原平衡末态，未启动替代模拟。仍保留连续坐标。

[公开来源](#sources) · [本地复查](#local) · [后续接收](#next) · [复算记录](#replay)

<a id="sources"></a>
## 扩大检索后哪些来源仍不合格

| 范围 | 核查结果 |
|---|---|
| [MDRepo 按蛋白查找](https://mdrepo.org/api/v1/simulation_list?search=O69315) | 10 条中 A02、A03 各五条。结构域直查五条均为已知温度。核对[上轮文件摘要](../v5/results/2026-12-31/mdrepo.csv)，未出现原库以外的运行。 |
| [1KWG 酶与底物复合物研究，方法和表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6637243/) | 表 1 的 1KWG 行列出 20 和 100 ns。论文使用 300 K 恒温恒压生产模拟，体系带有底物。与原单域、温度和连续生产长度均不符。 |
| [OpenAlex](https://api.openalex.org/works?search=1kwgA03) | 域名仅命中 [Ensemble-IF](https://arxiv.org/pdf/2612.08313#page=15)，另行平衡的问题见[第四轮](../v4/README.md#sources)。结构编号查询扩大到 32 条，蛋白编号另有 6 条。部分属于同名或无关记录。 |
| [BioStudies](https://www.ebi.ac.uk/biostudies/api/v1/search?query=1kwg) 与 [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=1kwg&format=json) | 分别返回 16 和 14 条结构编号记录。对 BioStudies 的 16 个文献编号另取全文，首次可解析 7 篇，BioC 补回 2 篇。9 篇均无完整域名或 mdCATH 字样。其余 7 篇限流或解析失败，未列为已排除。[首次记录](results/2026-12-31/fulltext.csv) · [补查](results/2026-12-31/bioc.csv) |
| 其他数据目录 | DataCite 两次超时后复查，三个标识均为零。Zenodo、Figshare、Dryad 和 Hugging Face 的标识直查均为零。Dataverse 三个标识两次均返回 429，结果未知。 |

[首批请求](results/2026-12-31/queries.csv)覆盖 10 个来源、30 组查询。[补查](results/2026-12-31/retry.csv)后有 27 组取得响应内容。各来源重叠，检索条数不可相加为独立运行数。目录没有命中不代表库内没有此文件。例如[上轮 Zenodo 清单](../v5/README.md#archives)已发现原始数据未随包分发。[首批题名与编号](results/2026-12-31/records.csv) · [补查结果](results/2026-12-31/additional.csv)

<a id="local"></a>
## 其他在研目录是否包含可接收的副本

北京时间 23:39 的[工作区盘点](results/2026-12-31/local.csv)排除版本库、依赖、私有目录和符号链接。84 份 manifest.json 中 6 份提到本域，来自 B3、B4/C1/C2 和 D1。均缺少[接收模板](../v2/intake/manifest.template.json)要求的字段组合。

路径含 1kwgA03 的 117 个 NPZ 中，B2 占 99 个，B4/C1/C2 占 15 个，其余三个分属 B1、内部研究与评估。只读数组头，均无 400 × 799 × 3 的坐标数组，且没有符合三字段要求的文件。[按目录统计](results/2026-12-31/schema.csv)可核对。唯一 HDF5 与已回放原件的 SHA-256 相同。未发现带域名的重启文件。没有域名或使用自定义文件名的存储不能通过这次扫描排除。

<a id="next"></a>
## 下次什么证据能触发计算

统计物理组先核对可追溯到原生产批次的全体系平衡末态与配套参数，或接收同一温度下三条独立运行。按[原接收条件](../v2/intake/README.md#input)验证独立初速或随机流、运行日志及首 400 个相隔 1 ns 的连续生产帧。单温资料齐备后一周内复验再访、尺度分离及边界稳定性。缺件时不使用旧副本切片、衍生结构或重新平衡的轨迹补数。[索取说明](../v4/REQUEST.md)仍未对外发送。

<a id="replay"></a>
## 怎样复核检索与盘点

Python 3.11，使用 requests 和 NumPy。以下命令在本目录执行，ROOT 指向待查工作区根目录。请求时间、索引、服务状态和在研文件数均可能改变。

```sh
w=$(mktemp -d)
python search.py "$w/recheck"
python followup.py "$w/recheck"
python publications.py "$w/recheck"
python bioc.py "$w/recheck"
python local.py "$ROOT" "$w/recheck/local.csv"
python schema.py "$ROOT" "$w/recheck/schema.csv"
```

[search.py](search.py) · [followup.py](followup.py) · [publications.py](publications.py) · [bioc.py](bioc.py) · [local.py](local.py) · [schema.py](schema.py) · [上轮原库历史](../v5/README.md) · [早期重启检查](../v4/README.md#restart)
