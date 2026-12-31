# B1 第七轮｜补查七篇文献和两份旧归档，仍缺两温度独立轨迹

2027-01-01，继续查找 mdCATH 的 1kwgA03 全体系平衡末态或合格长轨迹。**320 K、348 K 各新增 0/3 条。** 七篇文献均补齐索引记录，三篇可直接解析正文。Harvard Dataverse 仍限流，替代索引未发现符合条件的存档。未启动模拟，保留连续坐标。

[上轮缺口](#retry) · [新增检查](#archives) · [后续验收](#next) · [复核与来源](#sources)

<a id="retry"></a>
## 上轮限流和解析失败的来源核实到哪一步

- [上轮未解析的七篇](../v6/results/2026-12-31/bioc.csv)均在 [Europe PMC 索引](results/2027-01-01/literature.csv)查到，发表于 2011–2024 年。七篇均命中结构编号，仅 PMC8862438 命中分子动力学短语，未命中完整域名、蛋白编号或 mdCATH。其[可见段落](https://pmc.ncbi.nlm.nih.gov/articles/PMC8862438/)引用其他蛋白研究，未提供本域独立轨迹的证据。
- [直接正文复查](results/2027-01-01/articles.csv)补回 PMC11677235、PMC3792669、PMC7832830。另四篇自动请求返回浏览器检查页，欧洲站全文接口返回 500。另从可见资料查到 [PMC3391139 表格](https://pmc.ncbi.nlm.nih.gov/articles/PMC3391139/)将 1KWG 列作结构参照，[PMC5743082 的论文方法](https://backend.orbit.dtu.dk/ws/portalfiles/portal/140386872/J._Biol._Chem._2017_Viborg_jbc.M117.792598.pdf#page=9)用它做分子置换。这四篇均未完成全文及附录穷查。
- [Harvard Dataverse 原接口](results/2027-01-01/indexes.csv)分别查 1kwgA03、1kwg、O69315、mdCATH，仍为 429。[核实 DataCite 客户端](results/2027-01-01/check.csv)对应 Harvard Dataverse，按客户端及 [10.7910 前缀](results/2027-01-01/datacite.csv)复查。前缀下 O69315 首次 500，[重试](results/2027-01-01/extra.csv)后两组检索四词均零命中。仅限 DOI 元数据，无法排除未注册或包内未索引文件。[荷兰 Dataverse](results/2027-01-01/dataverse.csv)为另一目录，四词均无命中。

<a id="archives"></a>
## 哪些归档可能有额外生产文件

| 检查对象 | 结果与边界 |
|---|---|
| [原作者仓库](https://github.com/compsciencelab/mdCATH) | 两条[公开分支、189 次提交和 71 个历史路径](results/2027-01-01/git.csv)中无匹配的本域、重启、平衡或轨迹文件名。匿名接口 403，改用已登录的 GitHub CLI 核对[零个发行版及八个分叉的默认目录树](results/2027-01-01/forks.csv)，未找到匹配路径。没有检查所有分叉历史。 |
| [OpenAIRE Graph](results/2027-01-01/graph.csv) | [旧接口](results/2027-01-01/openAIRE.csv)和 v1 返回 405，依[在线接口定义](https://api.openaire.eu/graph/v3/api-docs)改查 v2。按域名零命中，结构号只返回一个 PDB 条目，蛋白号两条均来自 UniProt。mdCATH 有 [14 条记录](results/2027-01-01/datasets.csv)，含重复收录和不同版本。另查 [Hugging Face 六个数据集](results/2027-01-01/huggingface.csv)，名称与[第四轮](../v4/README.md#sources)一致。 |
| [Zenodo 24499282](https://zenodo.org/records/24499282) | 取得 2,475,193 字节文件，按[原始记录](results/2027-01-01/versions.csv)验 MD5。检查[1,106 个条目](results/2027-01-01/zip.csv)的路径及解压字节，32 个含 mdCATH，无本域、结构或蛋白编号。未递归解码嵌套格式。 |
| [Zenodo 24715518](https://zenodo.org/records/24715518) | 两份元数据[重试](results/2027-01-01/followup.csv)仍限流，改核对[公开页面](results/2027-01-01/landing.csv)的校验值。该版 ensembles_atlas_mdcath.zip 与 25127131 不同。核实字节范围后只读取末 4 MiB，[3,925 个目录条目](results/2027-01-01/directory.csv)中无三个目标编号。未检查全部内容。两个后续版本的目录见[第五轮记录](../v5/results/2026-12-31/archives.csv)。 |

<a id="next"></a>
## 下一次收到什么才能启动验证

统计物理组优先核对原生产批次的全体系平衡末态及配套参数，或同温三条独立生产轨迹。核实原协议、独立初速或随机流、运行日志和首 400 个间隔 1 ns 的连续生产帧后，一周内按[原条件](../v2/intake/README.md#input)复验。缺件时维持[原重启判断](../v4/README.md#restart)。下次跟进直接目录和未核实附件。未对外发送[索取说明](../v4/REQUEST.md)。

<a id="sources"></a>
## 如何复查数据来源

本轮基于[上轮报告](../v6/README.md)的失败清单，结果按检索时间保存。CSV 中空计数表示未取到结果或该项不适用。用 Python 3.11、curl、git、已登录的 gh 在本目录运行。重试时网络状态、版本和数据量可能变化。

```sh
w=$(mktemp -d)
python retry.py "$w"
python cross.py "$w"
python upstream.py "$w" "$w/upstream.git"
python forks.py "$w"
python graph.py "$w"
python versions.py "$w"
python archives.py "$w"
python landing.py "$w"
python directory.py "$w"
```

[原始复查](retry.py) · [文献交叉检索](cross.py) · [仓库](upstream.py) · [分叉](forks.py) · [数据目录](graph.py) · [版本](versions.py) · [小文件内容](archives.py) · [校验值](landing.py) · [大文件目录](directory.py)
