# B1 第八轮｜四篇全文和两份附件均已核对，仍缺原平衡末态和六条独立轨迹

2027-01-01，补齐[上轮](../v7/README.md#retry)剩余四篇全文及页面列出的两份附件。1KWG 在这些材料中用于结构比对、建模或环段测试。未发现 mdCATH 1kwgA03 原批次的全体系平衡末态或符合原条件的独立生产轨迹。**320 K、348 K 各新增 0/3 条。** 未启动模拟，继续保留连续坐标。

[四篇全文](#articles) · [附件错配](#files) · [扩展检索](#data) · [后续验收](#next) · [复核与来源](#sources)

<a id="articles"></a>
## 四篇文章为什么不能补足数据

| 正文及定位 | 1KWG 的实际用途 | 公开附件核验 |
|---|---|---|
| [PMC3206723](https://pmc.ncbi.nlm.nih.gov/articles/PMC3206723/) | 用 A 链 314–330 位的 17 残基环段测试预测方法 | [附表 S1–S3](https://pmc.ncbi.nlm.nih.gov/articles/instance/3206723/bin/NIHMS314037-supplement-Supp_Table_S1-S3.pdf)共 14 页。第 3 页 S1 第 81 项列环段误差和能量，无运行记录 |
| [PMC3391139](https://pmc.ncbi.nlm.nih.gov/articles/PMC3391139/) | GH42 比较表中的已知结构 | 正文页面及 BioStudies 未列独立附件 |
| [PMC5743082](https://pmc.ncbi.nlm.nih.gov/articles/PMC5743082/) | [作者机构全文第 9 页](https://backend.orbit.dtu.dk/ws/portalfiles/portal/140386872/J._Biol._Chem._2017_Viborg_jbc.M117.792598.pdf#page=9)用作分子置换搜索模型 | 正文页面及 BioStudies 未列独立附件 |
| [PMC8862438](https://pmc.ncbi.nlm.nih.gov/articles/PMC8862438/) | 初始建模模板，后来与 6LVW 核对。分子动力学字样来自另一蛋白的参考文献 | [Data S1](https://pmc.ncbi.nlm.nih.gov/articles/instance/8862438/bin/PRO-31--s001.docx)含图 S1–S8 和表 S1–S5，无嵌入文件 |

[浏览器复核](results/2027-01-01/browser.csv)、[文件指纹及文本计数](results/2027-01-01/files.csv)和[附件目录](results/2027-01-01/assets.csv)分别记录页面、实物和清单。部分[首次请求](results/2027-01-01/retrieval.csv)、[备用入口](results/2027-01-01/follow.csv)和[附件请求](results/2027-01-01/supplements.csv)返回检查页、下载准备页或短错误响应，未按成功取文计数。[PMC 云端元数据](results/2027-01-01/pmc.csv)只返回第一篇作者稿，其他三篇通过公开页面或机构全文核查。

<a id="files"></a>
## 同名 Word 附件对应两篇不同文章

[BioStudies 的 S-EPMC8862438 目录](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC8862438)和 PMC 都列出 PRO-31--s001.docx。[逐文件比对](results/2027-01-01/mirrors.csv)发现，BioStudies 下载件为 1,774,308 字节，打开后标题指向人连接组蛋白 H1.0，含 7 个媒体文件。PMC 下载件为 3,621,229 字节，标题及作者对应目标 β-半乳糖苷酶论文，含 8 个媒体文件。因此只采用 PMC 版本。两个来源的 PMC3206723 附表则逐字节相同。

<a id="data"></a>
## 公开数据目录还有哪些缺口

- 以 1kwgA03、1kwg、O69315、mdCATH 分别查[Harvard Dataverse 文件索引](results/2027-01-01/harvard.csv)，四次均返回 429，仍待核实。[ENA 研究标题](results/2027-01-01/europe.csv)和 [Zenodo 文件名](results/2027-01-01/zenodo.csv)经[首次重试](results/2027-01-01/retry.csv)和[复查](results/2027-01-01/recheck.csv)后四词均无命中。仅限查询字段，无法排除未索引包内文件。
- [DataCite 数据集](results/2027-01-01/datacite.csv)前三词在复查后均为零，mdCATH 有 19 个 DOI，包含版本记录和 Hugging Face 数据。未发现可证明新增独立运行的记录，不能将 DOI 数当作副本数。
- [BioStudies](results/2027-01-01/ebi.csv)四词分别命中 0、16、0、4 项。另查其中 mdCATH 相关的[四条记录](results/2027-01-01/linked.csv)，共五份 PDF，与本轮指定的四篇分开统计。[首次解析](results/2027-01-01/linked_files.csv)三份，[重试](results/2027-01-01/missing.csv)补回一份。[最后一份](https://www.ebi.ac.uk/biostudies/files/S-EPMC11952339/media-1.pdf)多次超时或连接失败，延长等待后取得 17,363,766 字节，与[登记大小](results/2027-01-01/mirrors.csv)一致。五份共 77 页，[可提取文字](results/2027-01-01/files.csv)均未命中 1kwgA03、1kwg 或 O69315，PDF 均无嵌入文件。

<a id="next"></a>
## 哪些材料到位才能重启验收

数据组下轮先复查限流目录与原批次存档。原始重启材料按[体系及生产参数](../v4/README.md#restart)核对。若直接取得轨迹，核验人在评分前按[原清单](../v2/intake/README.md#input)检查每个温度三条独立运行的日志、随机流和来源。每条需原顺序的 799 个原子、首批连续 400 帧、间隔 1,000 ps。禁止拼段或复用旧轨迹。通过后才复查再访、尺度分离与边界稳定性。

<a id="sources"></a>
## 如何复查下载和解析

使用 Python、curl、BeautifulSoup、lxml 和 PyMuPDF，在本目录以新缓存运行。网络返回会变化。按浏览器记录另存两份 PMC 附件为缓存中的 3206723-extra、8862438-extra。核查其余文件的实际格式和标题后再执行解析。PDF 仅统计文本层，Word 仅统计正文 XML，未做图片文字识别。网页字符数按浏览器渲染后正文转小写统计。未提交全文和附件。

```sh
w=$(mktemp -d)
mkdir "$w/out"
for name in literature follow supplements; do
  report=$name
  if [ "$name" = literature ]; then report=retrieval; fi
  python "$name.py" "$w/cache" "$w/out/$report.csv"
done
# 先放入两份 PMC 原附件，再核对镜像
for name in deposits linked linked_files missing recheck mirrors; do
  python "$name.py" "$w/cache" "$w/out"
done
curl -fsSL --max-time 600 https://www.ebi.ac.uk/biostudies/files/S-EPMC11952339/media-1.pdf -o "$w/cache/11952339-last"
# 核对正文下载件
python audit.py "$w/cache" "$w/out/files.csv"
```

[全文入口](literature.py) · [数据索引](deposits.py) · [附件比较](mirrors.py) · [文本核验](audit.py) · [原始检索记录](results/2027-01-01/)
