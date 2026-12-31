# B1 第五轮｜原库历史和二次归档均未补齐 1kwgA03 的独立轨迹

2026-12-31，继续查找 mdCATH 的原平衡末态及独立长轨迹。**320 K 和 348 K 均新增 0/3 条。** 原公开库的历史记录仅有同一份本域文件，MDRepo 的带域名 PDB 与原件中的去水结构相符。未取得可核验的生产起点，未启动模拟或重做状态验收。保留连续坐标。

[原库历史](#history) · [归档清单](#archives) · [后续接收](#next) · [复算与来源](#sources)

<a id="history"></a>
## 历史版本是否另有文件

- 读取 [mdCATH 公开分支与标签](https://huggingface.co/api/datasets/compsciencelab/mdCATH/refs)，当时只有 main。核对[该修订](https://huggingface.co/datasets/compsciencelab/mdCATH/tree/5e3ed8aec62b689e01751db16275fdcdbc39e47f)可达的 3,887 次提交，含 1kwgA03 的对象路径仅一条。[2024-06-05 上传](https://huggingface.co/datasets/compsciencelab/mdCATH/commit/1f75e63b1a34d1edf2cb913ef4a48b6b69fde5c9)的大文件指针记录 238,432,356 字节，SHA-256 与本机已回放原件相同。[版本核对](results/2026-12-31/history.csv)
- 用 [1kwg 搜索 MDRepo](https://mdrepo.org/api/v1/simulation_list?search=1kwg)，十条结果分别为 A02 和 A03 各五条。逐一检查 [A03 五个温度](results/2026-12-31/mdrepo.csv)，每温度五个副本。上传的 PDB 均为 64,745 字节，元数据 MD5 与原件的 pdbProteinAtoms 一致。原带水 PDB 是 925,135 字节。两个目标温度均引用同一原库，没有匹配的全体系重启文件。[320 K](https://mdrepo.org/explore/MDR00040963) · [348 K](https://mdrepo.org/explore/MDR00040965)

<a id="archives"></a>
## 同名文件能否用于复验

[Zenodo 按 mdCATH 检索](https://zenodo.org/api/records?q=mdCATH&size=10)得到 [10 条记录](results/2026-12-31/zenodo.csv)。检查相关的九个 ZIP 目录和两份清单，只读取目录或清单，不按文件名推断运行独立性。[逐文件搜索](results/2026-12-31/archives.csv)

| 来源 | 实际命中与处置 |
|---|---|
| [跨序列构象比较](https://zenodo.org/records/23858418) | 按仓库 MD5 复核两份清单。[公开清单](results/2026-12-31/manifest.csv)含三份本域派生 JSON。9,833,574 字节的原始 1kwgA03.npz 在排除清单，未随包发布。没有额外生产批次记录。 |
| [Ensembits](https://zenodo.org/records/23936269) | 首次取末 4 MiB，目录不全。按 ZIP64 尾记录重读 65,010,525 字节的中央目录，共 [470,354 个条目](results/2026-12-31/zip64.csv)。仅两个 1kwgA02 条目，域不同。 |
| [AlphaDynamics](https://zenodo.org/records/20100176) | 文件名命中一张 1kwgA03 的角度图。图像不能作为生产坐标。 |
| [其他数据和软件](results/2026-12-31/zenodo.csv) | 已检查的其余 ZIP 目录没有本域文件名。仅列出汇总文件、压缩包或特征的条目不能确认内部是否有本域轨迹。未解包全部大型归档。 |

用精确域名查询 [Zenodo](https://zenodo.org/api/records?q=1kwgA03&size=5)、[Figshare](https://api.figshare.com/v2/articles/search)、[BioStudies](https://www.ebi.ac.uk/biostudies/api/v1/search?query=1kwgA03)、[Hugging Face](https://huggingface.co/api/datasets?search=1kwgA03)、[GitHub 议题](https://api.github.com/search/issues?q=%221kwgA03%22)和 [Internet Archive](https://archive.org/advancedsearch.php?q=1kwgA03&output=json)均无结果。[OpenAlex](https://api.openalex.org/works?search=1kwgA03)仅命中上轮已排除的 [Ensemble-IF](https://arxiv.org/pdf/2612.08313#page=15)。Dataverse 返回 429，OpenAIRE 接口返回 405，GitHub 发布页接口返回 403，均未计为零结果。Zenodo 初次请求 30 条超过限制，随后请求 25 条遇到 429，改为 10 条取得全部十条元数据。结论仅限可核查来源。

<a id="next"></a>
## 收到什么才能重启验证

统计物理组优先核对有生产运行号、配套参数和盒信息的原平衡末态，或同一温度下三条独立生产轨迹。单温输入齐备后一周内按[原流程](../v2/intake/README.md#input)复核独立性和首 400 个相隔 1 ns 的连续生产帧，另一个温度单独处理。[上轮重启检查](../v4/README.md#restart)仍适用。公开结构重加水或重新平衡不能证明起点相同。[索取说明](../v4/REQUEST.md)未对外发送。

<a id="sources"></a>
## 如何复核版本、清单和结构摘要

使用 Python 3.11、requests、h5py 和 Git。下列命令重取在线元数据，清单更新或限流时先核对原修订。REF 为[上轮原件](../v4/README.md#replay)的本地路径。历史比对仅取 Git 对象，无须下载整库轨迹。

```sh
w=$(mktemp -d)
mkdir "$w/out"
GIT_LFS_SKIP_SMUDGE=1 git clone --bare https://huggingface.co/datasets/compsciencelab/mdCATH "$w/md.git"
curl -fsSL https://huggingface.co/api/datasets/compsciencelab/mdCATH/refs -o "$w/hftree.response"
curl -fsSL 'https://mdrepo.org/api/v1/simulation_list?search=1kwg' -o "$w/mdrepo.response"
for i in 40963 40965 40967 40969 40971; do curl -fsSL "https://mdrepo.org/api/v1/simulation_view/$i" -o "$w/$i.response"; done
curl -fsSL 'https://zenodo.org/api/records?q=mdCATH&size=10' -o "$w/zenmd3.response"
for f in MANIFEST_data.tsv EXCLUDED_public.tsv; do curl -fsSL "https://zenodo.org/records/23858418/files/$f?download=1" -o "$w/$f"; done
python history.py "$w" "$REF" "$w/out"
python archives.py "$w/zenmd3.response" "$w/out/archives.csv"
python zip64.py "$w/out/zip64.csv"
```

[history.py](history.py) · [archives.py](archives.py) · [zip64.py](zip64.py) · [结果目录](results/2026-12-31/) · [上轮原始回放](../v4/results/2026-12-31/01-raw/run.json)
