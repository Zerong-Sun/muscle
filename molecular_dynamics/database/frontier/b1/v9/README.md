# B1 第九轮｜原批次回放一致，两个温度仍各缺三条独立轨迹

2027-01-01。复查 mdCATH 的 1kwgA03 原件、作者及分叉历史、MDRepo 关联文件和受限目录。**320 K、348 K 各新增 0/3 条，未找到可核验的全体系平衡末态。** 原件回放仍不支持稳定的离散状态。本轮未启动新模拟，继续保留连续坐标。

[原批次](#batch) · [目录和限制](#index) · [下一步](#next) · [复查步骤和来源](#sources)

<a id="batch"></a>
## 为什么这批长轨迹无法补入独立复验

[原论文方法](https://www.nature.com/articles/s41597-024-04140-z)中，25 条生产轨迹共用平衡末态。重新取得[源文件](https://huggingface.co/datasets/compsciencelab/mdCATH/tree/5e3ed8aec62b689e01751db16275fdcdbc39e47f)，238,432,356 字节，SHA-256 与[锁定原件](../v2/intake/manifest.template.json)相同。[Hub 回执](results/2027-01-01/hub.csv)和[历史核对](../v5/README.md#history)指向相同修订。完整检查 [183 个数据集字段](results/2027-01-01/fields.csv)及 [25 条旧副本](results/2027-01-01/inventory.csv)，生产坐标只含 799 个蛋白原子，未识别出独立的全体系末态记录。

- [原始结构](results/2027-01-01/structure.json)含 11,421 个原子。将嵌入结构放入两温度十个生产盒，[逐盒检查](results/2027-01-01/restart.csv)均出现 195 对水氧小于 2 Å，最短 0.578 Å。无法确认其与生产盒配套。该结果只针对重启输入，不能推断已存轨迹有碰撞。
- [回放 11,140 帧](results/2027-01-01/replay/run.json)，六张输出表与[第四轮](../v4/results/2026-12-31/01-raw/)逐字节一致。320 K 的[长滞后和接触特征](results/2027-01-01/replay/320-variants.csv)未过，348 K 的[主条件等八项](results/2027-01-01/replay/348-variants.csv)未过。回放耗时 17.54 墙钟秒、13.68 CPU 核秒，新增独立运行零条。
- [MDRepo 320 K](https://mdrepo.org/explore/MDR00040963) 和 [348 K](https://mdrepo.org/explore/MDR00040965)各列五副本，均指向同一源文件。[40 个上传或加工文件的元数据](results/2027-01-01/files.csv)中，两份上传 PDB 的 MD5 都与去水结构一致。上传 PSF 的摘要与原件不同，拓扑差异不能证明存在新轨迹。未逐帧比对 TAR 或 XTC，不把格式转换计为新运行。

<a id="index"></a>
## 哪些目录核实了，哪些仍受限

| 来源 | 检查范围和结果 |
|---|---|
| [原作者仓库](https://github.com/compsciencelab/mdCATH) | 匿名接口 403 后通过 GitHub CLI 复查[发行版和八个分叉](results/2027-01-01/forks.csv)。从上轮默认树扩大到[九个仓库的 11 个公开分支](results/2027-01-01/history.csv)，每库历史各 71 个不同文件路径，未命中目标编号、重启、平衡或轨迹文件名。各库共享提交，未搜遍正文或外部链接。 |
| [Harvard Dataverse](https://dataverse.harvard.edu/) | 用 1kwgA03、1kwg、O69315、mdCATH 查[文件及数据集接口](results/2027-01-01/directories.csv)，八次均为 429。同一机构的 DataCite 客户端四词均零命中。[公开 OAI 目录](results/2027-01-01/oai.csv)返回 45 个集合，无目标词或蛋白动力学相关集合名。仅核对集合描述与 DOI 索引，文件级检索未完成。 |
| [Hugging Face](https://huggingface.co/datasets/compsciencelab/mdCATH/discussions) | [作者七库、五条讨论和六个同名相关库](results/2027-01-01/origin.csv)未发现额外原批次线索。骨架库能列出目标文件，但 [hf 下载需授权](results/2027-01-01/backbone.txt)，说明页返回 401，未核实内容。元数据入口首次按 JSON 读取失败，已用 XML 复核 Harvard OAI。 |
| [MDRepo 元数据归档](https://mdrepo.org/faq) | curl 连接失败，[另三次请求](results/2027-01-01/nightly.csv)均报代理连接错误。改用在线目录按域号查得五项，PDB 号和蛋白号各十项，未取得全量快照。 |

<a id="next"></a>
## 哪些材料值得继续跟进

数据组下一周优先核验有新增版本或独立运行号的存档、官方元数据快照和已获授权的受限目录。若取得原始全体系末态，按[重启要求](../v4/README.md#restart)核对原批次和参数。直接接收长轨迹时，按[原清单](../v2/intake/README.md#input)每个温度单独核查三条独立运行、日志与随机流，取首批连续 400 帧、间隔 1 ns。材料齐备后才复验再访、尺度分离与边界稳定性。

<a id="sources"></a>
## 复查步骤和来源

环境差异单列。项目虚拟环境缺少 MDTraj 及其依赖，涉及旧轨迹的物理检查改在带 MDTraj 的环境执行。旧版 transfer 回放用 NumPy 1.24.3 时两表有尾数差异，最大绝对差小于 8.62 × 10⁻¹⁶，未通过逐字节测试。项目 NumPy 2.4.6 下该测试通过。未修改测试或参考表。[差异表](results/2027-01-01/environment.csv) · [重算脚本](environment.py)

在本目录运行。离线检查只需 Python。联网复查使用 hf 2.6、git、gh、curl、requests，原件回放使用 Python 3.11、NumPy、SciPy、h5py 和 MDTraj。每次新建缓存，接口状态可能改变。若受限文件仍未获授权，保留失败回执。

```sh
python verify.py
w=$(mktemp -d)
mkdir "$w/cache" "$w/out"
for job in archive hub directories origin catalogue nightly review; do
  python "$job.py" "$w/cache" "$w/out"
done
python ../v7/forks.py "$w/out"
python ../v2/intake/intake.py "$w/out/replay" --reference "$w/cache/compsciencelab/data/mdcath_dataset_1kwgA03.h5" --replay
```

[分叉历史](archive.py) · [Hub 下载](hub.py) · [索引回执](directories.py) · [作者资料](origin.py) · [集合](catalogue.py) · [归档](nightly.py) · [原件核查](review.py) · [离线核验](verify.py) · [上一轮](../v8/README.md)
