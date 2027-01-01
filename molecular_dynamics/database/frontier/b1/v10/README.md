# B1 第十轮｜新索引指向原批次 450 K，两个目标温度仍各缺三条独立轨迹

2027-01-01。复查 1kwgA03 的原始平衡末态和新增长轨迹。**320 K、348 K 两组均新增 0/3 条。** 新找到的索引只收录该结构域的 450 K 数据。原件回放结果不变，保留连续运动坐标。本轮未启动新模拟。

[索引核对](#index) · [原件和重启](#batch) · [未核实来源](#limits) · [接收条件](#next) · [复查与来源](#sources)

<a id="index"></a>
## 新索引能否补充独立运行

[mdcath450](https://huggingface.co/datasets/MannnBeo/mdcath450) 的 5,395 条系统记录中，仅一条对应 [MDRepo 五个目标域编号](results/2027-01-01/links.csv)。它指向 [MDR00040971](https://mdrepo.org/explore/MDR00040971)，蛋白序列相同，五条轨迹分别为 450、430、450、450、450 帧，共 2,230 帧，与原件的 450 K 组逐条等长。该温度不符合要求。此处只比较元数据，未声称逐帧坐标相同。

通过 [MDRepo 公开接口](https://mdrepo.org/faq)交叉核对[检索和详情](results/2027-01-01/calls.csv)。按域查到 5 项，按 1KWG 或 O69315 各 10 项。五个目标域编号的来源均指向同一份 mdCATH 文件。[320 K](https://mdrepo.org/explore/MDR00040963)和 [348 K](https://mdrepo.org/explore/MDR00040965)各列五条副本，对应原件各 2,240 和 2,210 帧。[40 个关联文件](results/2027-01-01/files.csv)中两份上传 PDB 的摘要均匹配去水结构。下载说明要求本人登录，未取得 TAR 或 XTC 核对。没有新增运行号和随机流证据。

<a id="batch"></a>
## 公开历史中是否有另一份重启输入

- [五个公开仓库](results/2027-01-01/branches.csv)共 [10 个引用](results/2027-01-01/refs.csv)。原库检查主分支及四个合并请求的 3,891 个可达提交、5,402 个历史路径。按目标文件名核对，原库只找到一个 1kwgA03 数据对象。两个镜像的[大文件指针](results/2027-01-01/objects.csv)与它一致。1kwgA02 属于另一结构域。路径检查不涵盖所有无关命名的二进制附件。
- [重新下载的原件](results/2027-01-01/hub.csv)为 238,432,356 字节，SHA-256 匹配[接收清单](../v2/intake/manifest.template.json)。[183 个字段](results/2027-01-01/fields.csv)和 [25 条生产记录](results/2027-01-01/inventory.csv)中未找到配套全体系平衡末态。生产坐标只有 799 个蛋白原子。把嵌入的带水结构放进两温度十个生产盒，[每盒均有 195 对水氧间距小于 2 Å](results/2027-01-01/restart.csv)，最短 0.578 Å。此检查针对重启输入，不能据此推断生产轨迹有碰撞。
- [回放 11,140 帧](results/2027-01-01/replay/run.json)耗时 10.74 秒，六张表与[上轮](../v9/results/2027-01-01/replay/)逐字节相同。320 K 长滞后及接触特征复核失败，348 K 包括主条件在内八项未过。无新增独立验证。

<a id="limits"></a>
## 哪些线索已排除，哪些仍待核实

[目录回执](results/2027-01-01/directories.csv)中 Harvard Dataverse 文件与数据集八次请求均返回 429。DataCite 同机构三词零命中，O69315 首次 500，[重试](results/2027-01-01/retry.csv)为零。扩大至全站查域名零命中。查 mdCATH 与重启相关词得到[两个 DOI](results/2027-01-01/dois.csv)，对应 [Ensembits 同一存档及其版本](https://zenodo.org/records/23936269)。说明中的 checkpoint 指模型权重，mdCATH 部分列出骨架与编码缓存。[文件清单](results/2027-01-01/names.csv)只有一个约 25.52 GB 的压缩包，未下载核查内部文件。

[骨架库](https://huggingface.co/datasets/Xu-AI4Science/mdcath-backbone)仍需授权。[MDRepo 全量目录](results/2027-01-01/nightly.csv)三次连接失败。受限或未核实内容不计为零命中。

<a id="next"></a>
## 数据组何时启动独立复验

继续核对原作者公开的平衡末态和有独立日志的新增批次。任一温度取得三条同协议、独立随机流的生产副本后，先核对原子次序和原始日志，按[原接收条件](../v2/intake/README.md#input)取各自首批 400 帧，间隔 1 ns，排除共享平衡快照。锁定后复验再访、尺度分离和边界稳定性。不同温度、镜像或旧轨迹切段均不合并。

<a id="sources"></a>
## 如何复查

依据[原论文](https://www.nature.com/articles/s41597-024-04140-z)、[原库主分支及合并请求](https://huggingface.co/datasets/compsciencelab/mdCATH/blob/refs%2Fpr%2F3/mdCATH_domains.txt)和[第九轮记录](../v9/README.md)。本目录执行以下命令，使用独立空缓存，需 Git、hf、curl、Python 3.11、requests、h5py 和 MDTraj。网络结果会随时间变化。

```sh
w=$(mktemp -d)
mkdir "$w/cache" "$w/out"
for m in hub branches ../v9/directories ../v9/nightly retry metadata; do
  python "$m.py" "$w/cache" "$w/out"
done
python mdr.py "$w/cache" "$w/out/calls.csv"
python links.py "$w/cache" "$w/out"
python ../v9/review.py "$w/cache" "$w/out"
python ../v2/intake/intake.py "$w/out/replay" --replay --reference "$w/cache/compsciencelab/data/mdcath_dataset_1kwgA03.h5"
```

[branches.py](branches.py) · [mdr.py](mdr.py) · [links.py](links.py) · [retry.py](retry.py) · [metadata.py](metadata.py) · [原件核对脚本](../v9/review.py) · [结果目录](results/2027-01-01/)
