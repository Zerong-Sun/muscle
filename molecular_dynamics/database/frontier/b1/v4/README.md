# B1 数据补查｜两温度各缺三条独立轨迹，原文件不能直接重启

2026-12-31，核对 1kwgA03 的公开数据、二次归档和同域模拟。**320 K、348 K 各收到 0/3 条合格新轨迹。** 已重新下载原件并完成原坐标回放。带水结构和生产盒组合出现严重重叠，没有启动新模拟。仍只交付连续坐标。

[来源](#sources) · [重启检查](#restart) · [接收要求](#intake) · [复算及原件](#replay)

<a id="sources"></a>
## 哪些候选不能计入新增副本

| 核查范围 | 结果和处理 |
|---|---|
| [六个 Hugging Face 仓库](results/2026-12-31/02-source/repositories.csv) | 原库修订 5e3ed8ae，文件 238,432,356 字节。qyp111 与 jiangzhongxu 的同名文件 SHA-256 与原件一致。骨架库访问受限，未核实为新模拟。另两库没找到可直接核查的本域文件。 |
| [MDRepo 320 K](https://mdrepo.org/explore/MDR00040963) 和 [348 K](https://mdrepo.org/explore/MDR00040965) | [两份元数据](results/2026-12-31/02-source/mdrepo.csv)都链接同一原始 HDF5，每温度五条，坐标只含 799 个溶质原子。没有额外运行号或独立来源证据。 |
| [PlayMolecule 和官方工具](https://github.com/compsciencelab/mdCATH/tree/71cbe9383b1911b8bc8bcce04d7c077499845f8c) | 作者将 XTC 作为同库下载方式，[批量取得说明](https://github.com/compsciencelab/mdCATH/issues/5#issuecomment-2965925284)指向原库及格式转换。[关于溶剂的答复](https://github.com/compsciencelab/mdCATH/issues/4#issuecomment-2652779827)涉及溶剂轨迹，没有提供平衡末态文件。 |
| [Ensemble-IF 附录 C.1，第 15–16 页](https://arxiv.org/pdf/2612.08313#page=15) | 确实包含 1kwgA03，320 K、三条 400 ns、每 1 ns 保存，使用 ACEMD 和 CHARMM22*。从各自预测结构另行平衡，且涉及不同序列，不能证明与原生产起点相同。未计入。 |
| 检索与本地盘点 | [DataCite](https://api.datacite.org/dois?query=1kwgA03) 和 [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=1kwgA03&format=json) 用域名直查均为零。另查 [mdCATH 相关 DOI](results/2026-12-31/02-source/datacite.csv)，三个同名数据 DOI 均指向同一原库。工作区排除 .git 与 .venv 后，84 份 manifest.json 均无本域合格提交。 |

检索范围有限。Zenodo 直查返回 429，DataCite 大页请求失败后改按标题及精简字段检索。MDRepo 全量归档连接失败后改查[域名接口](https://mdrepo.org/api/v1/simulation_list?search=1kwgA03)和两份单条记录。没有据此排除未公开的独立副本。

<a id="restart"></a>
## 为什么带水 PDB 和 PSF 仍不足以生成新副本

[原论文方法部分](https://arxiv.org/html/2407.14794v1)说明生产模拟从同一平衡末态开始。[上游打包代码](https://github.com/compsciencelab/mdCATH/blob/71cbe9383b1911b8bc8bcce04d7c077499845f8c/generator/builder/molAnalyzer.py#L230-L232)将轨迹第一帧的盒长写入 box，[另行嵌入输入 PDB 与 PSF](https://github.com/compsciencelab/mdCATH/blob/71cbe9383b1911b8bc8bcce04d7c077499845f8c/generator/builder/molAnalyzer.py#L269-L275)。不能仅凭这三个字段认定彼此配套。

原件有 11,421 个原子，含 3,534 个水氧。320 K、348 K 共十组生产盒相同。对嵌入 PDB 不施加周期边界时，水氧距离小于 2 Å 的配对为零。代入记录的生产盒，逐盒均为 **195 对，最近 0.578 Å**。周期近邻树和全配对最小镜像计算一致。[逐盒结果](results/2026-12-31/02-source/restart.csv) · [原件字段与摘要](results/2026-12-31/02-source/structure.json)

这是对重启输入是否配套的检查，不能据此断定已存生产轨迹有碰撞。没有可核验的全体系平衡末态及配套运行记录。换盒、重新加水或重新平衡将改变起点。即使安装引擎，也不能补足来源证据。

<a id="intake"></a>
## 还缺哪份交付

数据提供方可直接交每个温度前三条独立运行，或提供可核验的原平衡末态和对应参数供重新生成。已备[原始数据索取说明](REQUEST.md)，未对外发送。原力场、溶剂、平衡末态、独立初速或随机流、运行日志和首 400 个相隔 1 ns 的连续生产帧均须可核查。统计物理组在单温输入齐备后一周内按[原接收流程](../v2/intake/README.md#input)复验，两温度分别决策。旧尾段不能补足副本数。

<a id="replay"></a>
## 如何重算

在本目录执行。环境为 Python 3.11.5、NumPy 1.24.3、h5py 3.9.0、SciPy 1.11.1、MDTraj 1.11.1.post2。REF 为[固定修订原件](https://huggingface.co/datasets/compsciencelab/mdCATH/resolve/5e3ed8aec62b689e01751db16275fdcdbc39e47f/data/mdcath_dataset_1kwgA03.h5)。本机副本在仓库根目录下 outputs/dynamic/b1/2026-12-31/1kwgA03.h5，不重复上传。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
w=$(mktemp -d)
python -B audit.py "$REF" "$w/source"
python -B ../v2/intake/intake.py "$w/raw" --reference "$REF" --replay
```

原始下载耗时 7.87 秒。[原坐标回放](results/2026-12-31/01-raw/run.json)检查 11,140 帧，耗时 12.03 墙钟秒、10.77 CPU 核秒。两温度各 13 项回放完成，新增运行零条。重启核对约 4.70 墙钟秒，未消费生产模拟预算。来源见 [audit.py](audit.py)、[inventory.py](inventory.py)、[inventory.csv](results/2026-12-31/02-source/inventory.csv)、[cost.txt](results/2026-12-31/02-source/cost.txt)及[上一轮失败分析](../v3/README.md)。
