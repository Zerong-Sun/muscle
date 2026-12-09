# EpHod 公平迁移对照

## 全量辅助训练数据

使用 [Zenodo v2 官方 CSV](https://zenodo.org/records/14252615)，保留 Gado 等人的数据出处和 CC BY 4.0 许可。

| 数据 | 本地训练入口 | 标签及范围 |
| --- | --- | --- |
| `pHopt` | `outputs/alkali-mac-training/ephod/auxiliary-data/phopt.csv` | 9,855 条催化最适 pH 观测，每条保留来源行号、序列、样本权重和官方分区。`fit_split` 下有 7,101 条训练、756 条验证、1,947 条测试和 51 条排除记录。排除项属于跨官方分区重复的完整序列组，原始记录仍可回查。 |
| `pHenv` | `outputs/alkali-mac-training/ephod/pretraining-data/phenv_manifest.json` | 1,708,078 条官方训练记录和 188,525 条验证记录，标签为来源生物的最适生长 pH。注册清单引用已校验的原始 CSV，`partition` 可流式读取指定分区。 |

全量数据单独保存在本地辅助集，现有发布版仍使用原来的 370 条 pHopt 观测。`pHopt` 和 `pHenv` 分别对应催化最适 pH 和生长环境 pH。迁移到完整性或功能端点时，在每个评估折按实际留出构建检查精确序列和同源关系。全量入库保留官方标签，极端 pH 条目的测量解释仍需回查来源实验。

```sh
work=outputs/alkali-mac-training
ephod="$work/ephod"

python3 datasets/alkaliprotein/prepare_ephod_phopt.py \
  --reference "$work/public-assets/pHopt_data.csv" \
  --output "$ephod/auxiliary-data"

python3 datasets/alkaliprotein/register_ephod_phenv.py register \
  --reference "$ephod/official-download/pHenv_data.csv" \
  --output "$ephod/pretraining-data"
```

需要独立的 pHenv 验证表时，可将分区输出写入文件。

```sh
python3 datasets/alkaliprotein/register_ephod_phenv.py partition \
  --manifest "$ephod/pretraining-data/phenv_manifest.json" \
  --split validation > "$ephod/pretraining-data/validation.csv"
```

## 官方权重与迁移特征

使用 EpHod 提交 `e823cd2f1172258dc1e81cc00326e6975f22d10a` 的 `env.yml` 环境及本地官方权重。将 `esm1v_t33_650M_UR90S_1.pt` 和 `ESM1v-RLATtr.pt` 放入 `torch.hub.get_dir()` 下的 `checkpoints`，并传入从可信来源取得的文件 SHA‑256。脚本保留官方单链 batch=1、RLATtr 和 SVR 路径，从同一次 ESM‑1v 前向中提取第 33 层的残基均值。输入 FASTA 的标题为完整链 SHA‑256，每条最多 1022 个残基。 [EpHod 提交](https://github.com/jafetgado/EpHod/tree/e823cd2f1172258dc1e81cc00326e6975f22d10a) · [ESM‑1v 官方模型](https://github.com/Biohub/esm-archive) · [EpHod 官方权重](https://zenodo.org/records/14252615)

在 EpHod 环境使用项目生成的 `eligible_enzyme_chains.fasta` 运行推理。

```sh
python datasets/alkaliprotein/mac_training_ephod_import.py capture \
  --upstream "$EPHOD_SOURCE" --fasta "$EPHOD_ELIGIBLE_FASTA" --run-dir "$EPHOD_CAPTURE" \
  --esm1v-sha256 "$EPHOD_ESM1V_SHA256" --rlat-sha256 "$EPHOD_RLAT_SHA256"
```

本次 Mac 运行使用 Python 3.13.5、PyTorch 2.15.0、fair‑esm 1.0.2、scikit‑learn 1.9.1、pandas 3.1.2、joblib 1.6.0 和 NumPy 2.5.5。使用该环境时，在 `capture` 进程设置 `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1`，让 PyTorch 读取前面已校验的上游原始检查点。Mac 的官方入口使用 CPU。用上游发布的工业天冬氨酸氨裂合酶 Q9LCC6 核对输出，三个 pHopt 预测的最大绝对差为 0.000126，2,560 维 RLATtr 表征的最大绝对差为 0.0000155。 [Q9LCC6](https://www.uniprot.org/uniprotkb/Q9LCC6/entry)

| 文件 | SHA‑256 |
| --- | --- |
| `esm1v_t33_650M_UR90S_1.pt` | `9519ee60f1cddad3c101afb1f42612499e188534969c3f682e94850870f70433` |
| `ESM1v-RLATtr.pt` | `dd46a328e0d3ccba1fb0515dbffbe014247a6752a21b30d6432f604bbb658b9c` |

ESM‑1v 从 FAIR 下载。RLATtr 经镜像取得，同时通过 Zenodo 公布的 MD5 `ae5591049515855e5a7d5f159605fae1` 和固定版本镜像的 SHA‑256 核对。 [FAIR 模型列表](https://github.com/Biohub/esm-archive) · [Zenodo 原始记录](https://zenodo.org/records/14252615) · [固定版本镜像](https://huggingface.co/OneScience-Group/EpHod/tree/71d68e75b654a03f691c03d9ae297ad015f28387/weight)

在 Mac 的基线环境打包三套表征。保留原始推理文件及 `capture.json` 以便复查。

```sh
python3 datasets/alkaliprotein/mac_training_ephod_import.py pack \
  --fasta "$EPHOD_ELIGIBLE_FASTA" --run-dir "$EPHOD_CAPTURE" --output "$EPHOD_CACHE"
```

在既有基线命令中增加以下参数。M5 通过传入两个缓存，把官方 `Ensemble` pHopt 标量叠加到 M4 的原始 ESM‑1v 特征上。基线使用相同冻结划分，对 M4、M5、M6 和本地 ESM‑2 的共同覆盖样本评分。

```sh
--embedding "M4=$EPHOD_CACHE/esm1v.npz" \
--embedding "M5=$EPHOD_CACHE/esm1v.npz" \
--embedding "M5=$EPHOD_CACHE/phopt.npz" \
--embedding "M6=$EPHOD_CACHE/rlattr.npz"
```

## pHenv 预训练接触审计

已取得 Zenodo v2 的原始 `pHenv_data.csv`，大小为 811,100,538 字节，发布方 MD5 为 `4708afb21c4a9f2e27733d26bfdfaabd`。本地审计分别比较官方训练分区和全部分区。逐链表保存查询链哈希、精确重合、同源命中计数、序列一致性和双向覆盖率。 [Zenodo v2](https://zenodo.org/records/14252615) · [MMseqs2](https://github.com/soedinglab/MMseqs2/releases/tag/20-ae60e)

```sh
work=outputs/alkali-mac-training
ephod="$work/ephod"
phenv_csv="$ephod/official-download/pHenv_data.csv"
phenv_audit="$ephod/phenv-audit-rebuild"

python3 datasets/alkaliprotein/mac_training_phenv_audit.py \
  --reference "$phenv_csv" --query "$ephod/eligible_enzyme_chains.fasta" \
  --output "$phenv_audit" --mmseqs "$ephod/tools/mmseqs/bin/mmseqs"

python3 datasets/alkaliprotein/mac_training_ephod_contact_join.py \
  --views "$work/views" --ephod "$ephod" \
  --phopt-reference "$work/public-assets/pHopt_data.csv" \
  --phenv-audit "$phenv_audit" --phenv-reference "$phenv_csv" \
  --output "$ephod/joint_contact_summary_rebuild.json"
```

搜索采用蛋白比对、7.5 灵敏度、双向覆盖率至少 80%、E 值至多 0.001，并按分区独立搜索。缺少命中时，结论取决于预筛选候选数上限和搜索灵敏度。序列和分区列读取 `Sequence` 与 `Split`。联合报告按 30%、50%、80% identity 汇总 pHopt 与 pHenv 的接触交集、并集和两源均未检出的任务支持。本地生成路径以仓库根目录为基准。正式 pHenv 审计 `outputs/alkali-mac-training/ephod/phenv-audit/phenv_contact_summary.json` · 两源联合报告 `outputs/alkali-mac-training/ephod/joint_contact_summary.json`
