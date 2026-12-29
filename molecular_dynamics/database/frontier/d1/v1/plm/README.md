# D1 语言模型对照｜五个结构域的 ESM-2 静态特征

2026-12-29 在本机 CPU 上为 5 个结构域的 260 个残基各提取一个 320 维向量。训练对照可直接读取 [features.npz](features.npz)。预训练是否见过这些序列或近邻尚未核实，结果应单列，不能据此认定模型可迁移到从未见过的家族。

[输入与核验](#input) · [耗时](#cost) · [重建](#rerun) · [来源](#source)

<a id="input"></a>
## 如何对应残基

按 [source.csv](../../../sampling/source.csv) 的域名取键。每个数组均为单精度浮点数，第一维按 [sources.py](../../../a2/v1/sources.py) 中 `_identity` 返回的顺序排列。先比对 [manifest.json](manifest.json) 中的序列 SHA-256，再按行使用。每条序列单独编码，使用第 6 层输出，去除首尾特殊标记。未用轨迹、分组、实验标签或跨序列统计量，未微调模型。

另用带掩码预测头的 `EsmForMaskedLM` 将残基以空格分隔后重算，读取 `hidden_states[6]`。与 `EsmModel` 原始序列输出逐元素相等，83,200 个数值最大绝对差为 0。这只验证了本环境中的提取一致性。

<a id="cost"></a>
## 首次提取耗时多少

本机每项运行一次，用 macOS 的 `/usr/bin/time -lp` 记录进程，CPU 秒为用户态与内核态之和。首次获取权重和提取均为五域共用开销。每折复用文件时不再重复计入。未占用 GPU，未调用远程推理，设备费率未知。

| 操作 | 墙钟秒 | CPU 秒 | 范围 |
|---|---:|---:|---|
| 下载公开快照 | 79.06 | 0.72 | 5 个文件共 31,385,380 字节，含模型权重 |
| 单线程提取 | 3.54 | 3.47 | 含进程启动、导入、校验、模型加载、推理、写出和复读，特征文件 309,370 字节 |
| 独立复读核验 | 2.73 | 3.97 | 额外验证，单列 |

[manifest.json](manifest.json) 的 `wall_s` 和 `cpu_s` 从脚本校验权重前起算，至写清单前结束，已包含每个域的分词和前向推理时间。不要与整进程计时相加。

<a id="rerun"></a>
## 怎样在新目录重建

从仓库根目录运行。以下命令沿用本机已有 Python 3.11.5、只读 PyTorch 环境与 hf 2.6.0。其他机器可在独立环境安装清单所列包，替换 Python 路径并省略 `PYTHONPATH`。首次联网只下载公开文件，已有缓存时可跳过下载。重建写入临时目录，保留首轮原件。

```sh
D=molecular_dynamics/database/frontier/d1/v1/plm
REV=c731040fcd8d73dceaa04b0a8e6329b345b0f5df
export HF_HUB_DISABLE_IMPLICIT_TOKEN=1 HF_HUB_DISABLE_TELEMETRY=1 HF_HUB_ETAG_TIMEOUT=15 HF_HUB_DISABLE_XET=1
/usr/bin/time -lp ~/.local/bin/hf download facebook/esm2_t6_8M_UR50D \
  config.json model.safetensors special_tokens_map.json tokenizer_config.json vocab.txt --revision "$REV"
SNAP="$HOME/.cache/huggingface/hub/models--facebook--esm2_t6_8M_UR50D/snapshots/$REV"
OUT="$(mktemp -d)"
export PYTHONPATH="$PWD/outputs/alkaliprotein/ch1-stage2-2026-12-14/runtime:$PWD"
/usr/bin/time -lp /Users/zero/anaconda3/bin/python -B -m molecular_dynamics.database.frontier.d1.v1.plm.embed "$SNAP" "$OUT"
cmp "$OUT/features.npz" "$D/features.npz"
```

在同一环境中可用 `cmp` 比较文件。更换浮点库或压缩库后应另比对数组，计时和时间戳不参与一致性检查。

<a id="source"></a>
## 来源与版本

- [模型说明与 MIT 许可标注](https://huggingface.co/biohub/esm2_t6_8M_UR50D) · [固定版本 model.safetensors](https://huggingface.co/biohub/esm2_t6_8M_UR50D/blob/c731040fcd8d73dceaa04b0a8e6329b345b0f5df/model.safetensors)。下载使用原仓库别名 `facebook/esm2_t6_8M_UR50D`。仅在本地缓存保留权重。
- [source.csv](../../../sampling/source.csv) · [输入结构目录](../../../internal/data/) · [sources.py](../../../a2/v1/sources.py) · [embed.py](embed.py) · [manifest.json](manifest.json) · [features.npz](features.npz)。
