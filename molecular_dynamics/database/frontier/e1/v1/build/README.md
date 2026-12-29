# E1 · B01｜从源码重建的 V16、loop 插件与实测输入逐字节一致

2026 年 12 月 29 日，在 Apple M2 Pro 上从固定的 OpenMM 源码重新编译，两个 OpenCL 插件和双网格系数文件与 E1 实测输入逐字节一致。另从基线提交 `36ae852` 单独提取所需程序，仅加入本目录的源码，再生成一次，生成结果一致。[本机复核记录](results/2026-12-29/E1/B01/verify.log)

[重建与核对](#run) · [版本与许可](#source)

<a id="run"></a>
## 怎样重建 Villin 测试的两个插件

从仓库根目录执行。使用 macOS arm64、Apple Clang 17、Python 3.13.5 及 [requirements.txt](../../../../../requirements.txt) 中的 OpenMM 8.6.1 和 NumPy 2.5.5。目标目录必须尚不存在。脚本使用一个编译进程，不启动 GPU 模拟。

```sh
here="$PWD/molecular_dynamics/database/frontier/e1/v1/build"
work=$(mktemp -d)
sh "$here/build.sh" "$work/plugins"
(cd "$work/plugins" && shasum -a 256 -c "$here/generated.sha256" && shasum -a 256 -c "$here/measured.sha256")
```

默认下载固定源码。若已有 [V16 构建](../../../../../gpu/diagnosis/v16/setup.sh) 的 `omm.tar.gz`，可将压缩包路径作为第二个参数离线重建。本机复核使用后一种方式。将 `$work/plugins` 传给 [campaign.py](../campaign.py) 的 `--build`，其中 `tileplugin` 对应 V16，`testg` 对应 loop，`rect/green.bin` 对应 32×30×24 的双交错网格。

不同的 OpenMM 安装路径会影响动态库内的搜索路径。若二进制校验失败，应单独记录新构建并重新验算，避免沿用原版性能或精度结论。这里只验证固定 Villin 盒、8,867 个原子的构建输入。

<a id="source"></a>
## 重建依据与源码许可

- [build.sh](build.sh) 复用仓库的 [源码生成器](../../../../../gpu/src/generate.py)、[V13](../../../../../gpu/diagnosis/v13/patch.py)、[V14](../../../../../gpu/diagnosis/v14/mesh.py)、[快速网格](../../../../../gpu/diagnosis/v14/fast.py)、[V16](../../../../../gpu/diagnosis/v16/deposit.py) 和 [编译选项](../../../../../gpu/src/build.sh)。按 [prepare.sh](../../../../../gpu/src/prepare.sh) 校验 OpenMM 提交 `b399af4725573963b46d6c1083fdcf7a37615857`，解包保留上游 `docs-source/licenses` 下的 Licenses.txt、LGPL.txt 与 GPL.txt。
- [V17 生成器](v17/generate17.py) 取自本地 `gpu/diagnosis/v17`。[短程替换](gpu/near/near.py)、[双网格](gpu/generate.py)、[loop 特化](gpu/gather2/generate.py)、[拓扑元数据](mesh/sites.json) 及 [网格模型](mesh/model.py) 取自本地 `database/frontier` 的同名路径。保留构建所需的原文件，无需其他研究分支。
- [Acellera 设计器](mesh/upstream/bcc_ortho.cpp) 来自 Acellera/acemd-engine 提交 `1cafc640151bc7c39c6eb3926129d659abad3c7f`，含 [MIT 许可](mesh/upstream/LICENSE)。项目配套的 [分轴扩展](mesh/rect.inc) 和 [模型接口](mesh/replay.cpp) 用来生成网格系数。
- [输入源码校验值](sources.sha256) · [生成源码与网格校验值](generated.sha256) · [原测量插件校验值](measured.sha256)
