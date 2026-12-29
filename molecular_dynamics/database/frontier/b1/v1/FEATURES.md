# B1 输入核验｜五个结构域的 50,000 帧几何与接触逐帧对应

2026 年 12 月 29 日，用同一批 mdCATH 蛋白质坐标提取每帧 96 项连续几何特征。五份 HDF5 文件均通过 [source.csv](../../sampling/source.csv) 的大小和 SHA-256 校验。重算 58,930,000 个 Cα 接触判定，与 [observations.npz](../../sampling/observations.npz) 的差异为 0。核对范围和耗时见 [audit.csv](inputs/audit.csv)。

[观察窗口](#window) · [列名和单位](#columns) · [开销及异常](#cost) · [离线回读和重建](#rebuild) · [文件和来源](#sources)

<a id="window"></a>
## 每条轨迹实际覆盖多久

按[原始方法第 3 节及表 1](https://arxiv.org/html/2407.14794v1#S3)所列的 320、348、379、413、450 K 读取，各条件按副本 0–4 排列。五个结构域各取 25 条生产轨迹，共 125 条。每条截取前 400 个保存帧，相邻帧间隔 1 ns，首尾相距 399 ns。每个结构域的生产副本共享平衡末态。不同副本、不同温度之间都不拼接，重放仅评估同一初始结构下的重复性。

单链区段按 `pdbProteinAtoms` 中 Cα 的出现顺序从 1 开始编号。对每帧检查相邻 Cα 距离小于 0.45 nm。所有序号相差至少 4 的 Cα 对都参与核对。每域检查的残基对数依次为 1,128、1,081、1,225、1,081、1,378，各乘 10,000 帧。文件中的 `coords` 只包含蛋白质原子，起始结构里即使有水也没有相应的逐帧坐标，因此无法计算水占位。

<a id="columns"></a>
## 两套特征分别测量什么

[features.py](features.py) 的 `real()` 按 [source.csv](../../sampling/source.csv) 中的域顺序、温度升序返回两个数组。前两维为副本和保存帧，第三维列名由 `names(domain, key)` 返回。分段仅用链长。按序列将残基尽量等分为 8 段，余数由前面的段各多分一个。每段含 6 或 7 个残基。

| 键与列序号（从 1 起） | 定义 | 单位 |
|---|---|---|
| geometry 1–28 | 所有段对的 Cα 算术中心距离 | nm |
| geometry 29–56 | 从段首两个 Cα 的中心指向段尾两个 Cα 的中心，计算两个单位方向的点积。单域的段间朝向只能近似描述相对运动 | 无量纲 |
| geometry 57–88 | 主链 φ 的正弦、余弦，接着为 ψ 的正弦、余弦。先逐残基计算，再对各段取均值，省去首位 φ 和末位 ψ | 无量纲 |
| geometry 89–96 | 溶剂可及表面积（SASA）指溶剂探针能接触到的面积。用全部蛋白质原子计算各残基面积，再按段取每残基均值 | nm² |
| contacts 1–209 至 1–243 | 仅选初始 PDB 距离小于 0.95 nm 且序号相差至少 4 的 Cα 对，每帧距离小于 0.8 nm 记为 1 | 二值 |

主链角用 [MDTraj 的二面角计算](https://mdtraj.org/1.9.4/api/generated/mdtraj.compute_dihedrals.html)，采用 Cᵢ₋₁、Nᵢ、Cαᵢ、Cᵢ 和 Nᵢ、Cαᵢ、Cᵢ、Nᵢ₊₁，沿原链计算，不做周期映射。面积用 [Shrake–Rupley 算法](https://mdtraj.org/1.9.4/api/generated/mdtraj.shrake_rupley.html)，探针半径 0.14 nm，每个原子 96 个球面采样点。有限采样会引入近似。分段平均还可能掩盖单个位点的短暂翻转。

几何值存成 16 位有符号整数，按最近刻度舍入，溢出即停止。距离和面积的刻度分别为 0.001 nm、0.001 nm²，余弦和正弦为 0.0001。读取时还原为双精度浮点数。接触判定直接使用原始坐标，绕过这一步量化。文件不提供重建全原子力的精度保证。

<a id="cost"></a>
## 首次提取用了多少资源，有哪些异常

- [逐域记录](inputs/audit.csv)中，重新验证来源并计算 SASA 用了 239.9753 CPU 核秒，几何汇总、交叉核验与归档用了 2.6418 CPU 核秒，共 242.6171 CPU 核秒，无 GPU 计算。SASA 同时处理至多三个结构域，逐域墙钟有重叠。五份 HDF5 共 1,115,050,452 字节，新增五份压缩几何归档合计 8,888,063 字节。上述用时不含原模拟、环境配置、交互核查和后续模型计算。
- 寻找缓存时曾并行尝试下载前三份源文件。确认本机已有完整且散列相同的五份文件后，约 106 秒时停止，临时文件共 122,900,480 字节，未作为输入。该准备开销与计算异步，未计入上面的 CPU 核秒。
- 复查发现截出小批次另算表面积会产生微差。1ha8A00、413 K、副本 2、从第 176 个零基索引开始单算 3 帧时，有 8 个段均值与整条 400 帧一起计算的结果不同，量化后最大差为 0.010 nm²。正式输入统一整条 400 帧一次处理。五域各取 413 K 的副本 2，按该方法重算，2,000 帧的 96 列量化值全部复现。

<a id="rebuild"></a>
## 如何回读并核对原件

下列命令均从仓库根目录执行。第一步只需 NumPy。回读时检查归档、源清单和接触文件的散列对应关系，检查温度、副本和帧序号。

```sh
b1=molecular_dynamics/database/frontier/b1/v1
PYTHONPATH="$b1" .venv/bin/python -B - <<'PY'
import numpy as np
import features
rows = list(features.real())
assert len(rows) == 25
for d, t, data in rows:
    for key, x in data.items():
        assert x.shape == (5, 400, len(features.names(d, key)))
        assert np.isfinite(x).all()
print(sum(x["geometry"].shape[0] * x["geometry"].shape[1] for _, _, x in rows))
PY
```

只有从源文件重建时需要 h5py 和 MDTraj。实测环境为 Python 3.11.5、NumPy 1.24.3、h5py 3.9.0、MDTraj 1.11.1.post2。用已备好的五份 `<domain>.h5` 填入下列临时目录，也可执行中间的下载步骤，后者需网络。重建命令按域串行执行，结果另存。不同软件版本和硬件可能影响球面采样、舍入或压缩文件字节。

```sh
b1=molecular_dynamics/database/frontier/b1/v1
work=$(mktemp -d)
mkdir "$work/source"
PYTHONPATH="$b1/../../sampling" python -B - "$work/source" <<'PY'
import csv, sys, extract
from pathlib import Path
extract.CACHE = Path(sys.argv[1])
with (extract.BASE / "source.csv").open() as f:
    for row in csv.DictReader(f):
        extract.checked_file(row)
PY
OMP_NUM_THREADS=1 python -B "$b1/features.py" "$work/source" "$work/rebuilt"
python -B - "$b1/inputs" "$work/rebuilt" <<'PY'
import numpy as np, sys
from pathlib import Path
for p in Path(sys.argv[1]).glob("*.npz"):
    with np.load(p) as a, np.load(Path(sys.argv[2])/p.name) as b:
        for k in a.files:
            np.testing.assert_array_equal(a[k], b[k])
    print(p.name, "OK")
PY
```

<a id="sources"></a>
## 原文件与来源

- Mirarchi、Giorgino、De Fabritiis，[mdCATH 论文](https://arxiv.org/html/2407.14794v1)及[数据卡](https://huggingface.co/datasets/compsciencelab/mdCATH)。按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用[固定版](https://huggingface.co/datasets/compsciencelab/mdCATH/tree/5e3ed8aec62b689e01751db16275fdcdbc39e47f)的 `data/mdcath_dataset_<domain>.h5`，本次截取前 400 帧，计算分段几何和表面积并量化。
- 原始文件及校验见 [source.csv](../../sampling/source.csv)、[extract.py](../../sampling/extract.py)、[observations.npz](../../sampling/observations.npz)。本轮代码和归档见 [features.py](features.py)、[audit.csv](inputs/audit.csv)、[1ha8A00.npz](inputs/1ha8A00.npz)、[1e8rA00.npz](inputs/1e8rA00.npz)、[1kloA01.npz](inputs/1kloA01.npz)、[1kwgA03.npz](inputs/1kwgA03.npz)、[1gcyA02.npz](inputs/1gcyA02.npz)。
