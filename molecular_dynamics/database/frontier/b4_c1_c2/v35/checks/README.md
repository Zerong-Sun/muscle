# 1ha8A00 闭向复验｜4 个候选仅 1 个保持局部闭合，未通过三副本联合验收

2026 年 12 月 31 日。V35 把 [V31 的闭向失败](../../v31/results/1ha8A00/deep-score.json)作为开发案例，扩大局部扭转范围后，4 个候选都在最小化后维持闭态。双初速短程 MD 后仅槽 1 维持局部闭合，但它未通过副本 4。**局部和整体同时通过为 0/4。** 生成与校正总用时 51.363 秒。[预案](PROTOCOL.md) · [验收结果](results/assessment.json)

[四个候选](#candidates) · [方法与费用](#cost) · [复核](#replay) · [来源](#sources)

<a id="candidates"></a>
## 哪一项阻止了通过

按 [V31 原门槛](../../v31/PROTOCOL.md)，两条轨迹各自末三帧都需闭合，并在剔除四个受引导残基后，955 对接触的三个独立参考投影均落在闭侧。下表显示每个副本两条轨迹共六帧中的最低闭侧分数，至少 0.5 才合格。每串从初态开始，间隔 0.1 ps，C 为闭，I 为中间。

| V35 槽 / V31 编号 | 初速一 | 初速二 | 副本 2 | 副本 3 | 副本 4 |
|---|---|---|---:|---:|---:|
| 0 / 4 | CCCIII | CCIIII | 0.555 | 0.764 | 0.652 |
| 1 / 5 | CCCCCC | CCCCCC | 0.687 | 0.771 | 0.330 |
| 2 / 6 | CCIIII | CCCIII | 0.649 | 0.753 | 0.823 |
| 3 / 7 | CCCIII | CCCCCI | 0.778 | 0.854 | 0.852 |

数据来自[物理末帧与路径](results/deep.npz)、[逐槽复核](results/assessment.json)。4 个候选都过结构检查。槽 0、2、3 虽然三个投影都够高，却没有同时保持局部闭合。槽 1 的局部状态在整个窗口都闭合，副本 4 得分不足。V35 已展示几何上可到达闭侧并短时维持的个例，未验证自然闭合的概率、寿命或平衡占比。

<a id="cost"></a>
## 怎样匹配直接法、计算费用

[24 次生成尝试](../results/1ha8A00/geometry.json)先按 [V35 规则](../PROTOCOL.md)选出 4 个。只把五节点几何合格且末端三对 Cα 距离均小于 0.77 nm 的槽位交给物理程序。全部有效，未再按能量或后段表现挑选。使用和 V31 一致的无引导体系、CPU 双线程、最多 100 轮最小化、320 K、2 fs。每个槽以两套初速分别传播 250 步。对应编号的速度和热浴种子不变，初始构象不同。

| 阶段 | 秒 |
|---|---:|
| 全部生成、筛选和归档 | 34.221 |
| 最小化 | 7.386 |
| 双初速传播 | 9.133 |
| 进程、输入与其他开销 | 0.306 |
| 评分及对照复核 | 0.318 |
| **总计，按未舍入数相加** | **51.363** |

依据[生成账本](../results/1ha8A00/pool.json)、[物理时钟](results/clock.json)和[验收计时](results/assessment.json)。首次离线评分导入顺序错误，在读取结果前退出，修正导入后单独计算成功评分开销。历史开发和失败的导入检查不计入总时钟。

直接法复用 [V31 同编号原始传播](../../v31/results/1ha8A00/direct.npz)，其最小化 A 已处于开态，局部闭合和联合成功均为 0/4。按 [V31 原时钟](../../v31/results/costs.json)扣除其他编号传播费，对照计费重放为 12.633 秒，未重复计入生成侧。两侧无严格命中，无法判定同精度加速。

<a id="replay"></a>
## 怎样复核和重跑

在仓库根目录执行离线复核。只需 NumPy、SciPy 和 pytest。

```sh
base="$PWD"
cd molecular_dynamics/database/frontier/b4_c1_c2/v35/checks
cpu="$base/.venv/bin/python"
shasum -a 256 -c protocol.sha256
"$cpu" -B review35.py --check
"$cpu" -B -m pytest -o addopts='' -p no:cacheprovider -q test_checks35.py
```

如需从 V35 原始末端重新做最小化和传播，沿用原生成费用与 V31 归档直接法，在同一目录使用新输出路径。

```sh
engine="$base/outputs/dynamic/c5/env/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$cpu" -B launch35.py replication "$engine"
"$cpu" -B review35.py --root replication
"$cpu" -B review35.py --root replication --check
```

<a id="sources"></a>
## 原始文件

- [V35 提案](../results/1ha8A00/pool.npz) · [冻结清单](protocol.sha256) · [本次输入指纹](results/plan.json) · [最小化端点](results/minimized.npz) · [传播种子与系统指纹](results/deep.json)。
- [调度](launch35.py) · [最小化与传播](physical35.py) · [评分](review35.py) · [离线测试](test_checks35.py) · [V31 数据来源与复验](../../v31/README.md)。
