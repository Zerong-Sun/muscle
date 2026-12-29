# C5 温度回放｜五个域的初始接触保留率降幅相差约 59 个百分点

2026-12-29。对 mdCATH 同一结构域的全部温度固定参考接触和前 400 帧。五个域等权平均的初始接触保留率从 320 K 的 70.73% 降至 450 K 的 35.86%。各域降幅从 4.20 至 63.14 个百分点。此处只描述有限观察窗内的结构差异，不作物理时间换算、pH 或功能推断。

[逐域结果](#results) · [副本与区间](#units) · [来源与复算](#sources)

<a id="results"></a>
## 哪些温度差异由同一组参考接触衡量

每列为五条生产副本的平均保留率，单位为 %。最后一列是 450 K 减 320 K 的差及其 95% 重采样区间，单位为百分点。[逐条件数值和区间](results/2026-12-29/C5-temperature-001/conditions.csv) · [五域等权汇总](results/2026-12-29/C5-temperature-001/temperatures.csv)

| 结构域 | 320 K | 348 K | 379 K | 413 K | 450 K | 差［区间］ |
|---|---:|---:|---:|---:|---:|---:|
| 1ha8A00 | 62.81 | 60.92 | 55.34 | 42.25 | 35.02 | -27.79［-33.94，-21.93］ |
| 1e8rA00 | 62.31 | 59.94 | 45.41 | 35.59 | 20.41 | -41.90［-46.80，-36.77］ |
| 1kloA01 | 65.09 | 59.21 | 52.78 | 44.34 | 27.76 | -37.32［-43.20，-31.85］ |
| 1kwgA03 | 91.38 | 91.29 | 90.87 | 90.44 | 87.19 | -4.20［-7.00，-2.08］ |
| 1gcyA02 | 72.07 | 56.85 | 28.09 | 15.86 | 8.93 | -63.14［-67.79，-57.55］ |

使用原始 PDB 的 Cα 参考距离，残基序号相差至少 4。初始距离小于 0.8 nm 的残基对归入 native。逐帧检查是否仍小于 0.8 nm，对所有初始接触和帧等权平均。另对初始距离在 [0.8, 0.95) nm 的 near_new 对象统计新接触占比，五域均值从 11.26% 变为 11.08%。两类都逐项核对了[原回放静态基线误差](../../../sampling/conditions.csv)。

<a id="units"></a>
## 跨温度为什么不按相同副本编号配对

[原采样说明](../../../sampling/README.md#design)记载每个域共享平衡末态，每 1 ns 存一帧。前 400 帧的首末间隔为 399 ns。归档可按域对齐，未提供不同温度之间的初速配对证据。125 条轨迹共 50,000 帧，每条轨迹在两种接触定义下各保留一个[完整副本统计值](results/2026-12-29/C5-temperature-001/replicas.csv)。

每种条件按完整副本有放回抽取 5 次，枚举 5⁵ 种等可能顺序。差值以两组独立重采样分布相减，取 2.5% 与 97.5% 分位。每组只有 5 条副本，区间仅描述该共同起点下的抽样波动，未校正多重比较，不能代表不同初始构象或未见结构域的不确定性。

<a id="sources"></a>
## 怎样离线复算

从仓库根目录执行。第一条只读核验，追加 `--out 新目录` 可另存。

```sh
.venv/bin/python -B -m molecular_dynamics.database.frontier.c5.v1.temperature.review
.venv/bin/python -B -m pytest -q molecular_dynamics/database/frontier/c5/v1/temperature
```

- [review.py](review.py) · [test_temperature.py](test_temperature.py) · [输入摘要、输出校验及本次 CPU 开销](results/2026-12-29/C5-temperature-001/meta.json)。原始模拟设备耗时与费用未核实。
- [observations.npz](../../../sampling/observations.npz) · [source.csv](../../../sampling/source.csv) · [原提取代码](../../../sampling/extract.py) · [位图读回](../../../sampling/replay.py)。复算仅访问本机副本，原始 HDF5 未重新下载。
- Mirarchi、Giorgino 与 De Fabritiis，[mdCATH 论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11643217/)，2024 年。[数据集](https://huggingface.co/datasets/compsciencelab/mdCATH/tree/main)的[固定版本](https://huggingface.co/datasets/compsciencelab/mdCATH/commit/5e3ed8aec62b689e01751db16275fdcdbc39e47f)采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。本次根据原位图计算比例和差值区间。
