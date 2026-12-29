# B3 v4 轨迹盲评｜两个新结构域提供三道正题和两道近同态对照

2026 年 12 月 30 日，评测方从已有归档选出 5 对原始 Cα 坐标。每道正题的 B 都有另外三条副本支持，且精确 B 均可通过原静态门槛。两道正题共享同一结构域和起点副本，统计时须同时报告按域汇总的结果。揭盲前，搜索方只能读取 [public](public/) 中逐题给出的 A，不得跨题使用坐标。

[证据](#evidence) · [筛选过程](#selection) · [复算](#replay) · [原始来源](#sources)

<a id="evidence"></a>
## 各题有多少独立支持

下表来自 [cases.csv](cases.csv)、[checks.csv](checks.csv) 和 [support.csv](support.csv)。所有题均为 320 K，去两端各 3 位做刚体配准。正题列出剔除 A、B 来源后的每条副本的匹配帧数，每条最多 36 个采样时刻。对照列出另一条短参考的最长连续匹配段。

|题号|结构域|A 与 B 的 RMSD（nm）|独立支持（帧）|精确 B 改变的接触数|
|---|---|---:|---|---:|
|r01 对照|1ng6A02|0.0250|50|0|
|r02 正题|1ng6A02|0.1772|32、31、29|14|
|r03 正题|1ng6A02|0.2538|27、23、2|21|
|r04 对照|2a28A00|0.0284|15|0|
|r05 正题|2a28A00|0.2598|33、34、33|11|

正题的 B 所在连续匹配段分别有 5、2、3 个采样点。各副本来自同一初始模型，副本间重复出现提供几何支持。抽样间隔 10 ns，不能确认帧间连续驻留、转移顺序、自由能或实验态。对照 A 与 B 相邻，间距 0.2 ps，另一条初速参考只用于核实局部相似性。对照未提供单态证据。两类题来自不同的模拟方案，指标宜分开报告。

<a id="selection"></a>
## 哪些组合被排除

[事前方案](PLAN.md) 和[原始输入摘要](preregistered.sha256)于[本地时间](registered.txt)登记。四域三温度的 345,600 个跨副本有向组合中，42,213 个通过几何和分离度筛选，21,431 个有 B 邻帧支持，14,580 个通过独立核实。1pyvA00、1rquA01 无合格正题。另检查 20,784 个短参考组合，9 个满足近同态几何要求，8 个有充分支持。详见[逐组计数](screen.csv)和[全部通过组合](sealed/passed.csv.gz)。后者用副本号乘每条帧数再加帧号作为索引，均从零开始。

首次独立挑选排名第一的正题导致两域的对照 A 均会被正题接受。按[兼容性补记](compatibility.md)联立原有排重与对照数量要求后，两个域首次相容的正题分别排第 533 和 602 位。额外正题排第 1,296 位。未降低标准，未接触本轮搜索或预测。正题均拒绝其他同长度公开 A。原始 A 和仅改末端的 A 均不能命中正题，刚体变换后的 B 均命中，镜像均未命中。正题保留原接触的 84.5%–97.8%。精确 B 的静态合格不保证动态复验通过。

<a id="replay"></a>
## 如何复核选题和判分

在本目录使用 Python 3.11.5、NumPy 2.4.6。完整重放实测墙钟 10.39 秒，用户 CPU 9.13 秒，系统 CPU 0.85 秒。未新启模拟。以下命令只校验现有成品。

```sh
shasum -a 256 -c seal.sha256
shasum -a 256 -c preregistered.sha256 compatibility.sha256 dependencies.sha256
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python -B check.py --replay
```

[prepare.py](prepare.py) 枚举并排名。[check.py](check.py) 从归档重读每一帧，检查 [judge.py](judge.py) 相对 [v3 原件](../../v3/trajectory/judge.py) 仅改白名单，调用 [v1 几何判据](../../v1/model.py) 并复核全部筛选记录。92 份可见历史坐标包括 [A1](../../../a1/v1/results/2026-12-29/run-01/public/split.json) 的 18 个起点与 6 个公开路径终点，及 B3 旧组的 34 对坐标。入选结构长度与上述历史坐标均不同。A1 其余隐藏配对的起点和终点共用序列，起点长度已排除重合。未读取其密封答案。未重用 [v3 轨迹结构域](../../v3/trajectory/cases.csv)。

<a id="sources"></a>
## 原始来源与核验范围

- [mdCATH 论文](https://www.nature.com/articles/s41597-024-04140-z)、[external.csv](../../../d1/v2/transfer/external.csv) 和 [downloads.csv](../../../d1/v2/transfer/runs/2026-12-29-D1-E02/downloads.csv) 记录来源、固定版本 URL 和历史 SHA-256 校验。结构域生物来源见 [1NG6](https://www.rcsb.org/structure/1NG6)、[1PYV](https://www.rcsb.org/structure/1PYV)、[1RQU](https://www.rcsb.org/structure/1RQU)、[2A28](https://www.rcsb.org/structure/2A28)。仅采用已有模拟坐标。
- [long.py](../../../d1/v2/transfer/long.py) 从原始存帧 4、14、…、394 提取 [heldout.npz](../../../d1/v2/transfer/runs/2026-12-29-D1-E02/long/heldout.npz)。本轮未重新下载 HDF5。按独立归档的 [B1 接触记录](../../../b1/v2/external/inputs/) 复算 403,800 个距离判定位，差异为零，见 [bitcheck.csv](bitcheck.csv)。这项检查验证抽帧与单位，两份归档共享原始轨迹。
- 短参考来自 D1-E02 的 [1ng6A02](../../../d1/v2/transfer/runs/2026-12-29-D1-E02/1ng6A02/) 和 [2a28A00](../../../d1/v2/transfer/runs/2026-12-29-D1-E02/2a28A00/)，使用 ff14SB、OBC2，`320_1` 和 `320_2` 对应副本 0、1。附加依赖见 [dependencies.sha256](dependencies.sha256)。[seal.sha256](seal.sha256) 固定本地文件内容，访问隔离由评测流程执行。
