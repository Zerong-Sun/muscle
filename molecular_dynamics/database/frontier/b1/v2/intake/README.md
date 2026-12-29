# 1kwgA03 同协议盲复验入口｜旧数据回放通过，尚未收到新副本

2026-12-29。每个温度单独接收三条独立的全留出生产副本。现在只有[旧轨迹回放](results/2026-12-29/01-v1-replay/run.json)，**新增副本为 0**。两个温度仍只保留连续坐标。未用真实新增数据验证接收成功路径。

[准备材料](#input) · [执行与复算](#run) · [判据和限制](#limits) · [记录与来源](#refs)

<a id="input"></a>
## 新副本由谁交付和核对

1. 数据提供方按[空清单](manifest.template.json)填写 `manifest.json`，温度填 320 或 348 K。冻结选取顺序及前三条符合协议的独立运行，记录各自的运行号、随机流标识、原始数据地址和文件 SHA-256。运行号以英文字母开头，长 3–80 位，只含英文字母、数字、下划线或连字符。来源地址采用含 `://` 的 URI。每条提供 `<run_id>.log` 原运行记录和 `<run_id>.npz`。所有文件放在同一目录。
2. 每份 NPZ 恰好三个数组。按原 HDF5 的 `pdbProteinAtoms` 原子顺序提交 `coords`，float32，形状 (400,799,3)，单位 Å。提交首批 400 个连续生产帧，不含共享平衡快照，不拼接或挑段。整数向量 `time_ps` 长 400，非负，同批起点一致，间隔 1,000 ps。标量 `temperature_K` 写目标温度。
3. 核验人看原件、日志与此前批次，在运行分析之前按[核验模板](review.template.json)填写 `review.json`。核对起始平衡末态、原子次序、体系准备、力场和溶剂、生产参数、时钟与完整性，确认各条独立初速或随机流，且未依据投影结果筛选。记录核验人、含时区的 ISO 8601 时间、核验依据和 `manifest.json` 的 SHA-256。仅在逐项确认后将相应字段置为 true。

<a id="run"></a>
## 如何重放或接收

在仓库根目录执行。轻量回放只需 NumPy。原坐标回放和新批次另需 h5py、MDTraj 及[指定 HDF5](../replicas/README.md#rerun)。下方 `REF` 指向原件，`BATCH` 指向待核验输入目录。每次另建输出，接收前保留来源文件。

```sh
d=molecular_dynamics/database/frontier/b1/v2/intake
w=$(mktemp -d)
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B "$d/test_intake.py"
.venv/bin/python -B "$d/intake.py" "$w/replay" --replay
python -B "$d/intake.py" "$w/raw" --replay --reference "$REF"
# 仅在新增批次通过人工审核后运行
python -B "$d/intake.py" "$w/new" --submission "$BATCH" --reference "$REF"
```

<a id="limits"></a>
## 程序如何拒收和判定

[接收程序](intake.py)核对协议声明、来源散列、运行号、随机流、时钟与 Cα 间距。逐帧比较所有 Cα 对距离。最大差不超过 0.002 Å 时拒收，包括批内重复、切片重叠及与原文件全部 11,140 帧的重复。该阈值用于识别近似复制，能容忍刚体变换。重度扰动、不同批次之间复用或虚假来源仍依赖人工复核。散列只能核对内容，无法证明独立性。

用[既定程序](../replicas/followup.py)读取 v1 主模型，其余变体只用原 0、1 号拟合，先重现原 26 条判定。新批次只评价三条新轨迹，逐温度沿用[全部门槛](../../v1/PROTOCOL.md#gate)。查看 `run.json` 的模式、来源、事件、失败项及文件散列。拒收或运行出错时状态为 rejected。通过全部检查也仅标为 candidate_for_review，禁止发放状态概率、时钟或训练标签。

<a id="refs"></a>
## 回放核验与出处

[原件回放](results/2026-12-29/01-v1-replay/run.json)从六条旧留出轨迹重建，逐项核对特征和标签，用浮点容差核对投影与统计。两温度各 13 项均复现原判定，见 [320 K](results/2026-12-29/01-v1-replay/320-variants.csv)、[348 K](results/2026-12-29/01-v1-replay/348-variants.csv)。本次耗时 10.452 墙钟秒、10.356 CPU 核秒，未使用 GPU，不计原模拟、环境准备与测试。货币成本未知。[六项测试](test_intake.py)覆盖归档散列、旧数据回放、重复与刚体变换、时钟与温度错误、核验缺失、运行不足与重用。来源见 [mdCATH 及加工说明](../../v1/FEATURES.md#sources)、[旧副本清查](../replicas/README.md)。
