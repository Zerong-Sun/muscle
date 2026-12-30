# B3 独立参照｜用同协议轨迹核验 Villin 的侧链转动

本目录用于 2026 年 12 月 29 日的 [B3 隐藏终态试验](../../../../../../../prd/dynamic_protein_generation.md#b3)。搜索端只拿 [起点 A](public/start.pdb)、约定的物理参数和通用侧链定义。评测端从 A 独立发射四条 100 ps 轨迹。**每个目标是一个残基的一种局部转角，不能据此确认整条蛋白的第二稳态。** 搜索输出冻结后方可查阅[封存结果](sealed/README.md)。

[输入和隔离](#input) · [如何判定](#rules) · [运行记录](#run) · [复核](#check) · [来源](#files)

<a id="input"></a>
## 如何确保搜索和参照从同一个 A 出发

[原始 PDB](../../../../generation/villin_four_19001.pdb) 收录多个不连续的短程模型。[提取程序](extract.py)只读取第一条 MODEL 的 582 个原子及 TER，丢弃文件头中其他起点的注释。按原子在链 A 内的顺序映射，保留 35 个残基。此处 A 为已有短模拟形成的坐标。其他模型没有用作参照。程序读取 A 后只校正与氢原子相连的键长，容差 10⁻⁶，不做能量最小化。四条参照共用投影后 A，初速度和恒温噪声各用独立正种子。

[最初协议](protocol.json)在计时试跑前锁定，[清单](preregistered.sha256)包含 A。计时后在参照启动前锁定[OBC2 计算实现变更](amendment.json)和[角度规则程序](rotamers.py)，详见[补充清单](amended.sha256)。参照只读 A、力场和本目录文件，不读取搜索预测。共享工作区采用角色和程序隔离，校验清单可检测提交后改动，不提供文件访问控制。

<a id="rules"></a>
## 什么证据足以认定局部转角出现过

1. 只取第 4 至 32 位，去掉 PRO、GLY、ALA。首个侧链二面角 χ1 由 N、CA、CB 和第四原子确定。第四原子依次尝试 CG、OG、OG1、CG1、SG。三种中心为 −60°、60°、180°。A 取圆周距离最近的一个，并列按上述顺序处理。候选全集保留每个可定义位置的另外两种中心。
2. 从 0.2 ps 起，每 0.2 ps 存一帧。连续 26 个记录点首末相隔 5.0 ps，全部离同一中心不超过 45°，且至少 21 个不超过 30°，才算一个合格窗口。只验证记录点，采样间隔内的短暂离开仍可能漏掉。
3. 至少两条不同参照分别存在合格窗口才记为目标。重叠窗口、同一参照内的再访均不算独立重复。其余全部记为未知。未在有限参照中匹配的候选仍可能成立，不能直接算作确定误报。
4. 每个目标取编号最小的合格参照，找到其首个合格窗口，取最接近中心的一帧。归档原始坐标和便于查看的整条蛋白 PDB。PDB 为 Å，保留三位小数。盲评从未舍入的 nm 坐标计算。代表结构只给出该局部转角的一种背景，不增加额外的全局终态匹配要求。

同时复核 2 ps、10 ps 窗口和 5 ps 内外限收紧至 40° 的结果。内限保持 30°，所需比例至少 80%。对照另外打乱每条轨迹的非零时刻，保留同一帧内的全部侧链。高占有率可能在打乱后仍保留连续片段，不能把打乱后每个阳性都归为伪状态。

<a id="run"></a>
## 实际运行有哪些变更和失败

- OpenMM CPU，单进程单线程，四进程并发。每条 50,000 步，2 fs 一步，LangevinMiddle 320 K，摩擦系数 1 ps⁻¹。蛋白力场 ff14SB，隐式溶剂 OBC2，不截断非键作用，限制与氢原子相连的键长，每步去除质心平动。未显式模拟水、离子或质子化交换，pH 没有实测标签。
- [默认实现试跑](sealed/results/2026-12-29/r01/pilot/rep0.json)单线程推进 1,000 步用 39.43 秒。同一 A 转为 OpenMM 内置 GBSAOBCForce 后，[对照试跑](sealed/results/2026-12-29/r01/pilot/compare.json)用 8.94 秒，总力相对二范数差约 3.43 × 10⁻⁷。试跑输出频率不同，计时只用于安排工期，无加速结论。两次试跑进程含启动分别耗时 39.91 和 9.64 秒，后者还含两版的单帧对照。正式参照和搜索均使用[相同内置核参数](compare.py)，未混合两版轨迹。
- 22:47:27（UTC+8）首次正式启动的四个进程在建模时都因函数包装使 OpenMM 无法识别 drudeMass 参数而退出。各进程耗时 0.40–0.41 秒，未走积分步。[旧实现与失败日志](sealed/results/2026-12-29/r01/failed/)保留。改为直接在原生建模后转换 OBC2，再以原种子发射，其他设置不变。
- 22:47:43（UTC+8）重新同时启动四条独立参照。逐次进程、系统散列、种子、步数和耗时见[成本表](sealed/results/2026-12-29/r01/costs.csv)。[归档目录](sealed/results/2026-12-29/r01/)存有各进程的时间日志。日志中 real 含 Python 启动和退出，成本表的 wall_s 从读取 A 起，cpu_s 为进程 CPU 时间。其他工作并发，不能将各进程时长之和等同于整批等待时间。

<a id="check"></a>
## 如何从归档独立还原判分结果

从仓库根目录执行。离线复核只需要 Python 和 NumPy，会重读原始 A，比对 SHA-256，在临时目录用 [adjudicate.py](adjudicate.py) 重建所有表格和代表 PDB，再用另一种二面角公式和独立的连续窗口计数检查全部目标。就地保有原始轨迹时，可加参数 `checkpoints/r01` 逐一比对原件摘要。

```sh
p="$PWD/.venv/bin/python"
cd molecular_dynamics/database/frontier/b3/v2/atomic/reference
"$p" -B verify.py
shasum -a 256 -c seal.sha256
```

重新模拟需 OpenMM 8.6.1 和 NumPy，原运行使用 Python 3.13.5、OpenMM 8.6.1.dev-b399af4、NumPy 2.5.5。以下命令从本目录执行，使用新临时目录。另选环境时将 python3 换成对应解释器。不同硬件和引擎实现可能使连续轨迹分歧，应另立运行号。复算封存答案以归档坐标为准。

```sh
export OPENMM_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
tmp=$(mktemp -d)
python3 -B extract.py "$tmp/start.pdb"
cmp public/start.pdb "$tmp/start.pdb"
for rep in 1 2 3 4
do
  python3 -B production.py "$tmp/raw" "$rep" > "$tmp/rep$rep.log" 2>&1 &
done
wait
python3 -B adjudicate.py "$tmp/raw" "$tmp/new"
```

<a id="files"></a>
## 哪些文件可供独立核实

- [villin_four_19001.pdb](../../../../generation/villin_four_19001.pdb) · [第一帧 start.pdb](public/start.pdb) · [protocol.json](protocol.json) · [amendment.json](amendment.json)
- [默认实现计时 simulate.py](simulate.py) · [同帧对比 compare.py](compare.py) · [正式模拟 production.py](production.py) · [角度定义 rotamers.py](rotamers.py) · [独立复核 verify.py](verify.py) · [清单生成 seal.py](seal.py) · [摘要模板 report.txt](report.txt)
- [判分资料](sealed/README.md) · [检查清单 seal.sha256](seal.sha256)。[归档数组 samples.npz](sealed/results/2026-12-29/r01/samples.npz)保留各时刻所有 Cα 及 χ1 的原始原子坐标、步数、能量、二面角和目标代表帧的完整坐标。本机完整过程坐标留在忽略同步的 `checkpoints/r01/`，散列记入成本表。只用归档数组即可独立复算全部判分。
