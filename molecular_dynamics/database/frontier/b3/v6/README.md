# B3 新题盲评｜三套方法均未确认正题，另留一正一对照未揭盲

2026-12-31，按[事前方案](PLAN.md)新增三道正题、两道近同态对照。**主方法 shear 确认 0/3，对照告警 0/2，未通过。** 另外两套方法结果相同。搜索在提名前就没有满足隐藏终态判据的候选。保留原基线，暂不使用备用题。

[盲评顺序](#freeze) · [逐题结果](#cases) · [失败原因](#failure) · [费用](#cost) · [备用题](#reserve) · [复算和原件](#replay)

<a id="freeze"></a>
## 怎样隔离题目和预测

1. 先定[来源顺序 dc4a8500](https://github.com/Zerong-Sun/muscle/commit/dc4a8500)和[筛选程序 4413a1c6](https://github.com/Zerong-Sun/muscle/commit/4413a1c6)。按 [PDB 和 CATH 目录](catalog.csv)下载 320 份结构，下载均成功。[正题筛查 26 次、对照 90 次](screen.csv)，共取七题。未检查到的条目不计作失败。
2. 选题只读实验结构、历史起点、家族和序列，不看预测。五个正式起点逐一与 83 个旧起点及此前入组起点复查。两向归一化 TM 分数最高 0.474，无缺口序列一致率最高 25%。五个不同 CATH 家族和 UniProt 条目。[独立复核表](results/2026-12-31/02-audit/overlap.csv)仅包括正式组和旧题，选题阶段的完整排重记录随备用组封存。
3. 北京时间 16:43:20 [冻结题包、代码与五个 A 的摘要](locks.json)。搜索进程在独立临时目录运行，输入目录仅有五份匿名 A，采用 v4 的 [stage.py](../v4/stage.py)。同一组内不按得分增删题。16:44:06 [三方法回执全部落盘](results/2026-12-31/01-blind/receipts.json)，[提交 d1d21905](https://github.com/Zerong-Sun/muscle/commit/d1d21905) 后才打开 B 判分。评分与执行同机，隔离针对冻结程序，不代表外部第三方认证。
4. 独立重读原始 PDB，核对全部 A、B 坐标。原判分器仅更换题号白名单，三道精确 B 均通过静态准入，复制 A 均不命中正题。[五题校验](results/2026-12-31/01-blind/shear/scores/reference_gate.csv) · [复算日志](results/2026-12-31/02-audit/recheck.txt)

<a id="cases"></a>
## 每道题发生了什么

表中提名和双复验通过按提名计，其余按题解释。每题每法五分支、每分支六种子。RMSD 是去首尾各三位后刚体配准的内部均方根偏差，单位 nm。核磁模型共享观测约束，不提供两个动力学稳态的证据。对照来自同一晶体的不同链，题型与测量方法相关，不能据此估计总体误报率。[题源及原件摘要](exam/cases.csv) · [逐方法明细](results/2026-12-31/02-audit/cases.csv)

| 题与实验来源 | 起点 → 参照 | RMSD | shear 提名 / 双复验通过 | 结论 |
|---|---|---:|---:|---|
| n01 [1CXW](https://www.rcsb.org/structure/1CXW) | A 链模型 10 → 23 | 0.1543 | 24 / 2 | 未确认 |
| n02 [1D9N](https://www.rcsb.org/structure/1D9N) | A 链模型 1 → 3 | 0.1813 | 50 / 3 | 未确认 |
| n05 [1CG7](https://www.rcsb.org/structure/1CG7) | A 链模型 6 → 19 | 0.2368 | 29 / 0 | 未确认 |
| n03 [1PCF](https://www.rcsb.org/structure/1PCF) | C → H 链 | 0.0278 | 29 / 1 | 无告警 |
| n04 [1RV1](https://www.rcsb.org/structure/1RV1) | A → B 链 | 0.0229 | 77 / 15 | 无告警 |

<a id="failure"></a>
## 哪个环节最先失败

每法每正题合并直接与混合分支共享的候选池，共六池，每池 64 个。三种方法每道正题均有 **0/384** 个原始候选进入距 B 0.14 nm 的半径。再查每法每正题的 2,400 个探索存帧，包含共享分支，不当作独立样本。[逐级损失](results/2026-12-31/02-audit/failures.csv)

- n01 的 shear 有 23 帧进入半径，最近 0.13052 nm，但全部离 A 更近或等距。selective、reach 分别有 16、14 帧进入，也均不满足更靠近 B 的要求。
- n02、n05 的 shear 最近分别为 0.14976 和 0.14496 nm。三法所有探索帧均在半径外。不能通过增加现有提名的复验次数解决本轮的覆盖缺口。

**后续只改变候选生成方式。** [已公开的 49 题](results/2026-12-31/02-audit/exposed.csv)包括[原 44 题](../../a1/v2/results/2026-12-31/01-p0/a1_exposed.csv)和本次五题，均限开发回归。下轮用本次五题与 a05 误报对照一起检查。固定每池 64 个、入选数、复验和判据，先比较原始池覆盖与误报。冻结新方法后再由独立评测端决定是否动用备用组。备用样本很少，即使命中也需更多独立来源。

<a id="cost"></a>
## 各方法的计算费用和拒绝数

[450 次运行](results/2026-12-31/02-audit/methods.csv)共 2,304,000 个简化搜索步。未提名按运行计，复验拒绝、通过后未归属按提名计。墙钟含各方法编译和初始化，CPU 按逐次搜索加总。均不包括下载、出题和独立评分。所有正题到预算终点仍未确认，没有成功成本或物理等待时间。

| 方法 | 未提名 / 150 次 | 提名 | 拒绝 | 双复验后未归属 | CPU 核秒 | 墙钟秒 |
|---|---:|---:|---:|---:|---:|---:|
| shear | 93 | 209 | 188 | 21 | 13.22 | 14.49 |
| selective | 99 | 168 | 158 | 10 | 13.92 | 16.80 |
| reach | 91 | 218 | 201 | 17 | 12.97 | 14.20 |

每题每分支的确认或告警均为 0/6，Wilson 95% 区间为 0–39.03%。种子区间不代表跨题不确定性。[shear](results/2026-12-31/01-blind/shear/scores/summary.csv) · [selective](results/2026-12-31/01-blind/selective/scores/summary.csv) · [reach](results/2026-12-31/01-blind/reach/scores/summary.csv)

<a id="reserve"></a>
## 如何保留备用组

[reserve.fernet](reserve.fernet) 包含另两题、原件和完整筛选记录。已核验密文可复原到[预先封存摘要](locks.json)，未向搜索器发放起点、未运行、未计分。题号仅在各自题包内唯一。密钥在本机 Git 忽略目录 p0/private/dynamic-b3-reviewer/2026-12-31-v6，未提交。事前方案要求备用组留在评测端。为便于恢复，库内额外保留加密归档，未提交可读题包。原始结构为公开数据，筛选规则可复现，密封防止意外读到答案。参测端不得重建题包或读取评测端目录。

<a id="replay"></a>
## 如何离线重判

在本目录执行。B3 使用 Python 3.9.6 和 NumPy 1.26.2。独立来源检查另用 Python 3.11、NumPy 2.4.6、Biopython 和 tmtools 0.3.0。只访问已揭盲的五题。所有原始预测、摘要、费用、提名、逐帧诊断和参照已保留。

```sh
w=$(mktemp -d)
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/python3 -B audit.py "$w/check"
python -B exposed.py "$w/check/exposed.csv"
python -B provenance.py "$w/check/overlap.csv"
for f in "$w/check/"*.csv; do cmp "$f" "results/2026-12-31/02-audit/$(basename "$f")"; done
```

[PLAN.md](PLAN.md) · [目录指纹](inputs.txt) · [下载 1](fetch000.csv) · [下载 2](fetch060.csv) · [catalog.py](catalog.py) · [fetch.py](fetch.py) · [panel.py](panel.py) · [trial.py](trial.py) · [audit.py](audit.py) · [provenance.py](provenance.py) · [exposed.py](exposed.py) · [reserve.py](reserve.py) · [原始结构](exam/sealed/) · [全部预测与结果](results/2026-12-31/01-blind/)
