# B3 第八轮｜局部运动与高阶模式未改善独立发现，保留原基线

2026-12-31。按[事前方案](PLAN.md)只改候选生成，完成八题回归、七种分项比较和七道新题盲评。**主方法 anchored 和对照 compact 均确认 0/4，告警 0/3。** 新方法让部分接触变化保持更久，但与目标相符的变化没有增多。另有一正一对照未发放。下一轮优先检验 opening，当前仅有回归证据。

[盲评](#blind) · [接触保持](#contacts) · [分项回归](#regression) · [隔离和预算](#protocol) · [下一轮](#next) · [复算与来源](#replay)

<a id="blind"></a>
## 四道新正题均未形成合格提名

每法每道正题有 384 个原始候选、48 个入选点和 2,400 个探索存帧。四题合计每法 **0/1,536 个原始候选**进入距 B 0.14 nm 的范围。下表的距离是去掉两端各三位后，经刚体配准的内部均方根偏差。表中前者为 anchored，后者为 compact。[逐级覆盖](results/2026-12-31/analysis/coverage.csv) · [题目来源](exam/cases.csv)

| 正题 | 原始池最近距离（nm） | 探索最近距离（nm） | 最先未满足的条件 |
|---|---:|---:|---|
| p04 [1O7C](https://www.rcsb.org/structure/1O7C) | 0.1771 / 0.1818 | 0.1313 / 0.1340 | 分别有 19、15 帧进入半径，都没有更靠近 B |
| p05 [1N27](https://www.rcsb.org/structure/1N27) | 0.1726 / 0.1667 | 0.1117 / 0.1058 | 各有一帧通过隐藏几何判据，末三帧不连续，且离 A 太近 |
| p06 [1CN7](https://www.rcsb.org/structure/1CN7) | 0.2222 / 0.2249 | 0.1513 / 0.1519 | 无探索帧进入半径 |
| p07 [1VGH](https://www.rcsb.org/structure/1VGH) | 0.1769 / 0.1792 | 0.1253 / 0.1145 | 分别有 14、20 帧进入半径，都没有更靠近 B |

p05 两法均在种子 31905 的混合分支、节点 18 短暂匹配。末三帧的接触变化分别为 3、2、2 对和 2、1、1 对，未满足每帧至少三对的要求。[逐段失败记录](results/2026-12-31/analysis/loss.csv)

四道正题的精确 B 均[通过准入](results/2026-12-31/blind/anchored/scores/reference_gate.csv)。两法分别提名 51、52 次，其中 4、1 次通过双复验，均未匹配隐藏终态。三个近同态对照 [2UX2](https://www.rcsb.org/structure/2UX2)、[4FD9](https://www.rcsb.org/structure/4FD9)、[3KSE](https://www.rcsb.org/structure/3KSE) 分别按题判定，两法均零告警。正题为核磁模型，对照为晶体链，题型和实验来源相关。不能据此推断总体误报率或动力学稳态。

<a id="contacts"></a>
## 更多接触变化是否指向目标

对每次从入选候选直接出发的探索段，记录起始时相对 A 跨过 0.77–0.83 nm 缓冲带的残基对。逐对检查同一变化是否在末三帧都保留，再与 B 的变化取交集。这是揭盲后诊断，不影响排序或验收。两分支共享起点，以下次数不是独立样本量。[字段与算法](audit.py) · [逐题统计](results/2026-12-31/analysis/contacts.csv)

| 四道新正题，按 384 次发射计 | anchored | compact |
|---|---:|---:|
| 末三帧每帧至少三对变化，可为不同对 | 278 | 266 |
| 至少三对初始变化持续到末三帧 | 169 | 163 |
| 其中至少三对还与 B 一致 | 7 | 10 |
| 通过全部公开的探索段门槛 | 46 | 48 |

与 B 一致的这 7 次和 10 次均来自 p07。其余三题均为零。仅凭接触总数会高估改进。两法在四题中各有 120 次运行，只有 23 次至少提名一次。[逐题复验和拒绝原因](results/2026-12-31/analysis/cases.csv)

<a id="regression"></a>
## 局部环段、高阶模式和接触投影分别起了什么作用

开发集为 [v6 五题](../v6/exam/cases.csv)、[v7 两题](../v7/reserve/cases.csv)和旧误报 a05。v7 题号在本轮回归记作 r01、r02。按[初次筛选](results/2026-12-31/dev.csv)、[自适应权重](results/2026-12-31/second.csv)、[远距离接触试验](results/2026-12-31/patch.csv)记录每个候选池。没有把不同方法的候选合并供挑选。

[主方法](anchored/generator.py)在 compact 的接触图上，把第 9–16 个非平移模式与稀疏接触区的局部弧段转动叠加，按第一与第三个非平移特征值的比值缩放。弧段按起点几何选择，未做二级结构注释。生成时只调整至多六对弱接触的距离，积分中不加约束。主方法在旧 n05 保留两次原始几何匹配和一次入选，故进入完整回归。该题末三帧仍仅变化 1、0、1 对。

| 四道旧正题 | 原始匹配 / 入选 | 几何匹配帧 / 末三帧均匹配段 | 至少保留三对初始变化 / 同时与 B 相符的次数 |
|---|---:|---:|---:|
| [compact](../v7/compact/generator.py) | 2 / 1 | 11 / 1 | 89 / 2 |
| [仅加局部弧段](loop/generator.py) | 1 / 0 | 0 / 0 | 98 / 4 |
| [仅加高阶模式](high/generator.py) | 0 / 0 | 5 / 0 | 66 / 4 |
| [两者等权叠加](joint/generator.py) | 1 / 0 | 0 / 0 | 91 / 1 |
| [仅做接触投影](contact/generator.py) | 1 / 0 | 0 / 0 | 102 / 2 |
| [等权叠加并投影](coupled/generator.py) | 1 / 0 | 0 / 0 | 97 / 2 |
| [限制序列间隔](interface/generator.py) | 1 / 1 | 11 / 1 | 102 / 2 |
| [加强接触张开](opening/generator.py) | 1 / 1 | 11 / 1 | 154 / 10 |
| [anchored](anchored/generator.py) | 2 / 1 | 9 / 1 | 84 / 1 |

[汇总表](results/2026-12-31/analysis/summary.csv)中每法原始候选 1,536 个，入选 192 个，发射 384 次。compact 沿用上轮冻结结果，其余均实跑。七种分项比较和主方法均未确认正题。opening 在四题上保持初始变化的次数均增加，但只在 n05 命中一个原始候选，末三帧变化 4、3、0 对。它在盲评后补做了四道**旧对照**，131 次提名、2 次双复验通过、零告警。[旧对照复算](results/2026-12-31/control-replay.txt)不计入独立盲测。

<a id="protocol"></a>
## 怎样保证一轮只揭盲一次

1. [预案 d05c1fc4](https://github.com/Zerong-Sun/muscle/commit/d05c1fc4)先于下载。排除上轮目录后，从[新目录](catalog.csv)下载 [320 份原件](fetch000.csv)，均成功。[筛查 243 次](screen.csv)，选出四正三对照和一对备用组。[封存摘要](locks.json)在开发前提交。正式组重新读取实验结构，与 90 个旧起点及先前纳入的正式题核对，最高双向 TM 分数 0.4954，最高无缺口序列一致率 23.53%。[来源复核](results/2026-12-31/analysis/overlap.csv)
2. [方法冻结 fdfea265](https://github.com/Zerong-Sun/muscle/commit/fdfea265)后只发七份匿名 A。两法全部 [420 次预测回执](results/2026-12-31/blind/receipts.json)在[提交 aac05572](https://github.com/Zerong-Sun/muscle/commit/aac05572)后才释放答案。评测与搜索采用同机独立进程，未做外部第三方认证。[58 道已公开题](results/2026-12-31/analysis/exposed.csv)均限回归。另两题未发放，原件及详细选题过程保留在[密封档](reserve.fernet)，可恢复性已核验。密钥仅在本机忽略目录 p0/private/dynamic-b3-reviewer/2026-12-31-v8。
3. 五分支、六种子、每池 64 选 6+2、每次 5,120 步，提名和复验不变。三个不调用生成器的分支逐帧配对一致。每题每分支确认或告警均 0/6，Wilson 95% 区间 0–39.03%。[anchored](results/2026-12-31/blind/anchored/scores/summary.csv) · [compact](results/2026-12-31/blind/compact/scores/summary.csv)
4. 新增七种分项试验 840 次，完整回归 240 次，盲评 420 次，补查旧对照 120 次，共 1,620 次、8,294,400 步。各批次合计 211.74 CPU 核秒、222.39 墙钟秒，后者含编译，均不含选题、静态筛选与判分。[分批成本](results/2026-12-31/analysis/costs.csv)中盲测两法分别耗用 21.56、21.09 CPU 核秒。每次 0.5 CPU 核秒时所有盲测轮次均已完成，[等费用结论](results/2026-12-31/analysis/budget.csv)相同。正题到预算终点仍未确认，无首次成功费用。

<a id="next"></a>
## 下一轮先检验接触变化的方向

采样组在两周内用已公开题比较 opening 和原基线。起点只用 A，分开观察接触张开和闭合、候选覆盖与同对保持。优先解决 n05 最后一帧丢失接触和 p05 回到 A 附近的问题。若同对保持改善但几何覆盖仍下降，继续开发。覆盖与保持共同改善、既有对照零告警且程序冻结后，再由独立评测端启用新题。不得用已揭盲的七题再次宣称独立验证。

<a id="replay"></a>
## 如何复算及追查失败

在本目录执行。原评测用 Python 3.9.6、NumPy 1.26.2。来源检查另用 Python 3.11、Biopython、tmtools 0.3.0 与 NumPy 2.4.6。无须读取备用题。首次开发筛选因距离向量覆盖索引而中止，改用独立索引后全量重跑。补查旧对照时同名模块导入失败，已在运行前修正导入顺序。两次均未产生计分结果。[复核日志](results/2026-12-31/verified.txt)

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
w=$(mktemp -d)
/usr/bin/python3 -B replay.py
/usr/bin/python3 -B controls.py verify
/usr/bin/python3 -B audit.py "$w/check"
/usr/bin/python3 -B summary.py "$w/check"
python -B register.py "$w/check"
for f in "$w/check/"*.csv; do cmp "$f" "results/2026-12-31/analysis/$(basename "$f")"; done
```

[筛选程序](panel.py) · [目录指纹](inputs.txt) · [方法生成](design.py) · [静态筛选](probe.py) · [回归](run.py) · [协议](protocol.json) · [盲测执行](blind.py) · [判分重放](replay.py) · [分析](audit.py) · [追加对照](controls.py) · [汇总](summary.py) · [排重](register.py) · [全部结果](results/2026-12-31/)
