# 腺苷酸激酶 V10｜仅用开放态未通过，加入已知闭合态的 16 个距离后通过一条路径

2026-12-30。在 [V6](../v6/README.md) 的同一公开几何挑战中，开放组只用 4AKE，三条入选路径均未通过全原子校正后的双初速检验。条件组使用来自 1AKE 的 16 个中心间距，三条中有一条通过。**目标晶体同时提供了条件和评分参照，只能说明已知约束下可以重建候选几何。** 直接法没有命中，不能计算同精度速度比。[预案](PROTOCOL.md) · [开放组判定](results/2026-12-30/open-analysis/decision.json) · [条件组判定](results/2026-12-30/conditional-analysis/decision.json)

[结果](#results) · [输入与判据](#method) · [计时](#cost) · [复核](#replay) · [来源](#sources)

<a id="results"></a>
## 哪一条在校正后保留闭合接触

下表汇总[开放组原始端点](results/2026-12-30/open-analysis/raw.csv)、[条件组原始端点](results/2026-12-30/conditional-analysis/raw.csv)及两组路径检查。原始端点只检验 Cα 几何。每组 12 个候选中抽 3 条做全原子校正，其余候选未做传播，不能据此推断它们能否保持。

| 组别 | 原始端点合格 | 入选编号 | 末端两次都合格 | 再过顺序和结构检查 |
|---|---:|---|---:|---:|
| [开放组](results/2026-12-30/open-analysis/paths.csv) | 4/12 | 2、4、9 | 0/3 | 0/3 |
| [条件组](results/2026-12-30/conditional-analysis/paths.csv) | 3/12 | 3、4、9 | 1/3 | 1/3 |

- 开放组原始端点合格编号为 2、7、10、11，只有 2 号被抽中。该同步路径的第一次末端发射只在 200 fs 时单帧通过。末三帧两次分别恢复 10、10、10 对和 10、9、9 对，均低于每帧至少 11 对的要求。[逐帧表](results/2026-12-30/open-analysis/jump-frames.csv)
- 条件组的 3 号同步路径按已知距离变化量推进 105%。两次末端发射在 100–500 fs 的五个观测时刻都通过，首次满足连续三帧的时刻均为 300 fs。两次末三帧分别恢复 11、12、11 对和 14、11、11 对。[逐帧表](results/2026-12-30/conditional-analysis/jump-frames.csv)
- 对 3 号路径，两次末三帧的 LID 平均进度为 0.967 和 0.967，NMP 为 0.905 和 0.858。核心对齐后，到目标的全链 Cα 均方根偏差平均为 0.172 和 0.176 nm。起点到目标为 0.797 nm。[发射汇总](results/2026-12-30/conditional-analysis/jump-shots.csv)

该候选对应的抽样校正系数为 0.7573。按三组运动次序平均，条件组路径合格的校正点估计为 0.2524。它只针对四档等权的提案设计，不能解释为闭态占比或真实跃迁概率。

<a id="method"></a>
## 两组分别用了多少目标信息

开放组使用 [4AKE](../v6/input/4AKE.pdb) 的 A 链。沿用 LID、NMP 分别到 10–17 位环区的距离，再加入 LID 与 NMP 域间距离，测试四档收缩。生成阶段不读取 [1AKE](../v6/input/1AKE.pdb)，但已知 V6 的结果，属于开发复验。

条件组分别把 LID 与 NMP 分成两个子区，计算四个子区到 10–17、65–75、175–185 位三个核心区的 12 个中心间距，再加两个域之间 4 个子区中心间距。读取 1AKE 的这 16 个距离，以 4AKE 为起点，分别推进距离差的 85%、95%、100%、105%。条件和无条件两组的可用信息不同。两种晶体配体条件也不同，不能据此宣称发现未知构象。

[生成程序](generate.py)对同步、LID 先行、NMP 先行三种顺序各生成四条，推进 16 个增量。在每组中用均匀分布与基于紧凑度的分布等量混合抽一条，纠正选择时按 1/(4p) 加权。每条入选路径取第 5、11、16 个增量，用局部刚体变换恢复全部原子。各节点独立最小化，两个中间点各发射一次，末端用不同初速发射两次。每段 0.5 ps，无目标引导势。每组共 12 次、3,000 步。沿用 [V6 体系与速度种子](../v6/run.py)，两组共享随机流，不能视作两次独立验证。

[评分规则](../v6/PROTOCOL.md#test)要求末三帧逐帧达到两域进度至少 0.65、剩余偏差至多 55%、27 对闭合新接触恢复至少 40%，同时通过核心偏差和骨架几何检查。另要求两个中间点至末端的进度回退不超过 0.10，最小化后与末帧无 Cα 手性翻转。两组都未发现手性翻转。各节点独立启动，不能拼接成连续的分子动力学转移轨迹。

<a id="cost"></a>
## 计入目标提取、未入选候选与验收后耗时多少

计时单位为秒。中间三行的生成、最小化和传播均已包含在子进程小计内。[开放组运行记录](results/2026-12-30/open/jump.json) · [条件组运行记录](results/2026-12-30/conditional/jump.json) · [开放组总时长](results/2026-12-30/open-analysis/total.json) · [条件组总时长](results/2026-12-30/conditional-analysis/total.json)

| 项目 | 开放组 | 条件组 |
|---|---:|---:|
| 复用 V6 初态制备，按全额计 | 7.181 | 7.181 |
| 全部候选生成、筛选及全原子恢复 | 1.202 | 1.057 |
| 九个起点最小化 | 70.375 | 55.763 |
| 传播与记录 | 9.981 | 8.973 |
| 运行进程小计，含初态复制与系统准备 | 82.498 | 66.318 |
| 独立复算与验收 | 1.192 | 1.214 |
| 恢复评分所需拓扑 | 0.00077 | 0.00072 |
| **最终总计 all_s** | **90.872** | **74.714** |

条件组的目标坐标读取和距离计算计入生成项。获得目标晶体的实验和下载费用未知。两组主要开销均是最小化。V6 直接法复用原结果 23.332 秒，零命中，两组也没有同等输入和重复计时，无法支持等精度或百倍速度结论。

[paired.py](paired.py) 已完成传播，最初的评分入口漏复制手性检查所需的 initial.pdb。[score.py](score.py) 从 V6 归档恢复该拓扑并核对 SHA-256，再调用原评分逻辑。没有重做模拟或改变预案。decision.json 中的 total_s 未含这一步，total.json 中的 all_s 已补计成功恢复费用。早期失败评分尝试不计入正式总额。

<a id="replay"></a>
## 如何离线重算或重做实测

从仓库根目录执行，需同时检出 V6 与 V10 实际数组，包括 Git LFS 对象。保留断言。离线测试还会模拟缺失或篡改拓扑的情形。复算把两个组的原件复制到临时目录，复用原始计时，不启动 GPU，不覆盖归档。

```sh
cpu="$PWD/.venv/bin/python"
md="$PWD/outputs/dynamic/c5/env/bin/python"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd molecular_dynamics/database/frontier/b4_c1_c2/v10
"$cpu" -B test_adk_v10.py
tmp="$(mktemp -d)"
cp -R results/2026-12-30/open results/2026-12-30/conditional "$tmp/"
"$cpu" -B score.py --root "$tmp" --previous results/2026-12-30
```

另做 GPU 实测需 OpenMM 8.6.1、OpenCL 和 V6 的初态原件。接续上述目录，用未创建的新目录并重新计时。

```sh
"$md" -B paired.py run --root results/new-run
"$md" -B score.py --root results/new-run
```

<a id="sources"></a>
## 原始文件与来源

- RCSB PDB 的 [4AKE](https://www.rcsb.org/structure/4AKE) 和 [1AKE](https://www.rcsb.org/structure/1AKE) · [V6 正式对照](../v6/results/2026-12-30/Analysis/decision.json) · [评分实现](../v6/evaluate.py)
- [PROTOCOL.md](PROTOCOL.md) · [protocol.sha256](protocol.sha256) · [test_adk_v10.py](test_adk_v10.py) · [开放组时钟 wall.json](results/2026-12-30/open/wall.json) · [条件组时钟 wall.json](results/2026-12-30/conditional/wall.json)
