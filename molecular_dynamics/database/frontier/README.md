# 动态蛋白质研究｜评测、采样与训练结果

[V29–V41 本地复验](b4_c1_c2/TRANSFER.md)在三个新增真实结构域测试协同变换。48 次新初速试探中 4 次通过整体检查，全部为 1kwgA03 闭到开。暂无双向重现或等精度加速结论。[单域复验](b4_c1_c2/v41/README.md) · [计划](b4_c1_c2/TRANSFER.md#next)

[V22–V28 主线联合研究](b4_c1_c2/JOINT_SAMPLING.md)在 1gcyA02 生成的 3 号、7 号候选保持开放至 5 ps，但单用副本 4 未通过。仅作为开发候选。[复验曲线](b4_c1_c2/v28/README.md) · [后续计划](b4_c1_c2/JOINT_SAMPLING.md#next)

[B4、C1、C2 联合研究 V14–V21](b4_c1_c2/EVENT_FRAMEWORK.md)已合入主线。直接生成 16 条路径，12 条通过几何筛选，深入复验 8 条，局部保持 2 条、整体通过 0 条。[逐项对照](b4_c1_c2/v18/README.md) · [下一轮计划](b4_c1_c2/EVENT_FRAMEWORK.md#next)

[三个真实蛋白体系的跨构象实验](b4_c1_c2/CROSS_STATE.md)已完成 V6–V13。可交付几何候选，尚未证明跨稳态等精度百倍加速。[结构和曲线](b4_c1_c2/v13/README.md#structure) · [实测成本](b4_c1_c2/cross_state.csv)

2026 年 12 月 30 日，[B4、C1、C2 在显式水 Villin 的五轮联合实测](b4_c1_c2/README.md)完成。共享初态后单条路径配对通过，首次越界概率未达到等精度门槛。[成本](b4_c1_c2/costs.csv) · [下一轮计划](b4_c1_c2/README.md#next)

截至 2026 年 12 月 31 日，14 条研究分支已合入主线，覆盖全部 21 个方向。B2 的 12 个结构起点仍需验证能否进入另一个稳态。D1 暂缓扩库，连续模拟沿用 V16。

[动态蛋白质研究进度](../../../prd/dynamic_protein_progress.md) · [研究总计划](../../../prd/dynamic_protein_generation.md) · [任务分工表](../../../prd/dynamic_protein_tracks.csv) · [D2 至 D4、E2 至 E4 第二轮结果与复算](../../../prd/dynamic_protein_progress/2026-12-30-d2-e4-v2.md)

[B4 已知端点路径](b4/README.md)、[C1 平衡权重](c1/README.md)和[C2 带权通量](c2/README.md)已完成合成验证。六道公开端点题保留候选，真实通道、平衡占比和跨态时间暂缓交付。[三项结果与下一轮验收](../../../prd/dynamic_protein_progress/2026-12-30-b4-c1-c2.md) · [离线复核脚本](verify_b4_c1_c2.sh)

[A1 盲测与反例](a1/README.md)已封存 8 道隐藏构象题、4 道对照题和 6 道路径题。[A2 数据与物理标签](a2/README.md)已核验 5,128 条记录，仅 735 个连续片段可使用段内时差。

[A3 实验约束](a3/README.md)的留出观测不支持统一赋权。[A4 分层评测](a4/README.md)在两域复现高置信度下误差上升，另有 4 道盲题触发近邻复核。

[B1 慢变量与状态边界](b1/README.md)复核 225 条轨迹，45 个条件均保留连续坐标。[实验过程与复算](b1/v2/RECORD.md)

[B2 协同开合与显式水复验](b2/README.md)保留 [12 个结构起点](b2/v2/results/2026-12-29_B2_002/supported.csv)。两轮模拟和显式水复验均观察到同组接触打开，尚未确认第二稳态。

[B3 未知终态搜索](b3/README.md)第四轮只改候选生成。开发题 h02 直接组确认 2/6，独立新题仍未确认，补充晶体对照 a05 出现告警。

[C3 事件驱动模拟](c3/README.md)在分段点未知的合成试验中检验出口与等待时间。带记忆且变化较弱时，每入口训练量从 1,536 条增至 6,144 条，新入态可同时报出口和等待时间的次数从 0/24 增至 24/24。真实蛋白仍缺少跨态计时证据。

[C4 直接求解与定向补样](c4/README.md)已完成合成验证。[C5 环境对照与独立复验](c5/README.md)显示，水构型会影响 Villin 在 0.2 ps 内的局部越界概率。两项研究均未确认真实状态的首达时间。

[D1 条件构象生成](d1/README.md)在新域的接触误差升高，未通过联合验收。[评测方案](../../../prd/dynamic_protein_generation.md#d1) · [A1 公开评测要求](a1/README.md) · [A2 标签定义](a2/v1/records.py) · [原始评价函数](internal/assess.py)

[E1 GPU 单步与短任务](e1/README.md)复核短任务和长轨迹，连续运行保留 V16。


<a id="basis"></a>
## 哪些结果可以在主线复核

GPU 的精度与成本依据见 [V16 原始对照](../../gpu/diagnosis/V16.md)、[E1 第二轮复核程序](e1/v2/check.py)和[近场与远场计算方案](../README.md#math)。

主线随 C3 收录了 B3 的[早期交接记录](b3/README-c3.md#decision)及其依赖。[B3 四轮搜索](b3/README.md)现已合入主线，V17 长测留在本地。部分历史报告引用了未随分支提交的附件，原始引用保留在 [B3 题组](b3/v1/panel/README.md)、[B3 上游资料](b3/v2/upstream/README.md)、[内部评测](internal/ASSESS.md)、[方法说明](internal/METHODS.md)和[采样记录](sampling/README.md)中。
