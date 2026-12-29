# B3 第四版晶体试题按预定排重规则无入选题

2026 年 12 月 30 日。104 份合格来源的晶体记录经几何筛查后，8 个构象候选对和 38 个近同态候选对均触发预定近邻排除规则。**本次正式晶体盲测无题可用。** 这项结果说明选题失败，不能据此判定生成方法成败。

发现原比对口径可能误排后，评测者在未看生成程序、预测和得分的情况下，另行冻结了一个序列置换检验。[补充分析](exploratory/README.md)留下 1 道构象题和 3 道对照，只供探索性检查，不计入预定盲测。

[预定筛选](#screen) · [近邻检查](#overlap) · [离线核验](#verify)

<a id="screen"></a>
## 预定候选为什么没有入选

在提取坐标前，先固定[规则](PLAN.md)、[范围说明](scope.md)和[有序清单](families.txt)。[摘要](plan.sha256)包含最先写入的[协议摘要](protocol.sha256)。来源按常用教学模型定向选取，部分条目在此前筛查中已查过但未用作正式题。105 条记录中 4FCC 的原件来源栏标注了排除范围内的菌株，已在来源核验阶段剔除，未进入坐标解析、归档或打分。没有补入其他来源。

- [178 条链](preregistered_empty/chains.csv)中 124 条通过。47 条不能在规定的端部范围内唯一匹配 SEQRES 的连续片段，5 条含非标准残基，2 条超出长度预筛范围。仅采用备用位置为空或 A、占位严格大于零的 Cα，允许两端各缺至多 12 位，按统一序列位置取连续公共区间。
- [同组配对表](preregistered_empty/pairs.csv)列出 544 对。剔除 315 对序列不同、29 对公共长度超出 170–470、15 对相邻 Cα 间距不合格的记录。余下 185 对中，127 对未通过几何条件，14 对满足构象题静态门槛，44 对满足近同态条件。
- 按计划排除 6 对差异集中在端部的构象和 6 对接近坐标复制的对照。剩下 46 对全部被近邻条件排除。由于没有任何构象题，控制组遍历按长度递增，所有剩余对照都被否决，遍历次序不影响空集结果。[正式筛选摘要](preregistered_empty/seal.sha256)

<a id="overlap"></a>
## 近邻规则可能高估序列相似性

[2,484 次比对](preregistered_empty/neighbors.csv)中有 214 次达到双侧均有残基的位置覆盖较短链至少 70%、这些位置一致率至少 25% 的联合门槛。使用 BLOSUM62 局部比对，缺口起始扣 10，延伸扣 0.5。分母不含缺口。长缺口、短链与大量比较都可能带来意外匹配。触发排除仅是筛查决定，不能据此确认生物学同源关系。

[比对脚本](neighbors.py)使用 54 份公开起点资料，包括 [A1 的 18 个起点](../../../a1/v1/results/2026-12-29/run-01/public/split.json)、[前两版 22 条链](../../v2/overlap/chain_hashes.csv)、[第二版原子起点](../../v2/atomic/reference/public/start.pdb)、第三版的[第一批](../../v3/experimental/cases.csv)和[第二批](../../v3/domains/cases.csv)。只取旧题 A 的序列和坐标，未读取旧题预测值或本轮其他评测资料。

[补充规则](SUPPLEMENT.md)是在看过筛查结果后提出，按[单独的摘要](supplement.sha256)固定。它保留原始近邻标记，另外检查随机置换能否产生类似得分，具体局限见[补充记录](exploratory/README.md)。正式判分入口 [judge.py](judge.py) 的题号列表为空。

<a id="verify"></a>
## 如何离线核验

在本目录用 Python 3.11、NumPy 2.4.6 和 Biopython 1.88 运行。以下检查不使用网络，不生成模型预测。

```sh
shasum -a 256 -c seal.sha256
../../../../../../.venv/bin/python -B check.py
```

[check.py](check.py) 校验[总清单](seal.sha256)和两套筛选结果，在临时目录调用 [rebuild.py](rebuild.py) 和 [select_pairs.py](select_pairs.py) 复算。起点和终态坐标由 Å 除以 10 换成 nm。[sources.csv](sources.csv) 提供各条目的来源、原始下载链接和两套摘要。[screen.tar.gz](sealed/screen.tar.gz) 保留 104 份筛查摘录，[sources.tar.gz](sealed/sources.tar.gz) 包含补充分析采用的 6 份完整晶体原件。摘要只能验证文件完整性。
