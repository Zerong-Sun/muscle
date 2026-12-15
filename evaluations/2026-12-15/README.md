# 四类亲和配基的耐碱证据与验收

AlkaliProtein · 2026-12-15 · [四页报告](reports/commercial_review.pdf) · [结构与评分](reports/structure_and_scoring.md) · [核算与验收方法](reports/commercial_methods.md) · [查库与复算](reports/database.md) · [机器摘要](summary.json)

**优先核对 Protein A 的带料表现。** 商业树脂的公开比较和第四步的数据验收程序已完成。四条支线均缺本项目实测配对，暂不作产品放行、序列改良成功或实际成本结论。

| 对象 | 本轮可支持的判断 | 决定下一步的证据 |
|---|---|---|
| Protein A | [百轮载量差](https://cdn.cytivalifesciences.com/api/public/content/digi-26523-pdf#page=4)为 +21.5 mg/mL，首轮已有 +17.9。使用期间少损失 3.6 mg/mL | 同批目标物的容量、回收、杂质和合格产出成本 |
| Protein L | [Capto L 带料 80 轮](https://cdn.cytivalifesciences.com/api/public/content/digi-24266-pdf#page=11)仍保留超过 90%。两产品实际复用尚缺配对 | 使用相同目标轻链和分子格式比较捕获与全流程收率 |
| Protein G | 两款主对照的突破定义和停留时间缺乏可比性，暂缓排名 | 核对抗体亚型、片段和各产品书面清洗范围 |
| CH1 捕获配基 | 合成 TPR 单体核心预测较一致，两份配基与 Fab 的预测界面没有重复的接触对 | 原型身份、分析物批次和配对功能读数 |

## 如何使用

- **判断证据强度**。查 [四个对象](evidence/objects.csv)、[商业研究](archive/stage3/source_registry.csv)、[补充记录](evidence/supplement.csv)及[单次捕获](archive/stage3/single_capture.csv)。商业数据合计 51 行，含同一来源的不同指标和复述。
- **理解评分**。查 [M1–M4 的回顾性比较](evidence/score_comparison.csv)和[模型读数说明](reports/structure_and_scoring.md)。ProteinMPNN 与 MaskRGNN 的历史读数仅作旁注。缺少经独立验证的通用权重或耐碱百分比换算。
- **执行数据审阅**。下载[数据库](archive/ligand_stage34.duckdb)，查看[验收状态](evidence/endpoint_status.csv)、[空白登记表](archive/stage4/registry_blank.csv)与[验收程序](methods/ligand_stage4.py)。三份商业规格草案均未审批，CH1 独立登记。
- **复核数据来源**。查[文件摘要](SHA256SUMS)和[表行数及源文件校验](archive/inventory.json)。本版本新增研究附件，沿用原始数据拆分，未更新模型权重。

## 第四步结论

| 核查项 | 结果 |
|---|---|
| 比较口径、公式、空白模板、锁定条件和统计复算 | 完成。正式审阅需登记实际条件和批准依据 |
| 缺失数据、偏离计划、批号复用、质量异常与费用核算 | 已用软件测试覆盖。质量超限的确认区组撤回合格成本比较 |
| 可行性、试点、独立确认和每克实际成本 | 本项目实测 0 条。所有对象保留待核状态 |
| 结构解释与改良结论 | 单体、复合物、功能与商品批次分别登记。无已验证的耐碱改良结果 |

历史公开评估见 [2026-12-13 评分比较](https://github.com/Zerong-Sun/muscle/tree/647ac69/evaluations/2026-12-13)及 [2026-12-14 亲和证据](https://github.com/Zerong-Sun/muscle/tree/eaee62f/evaluations/2026-12-14)。第三方资料按原来源与相应许可使用。这里提供引用、有限事实、派生数值和项目分析，未再分发厂商原文。
