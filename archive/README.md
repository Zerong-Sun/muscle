# 过往研究

[返回 Muscle 当前研究](../README.md)

这里保留原始规划、实验记录和旧版工具。文档中的优先级、预算、上线清单和阶段结论仅适用于当时的项目。

## 统一蛋白质设计模型与 Route 03–10

- [路线总览](routes/README.md) · [立项与决策](prd/00-项目总览与决策PRD.md) · [创新路线图](prd/09-Route03至10创新项目路线图.md)
- [原 PRD](prd/) · [文献综述](literature/) · [算力与成本分析](analysis/route03_10_v100_cost_model.ipynb)
- [研发看板](route-dashboard/README.md) · [历史项目审阅](prd/project_review_2026-12-08.md)
- [P0 Teacher Readiness](../p0/README.md) · [部署模板](../infra/p0/README.md) · [运行代码](../src/muscle_p0/)

P0 的配置、运行时和测试使用仓库根目录相对路径，继续在原处维护。看板从仓库根目录启动静态服务后访问 `/archive/route-dashboard/`。

## AlkaliProtein 耐碱专项

- [数据字典与构建](../datasets/alkaliprotein/README.md) · [化学机制库](../datasets/alkaliprotein/mechanism_library/README.md) · [理化计算](../datasets/alkaliprotein/alkali_physchem.md)
- [训练复算](../prd/alkali/mac_training_execution.md) · [冻结模型卡](../prd/alkali/mac_training_model_card.md) · [前瞻验证](../prd/alkali/mac_training_external.md)
- [完整性与功能](../prd/alkali/integrity_training_results_2026-12-09.md) · [八轮优化](../prd/alkali/optimization_v2_results.md)
- [化学评分复核](../evaluations/2026-12-13/README.md) · [亲和配基证据](../evaluations/2026-12-14/README.md) · [四类配基验收与研究数据库](../evaluations/2026-12-15/README.md)
- [同一工况下的序列偏好回放](../evaluations/2026-12-16/README.md)

受来源权限限制，部分历史复算需要本地 outputs 目录中的快照。归档不改变原始数据、历史评估版本和来源许可。
