# AlkaliProtein 六项验收与修复清单

2026-12-09。验收覆盖给定碱暴露下的三维评估、无训练理化计算、公开参考查询、冻结模型推理和前瞻验证。仓库级回归同时覆盖 P0 和 Route Dashboard。

## 需求完整性

- [x] 补齐仓库首页和数据目录的入口。单点评分、pH 扫描、模型推理、前瞻验证均可从代码索引找到，文档记录依赖、证据和输出口径。 [项目入口](../../README.md#alkaliprotein-耐碱预测) · [代码索引](../../datasets/alkaliprotein/README.md#代码入口与依赖)
- [x] 核对物理完整性、化学完整性和功能保留的输出。各端点保存量纲、参考分母和证据状态。电荷、静态结构计算和化学候选位点均可单独查询。整链证据缺失时，相关百分比和总分留空。 [评分规则](../../datasets/alkaliprotein/integrity_scores.py) · [理化计算说明](../../datasets/alkaliprotein/alkali_physchem.md)

## 逻辑正确性

- [x] 修复公开冻结模型按全量训练队列加载而被拒绝的问题。新模型保存各端点的精确训练观测 ID，旧公开模型按冻结视图中已复核的发布范围和记录数核对。缓冲液补注先验证原队列，再按指定队列取子集。 [保存训练队列](../../datasets/alkaliprotein/train_integrity_endpoints.py) · [读取冻结队列](../../datasets/alkaliprotein/predict_integrity_endpoints.py)
- [x] 修复结构程序从同一残基的不同备选构象拼出虚假接触的问题。按同一套原子坐标计算残基特征，并在装配链或关键化学身份无法核对时保留证据不足状态。 [结构计算](../../datasets/alkaliprotein/alkali_physchem_structure.py)
- [x] 补齐动力学的受测链身份、暴露、复测和参照匹配。相同位点的重复记录只参与一次，有冲突时保留不确定性。组级校准和阈值评价检查绑定回执、预登记格点和测量结果。 [动力学](../../datasets/alkaliprotein/alkali_physchem_kinetics.py) · [前瞻验证](mac_training_external.md)

## 边界情况

- [x] 对超大或非有限数值、异常链表、无效位点、缺失或冲突的复测协议加入输入检查。覆盖离子强度溢出、保留率接近零时的舍入、缺坐标及多链拷贝问题。 [输入与理化编排](../../datasets/alkaliprotein/alkali_physchem.py) · [边界回归](../../tests/test_alkali_physchem_integration.py) · [速率边界回归](../../tests/test_alkali_physchem_kinetics.py)
- [x] 核对参考序列、未知复测状态和超出原实验条件时的留空行为。原论文的归一化峰信号单独输出，整链留存比例和负分保持缺失。 [动力学与证据适用范围](../../datasets/alkaliprotein/alkali_physchem.md#按已登记速率计算)

## 代码质量

- [x] 修复无模型命令在干净环境中因导入 NumPy 而失败的问题。共享输入验证留在标准库路径，模型依赖按需加载。将结构与模型依赖登记为 `alkali` 安装选项，CI 安装该选项。阈值审计与冻结表读取不再经 baseline 导入 NumPy；EpHod 打包路径也按需加载。 [输入校验模块](../../datasets/alkaliprotein/alkali_query_inputs.py) · [依赖](../../pyproject.toml) · [CI 配置](../../.github/workflows/p0-ci.yml)
- [x] 数值测量边界 `0` 与空白界分开解析，左删失上界为 0 时按低于阈值处理，不再判为无法裁决。 [区间边界](../../datasets/alkaliprotein/alkali_query_inputs.py) · [校准回归](../../tests/test_alkali_calibration.py)
- [x] 补齐关键数据流与约束的注释。变更的 Python 文件通过 Ruff 全部现行项目规则，既有 CI 的 Ruff 范围及 P0 的 mypy 通过。复算脚本可从固定的公开来源恢复所需输入，并校验 SHA-256。 [复算脚本](../../datasets/alkaliprotein/audit_alkali_physchem.py) · [原始读数位置](../../datasets/alkaliprotein/validation/physchem_anchors.json)

## 测试覆盖

- [x] 回归覆盖标准库模式的扫描、冻结模型队列、前瞻登记、结构构象和动力学边界。带本机验证资产的环境中 **262 项 Python 测试及 19 个子测试通过**。仅使用暂存文件的干净目录中 248 项测试通过，14 项依赖本机生成资产的测试按预期跳过。两种环境的 P0 行覆盖率均为 **81.36%**。 [无模型端到端回归](../../tests/test_alkali_physchem_integration.py) · [模型推理回归](../../tests/test_alkali_integrity_inference.py) · [校准回归](../../tests/test_alkali_calibration.py)
- [x] Route Dashboard 的 14 项 Node 测试通过，数据验证覆盖 8 条路线和 80 条版本记录。P0 注册表、材料清单及仓库级预检通过。 [Dashboard 验证器](../../route-dashboard/scripts/validate-data.mjs) · [P0 运行入口](../../p0/README.md)

## 实际运行结果

- [x] 从空目录下载三个锁定的公开输入并生成三条理化算例。D₂₄ 在 pH 10 的估计电荷为 −24.997 e。四条全 Asp 短肽的 pI 平均绝对误差为 0.44。1YPI 生物装配两侧合计埋藏面积为 3,224 Å²，有 6 对链间近邻电荷接触。Ac–NGAA–NH₂ 在 pH 7.8、55 °C、2 小时的母体信号为拟合起点的 58.63%。 [公开复算命令](../../datasets/alkaliprotein/alkali_physchem.md#公开数据复核)
- [x] 真实公开快照 **3,522 条**、本地复核快照 **3,942 条**，各自 12 张表通过校验。实际重载公开及本地两套冻结模型，运行单点推理和 pH 查询。SQLite 参考目录给出四组已登记 pH 曲线及四个单点评分查询，受测链或工况证据不足的模型查询按适用范围返回留空。 [数据快照](../../datasets/alkaliprotein/README.md) · [冻结模型复现](integrity_training_results_2026-12-09.md#本地复现入口)

## 待取得的外部验收证据

现有前瞻定量实测为 0 条。独立整链物理、化学保留率验证和功能外部校准仍待对应实测。真实 GPU 训练验收仍需冻结容器、权重校验和运行证据。本轮运行使用已有冻结模型，发布范围为代码、测试、可公开复算的锚点和文档。 [前瞻计划](mac_training_external.md) · [P0 Gate](../../p0/README.md)
