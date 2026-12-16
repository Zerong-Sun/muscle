# Muscle 项目审阅与修复清单

2026-12-08。审阅覆盖 P0 工具链、Route Dashboard 和本地耐碱模型工作流。证据区分自动化回归、真实本机运行以及仍需外部数据的验收。

## 需求完整性

- [x] 仓库首页明确研究文档、数据构建和训练入口。公开快照、本机序列复核和前瞻队列各有独立口径。修复仓库文档中的发布断链和本机绝对路径。 [项目入口](../README.md) · [数据说明](../../datasets/alkaliprotein/README.md)
- [x] 复算命令使用实际冻结的结构资产和单独的输出目录。此前文档给出的结构目录虽然含有相同坐标，写入的 16 条来源路径会改变训练视图清单哈希。 [训练复算](../../prd/alkali/mac_training_execution.md#复现入口)

## 逻辑正确性

- [x] 快照校验逐条重算研究留出和家族留出成员，拒绝整折缺失、重复持出范围和错误分配。完整受测链候选必须有链记录。 [快照校验](../../datasets/alkaliprotein/verify_dataset.py)
- [x] 新前瞻登记用独立清单关联测后结果。评分检查端点、单位、开发亲本以及读取的各项哈希。校准和最终盲测校验同一模型锁，至少收到一条定量实测才汇总经验覆盖。 [前瞻接入](../../prd/alkali/mac_training_external.md)

## 边界情况

- [x] CSV 读取在同一份已校验字节上检查列名和行宽，拒绝 NaN、无穷值和缺失的受测链。发布打包要求快照已完成再分发复核。重建时替换脚本管理的分发目录，并保护手工新增文件。 [发布打包](../../datasets/alkaliprotein/package_release.py)
- [x] P0 并发发布采用原子写入，已有工件受到保护。初始试验及续跑拒绝缺失的输入。Dashboard 校验会报告损坏的证据引用、无效日期和不符合约束的值。 [P0 工件写入](../../src/muscle_p0/io.py) · [Dashboard 数据校验](../route-dashboard/scripts/validate-data.mjs)

## 代码质量

- [x] 评分结果、校准产物和发布快照以已审核的哈希作为读取依据。CI 为耐碱脚本加入导入与语法检查，并对训练、验证和打包入口执行现行 lint 规则。 [CI](../../.github/workflows/p0-ci.yml)
- [x] Dashboard 切换路由标签时保留键盘焦点并更新面板关联。补齐窄屏和空搜索状态的运行检查，避免浏览器发出缺少对应文件的站点图标请求。 [Dashboard 交互](../route-dashboard/app.js) · [标签交互参考](https://www.w3.org/WAI/ARIA/apg/patterns/tabs/)

## 测试覆盖

- [x] 新增回归覆盖重算哈希后仍非法的数据表、非有限标签、缺链记录、错误或缺失的折、发布范围和旧附件残留。前瞻回归覆盖登记次序、开发亲本重用、错误端点、组级秩和覆盖率边界。 [发布测试](../../tests/test_alkali_release.py) · [前瞻测试](../../tests/test_alkali_prospective.py) · [校准测试](../../tests/test_alkali_calibration.py)
- [x] P0 并发写入与 CLI 输入错误、Dashboard 校验和交互补齐回归。全仓 Python 测试 106 项，Dashboard Node 测试 14 项。P0 覆盖率为 81.36%，通过现有 80% CI 门槛。键盘焦点、深链接及窄屏另用 Chrome 核验。 [P0 回归](../../tests/test_io.py) · [Dashboard 回归](../route-dashboard/tests/data-validator.test.mjs)

## 实际运行结果

- [x] 对真实公开快照的 3,522 条观测和本机快照的 3,942 条观测运行校验。重新打包公开快照，验证发布 ZIP 的 SHA-256 和解包表。两套数据快照、冻结训练视图及 M1、35M 模型锁逐字节复现。6,336 条基线预测的最大数值差为 0.000033 个百分点。 [复算说明](../../prd/alkali/mac_training_execution.md#复现入口)
- [x] P0 实跑 3 个模拟个案，续跑新增 0 个，成功导出 Parquet 并验证 13 个 Gate 报告工件的 SHA-256。Dashboard 验证 8 条路线、80 条记录，390 像素宽度通过浏览器检查。 [P0 运行入口](../../p0/README.md) · [Dashboard 运行入口](../route-dashboard/README.md)

## 外部验收状态

前瞻盲测标签仍为 0 条，实际外部评分和 90% 校准区间待取得已登记的实测。P0 Gate T 仍缺正式冻结工件、基准结果和真实 GPU 证据。相关原始输入、下载权重、本机快照和运行缓存按仓库忽略规则保存在本机。 [前瞻验收](../../prd/alkali/mac_training_external.md) · [P0 Gate](../../p0/README.md)
