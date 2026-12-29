# 旧插件计时已撤回

2026 年 12 月 29 日复核时，发现这批实验加载了早期的构建。虽然脚本给配置标记为 V12，二进制中没有 `MD_SYNC` 和 `MD_POLISH_TIGHT`。原先报告的 13.44% 不能作为 V12 的结果。原文件保留用于排错，不参与正式统计。

本次仅替换建库评估新增的三组 GPU 对比，原有 V12 归档和离线静电探针不受影响。回到[更正后的评估](../../README.md#evidence)与[正式计时](../timing.csv)。

原始材料包括 [raw.zip](raw.zip)、[gpu.csv](gpu.csv)、[timing.csv](timing.csv)、[当时的 gpu.py](original-gpu.py.txt) 和[当时的校验清单](original-manifest.txt)。清单对应原目录及原文件名。
