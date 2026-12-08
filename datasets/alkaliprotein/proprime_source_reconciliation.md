# Pro-PRIME 人生长激素 VHH 原始数据复核

## ELISA EC50

复核了 eLife 图 1 的处理组工作簿和两个处理前补充工作簿。按工作表、单元格和去除首尾空格后的构建体标签逐一比对，现有 80 条记录的 160 个 EC50 数值均与原表一致。两组各含一条 WT，共覆盖 65 个不同的非 WT 标签，其中 13 个出现在两个面板。与旧归档相同的四个工作簿均通过 SHA-256 校验。 [图 1 处理组](https://cdn.elifesciences.org/articles/102788/elife-102788-fig1-data1-v1.xlsx) · [图 1A 处理前](https://cdn.elifesciences.org/articles/102788/elife-102788-fig1-figsupp1-data1-v1.xlsx) · [图 1B 处理前](https://cdn.elifesciences.org/articles/102788/elife-102788-fig1-figsupp2-data1-v1.xlsx)

| 面板 | 处理前工作表 | 处理前标签和 EC50 | 处理后标签和 EC50（工作表 `Figure 1`） | 配对数 |
| --- | --- | --- | --- | ---: |
| 图 1A，标称 0.3 M | `Figure 1-figure supplement 1` | `A2:A47` 和 `B2:B47` | `A3:A48` 和 `B3:B48` | 46 |
| 图 1B，标称 0.5 M | `Figure 1-figure supplement 2` | `A2:A35` 和 `B2:B35` | `E3:E36` 和 `F3:F36` | 34 |

处理前第 `r` 行与同一面板处理后第 `r+1` 行逐一对应。核对两侧标签去除首尾空格后相等，再从对应 EC50 列取值。每组首行均为 WT，处理前后各报告 1。

处理前与处理后各以该组 WT 的 EC50 为分母。两列相除得到构建体的处理前后 EC50 变化倍数与 WT 变化倍数之比。要恢复构建体自身的 EC50 变化倍数，还需知道 WT 两组的原始 EC50。处理前补充数据也没有记录与处理组等同的中和、离心和稀释对照。图注以 0.3 M 和 0.5 M 描述 24 小时处理，方法段将这些浓度写为等体积混合前的 NaOH 溶液浓度，其后给出同体积 HCl 调整步骤。实测暴露浓度、暴露温度和中和后 pH 均未报告。 [正文图 1 和 ELISA 方法](https://doi.org/10.7554/eLife.102788.3)

## 受测链

两张补充表与处理组按构建体标签可配对。论文表达方法写为 N 端 His 标签，作者仓库固定提交中的 142 aa VHH 参考链则带 C 端 His 标签。工作簿未提供受测样品的完整质粒序列、标签去除说明或能解决这一差异的样品编号。现存序列证据支持参考设计链，实际进入可溶 VHH ELISA 的完整受测链仍未确认。 [正文表达方法](https://doi.org/10.7554/eLife.102788.3) · [作者发布的参考链](https://github.com/ai4protein/Pro-Prime/blob/2dc03dafefd2b58e38bad76deac4d38033357514/example_data/expr/vhh.fasta)

## Bmax 和独立终点

论文描述以 OD450 拟合四参数曲线并报告 EC50。图注的 95% 区间对应 EC50。下载的五个工作簿均只有单个可见工作表，无公式、嵌入图表或附件。已查表格包含归一化 EC50、Tm、SDS–PAGE 小片段比例、树脂 DBC 保留比例和产率。原始 OD450 滴定值、拟合上限和独立测量的 Bmax 均未找到。图 4 的盐与酸 ELISA 使用不同处理方式，树脂 DBC 数据已按同一研究 `CN202311630170` 与专利数据核对。 [正文 ELISA 方法和图注](https://doi.org/10.7554/eLife.102788.3) · [图 3 工作簿](https://cdn.elifesciences.org/articles/102788/elife-102788-fig3-data1-v1.xlsx) · [图 4 工作簿](https://cdn.elifesciences.org/articles/102788/elife-102788-fig4-data1-v1.xlsx) · [同研究专利](https://patents.google.com/patent/EP4803541A1/en)

**入库结论**　现有 80 条 ELISA 记录保留 `conflict`。可升级为严格的完整链碱处理 EC50 配对记录的数量为 0，可新增的 Bmax 记录为 0。
