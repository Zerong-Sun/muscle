# B3 对接 A1｜按方法和种子分开冻结，路径题全部拒答

2026 年 12 月 29 日。A1 的[公开预测校验](../../../a1/v1/scoring.py)与 B3 的[固定搜索协议](../PROTOCOL.md)已接通。开发输入通过断链、拒答、独立轨迹、篡改拦截和全程重算检查。截至 22 时 26 分，A1 尚未发布正式的 `public/split.json`。开发检查不计入盲测结果。

[如何隔离输入](#scope) · [什么能提交](#submit) · [如何复核](#run) · [资料](#source)

<a id="scope"></a>
## 搜索进程能看见什么

[交接脚本](transfer.py)只将 discovery 题的 A 坐标导出成匿名编号的 NumPy 文件，单位为 nm。独立搜索进程在临时目录运行，只接收这些文件和 [B3 五个冻结文件](../search.py)。题号与条件保留在外部交接表中，路径题不导出任何坐标。脚本不读取评测密钥或封存答案。缺乏训练暴露清单，`training_hashes` 留空。

输入先按 [Geometry](../model.py) 检查长度、连续性、非相邻碰撞和内部接触。相邻 Cα 间距须在 0.27–0.46 nm 内。非法输入明确拒答，保留原因，不补断链。路径题、无有效提名、复验失败或只有同源分支的题均交 `prediction_nm=null`。

<a id="submit"></a>
## 如何挑出唯一的提交坐标

沿用 B3 的四组主对照和一组补充对照，种子 31901–31906。每题每组每种子均为 4 轮、5,120 步。搜索结束先按[原始读回程序](../readback.py)核对逐轮轨迹与日志的 SHA-256，再读取提名。要求探索段、两条独立初速复验段的末三帧均过门槛，且另一个根节点的探索段独立抵达。先取证据最早齐备的轮，再取该轮可选提名中编号最小者的末帧。每个种子单列，不用其他种子的结果替补。

每个方法和种子各输出一份 A1 v1 格式的只读 JSON，共 30 份，逐份通过公开校验，保留 SHA-256 回执。只有独立评测端能够给出命中结果。每次运行保留搜索成本、逐轮和各段记录、提名及拒答记录。对提交的坐标额外保留四段末三帧。原始搜索轨迹临时落盘，保留每轮摘要，可用相同环境重新生成。成本中存储字节指逐次写出的原始轨迹体积，编译与交接另计，费用因缺单价留空。

<a id="run"></a>
## 如何检查和重算

从仓库根目录执行。第一条检查不依赖任何 A1 试题，运行两次开发搜索并逐轮核对 120 份轨迹摘要。一次完整检查耗时 4.48 秒，详见[开发日志](checks/2026-12-29/dev01.log)。日志中的临时清单哈希只对应当次开发测试。[run.sh](run.sh) 自动识别 A1 目录下唯一一份公开输入，执行冻结和独立重算。没有公开输入或有多份时会停止，可用第二个参数指定版本对应的公开文件。生成命令要求新的输出目录，核验和重算保留原件。

```sh
tool=molecular_dynamics/database/frontier/b3/v1/a1_transfer
/usr/bin/python3 -B "$tool/selftest.py" -v
```

```sh
tool=molecular_dynamics/database/frontier/b3/v1/a1_transfer
dest="$tool/results/$(date +%F)/r01"
sh "$tool/run.sh" "$dest"
```

<a id="source"></a>
## 接口和代码来源

- A1 的 [scoring.py](../../../a1/v1/scoring.py) 公开提交校验、[benchmark.py](../../../a1/v1/benchmark.py) 中的 `template` 与 `freeze` 格式。
- B3 的 [PROTOCOL.md](../PROTOCOL.md)、[model.py](../model.py)、[policy.py](../policy.py)、[propagate.cpp](../propagate.cpp)、[search.py](../search.py)、[readback.py](../readback.py)。
- [transfer.py](transfer.py) · [selftest.py](selftest.py) · [conformations.npz](../../../internal/results/conformations.npz) 中开发体系 1e8rA00 的初始坐标，另构造断链和不含坐标的路径题作测试。
