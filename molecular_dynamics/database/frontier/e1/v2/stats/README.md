# E1 · T01｜GPU 接触频率在六组测试中与双精度复核一致

2026 年 12 月 29 日，Apple M2 Pro。OpenCL 接触统计通过 [6 次设备测试](results/2026-12-29/E1/T01/stats.jsonl)，与 NumPy 对照逐值相同。新建统计上下文及编译耗时 0.829 秒，随后每次完整调用 6.29–7.91 毫秒。样本太少，不能从这组检查判断完整模拟是否提速。

[统计规则](#rule) · [误差与边界](#accuracy) · [使用和复算](#replay)

<a id="rule"></a>
## 设备端算了什么

[设备内核](contacts.cl)读取连续的 float32 坐标，单位 nm，形状为帧数 × Cα 数 × 3。每对残基由一个 GPU 工作项遍历所有帧，统计直线距离严格小于 0.8 nm 的次数。无周期折返。返回对称矩阵，含对角线 1。每帧等权，序号差和模板距离的筛选由下游评分程序负责。

[接口](__init__.py)使用 macOS 的 OpenCL 框架，额外创建一个可复用的设备上下文。每次计算都需要从主机传入坐标、读回整型计数，并在主机上以 float64 除以帧数。统计前 OpenMM 已读回坐标。测试尚未打通两个上下文之间的显存共享，无法据此声称减少了模拟端回传。

<a id="accuracy"></a>
## 如何处理截断附近的舍入误差

任意帧的距离平方与 0.64 nm² 相差不超过 0.000002 nm²，或设备计算出现非有限数时，内核给这一对打标记。主机将该对所有帧按 [v1 评分函数](../../v1/metrics.py) 的双精度距离规则重算。验收要求所有频率与共同 float32 输入下的 NumPy 对照逐值相同。这个保护区间只经当前测试验证。

- [设备测试](results/2026-12-29/E1/T01/stats.jsonl)有 4 组不同大小的随机输入和 1 组边界坐标及其逆序。两个边界测试各重核 3 对。设备记录只保存了最大误差和计时等摘要。
- [CPU 复算](results/2026-12-29/E1/T01/offline.csv)在两组边界输入中各找到 1 对未经修正会错判的频率。另取 v1 六体系各两条参考，共 688,100 个非对角、无向的残基对帧观测，转为 float32 后没有改变接触判断。与 v1 等权求和的偏差均不超过 10⁻¹²。CPU 模拟单精度算术只用于检查边界修正。

<a id="replay"></a>
## 如何调用和复核

从 `molecular_dynamics/database/frontier/e1/v2` 运行。两条命令分别执行 [CPU 离线复核](verify.py) 和 [GPU 测试](__main__.py)，后者需单独安排设备时段。

```sh
python3 -B -m stats.verify
python3 -B -m stats
```

```python
from stats import DeviceStats, cpu

with DeviceStats() as stats:
    matrix = stats.compute(frames)
    timings = stats.last
reference = cpu(frames)
```

`wall_s` 为单次调用整体耗时，含输入检查、设备提交、等待及主机复核。上传、内核和下载时间来自设备事件，不能再加到整体耗时上。数据来自 [T01 原始日志](results/2026-12-29/E1/T01/stats.jsonl) 和 [v1 参考坐标](../../v1/results/2026-12-29/E1/reference.npz)。[源码和归档校验值](SHA256SUMS)
