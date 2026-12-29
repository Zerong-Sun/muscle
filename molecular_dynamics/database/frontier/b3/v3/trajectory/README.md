# B3 轨迹盲测｜从独立分子动力学轨迹检验隐藏构象恢复

2026 年 12 月 29 日建立。搜索端仅使用 [public/](public/) 中的匿名起点 A，坐标单位为 nm。两组搜索预测都冻结后，再查阅[题目、来源与限制](sealed/README.md)。测试关注指定结构域 Cα 几何能否恢复，不能单凭命中证明平衡占比或跃迁速率。

[评测范围](#scope) · [复核与来源](#replay)

<a id="scope"></a>
## 这一批怎样避免按搜索结果选题

评测方在坐标筛选前写下[选题规则](PLAN.md)，保存[登记时间](registered.txt)和[输入摘要](preregistered.sha256)。选题只依据既有轨迹、独立副本和旧版的几何定义。筛选期间未读本轮候选生成程序或搜索结果。按规则排序后冻结所有题号。判分器与 [v2/heldout/judge.py](../../v2/heldout/judge.py) 的唯一区别是允许的题号。

[封存清单](seal.sha256)用于发现文件变动，不能提供访问隔离。轨迹曾在本工作区用于其他评测，数据来源并不保密，不能把匿名匹配解读为未见家族泛化。若要保持盲态，搜索进程只复制公开 A。

<a id="replay"></a>
## 解盲后怎样复核

在本目录使用 Python 和 NumPy。核对清单后，在临时目录重建全套选题和反例明细，逐文件比对。[题目真值与限制](sealed/README.md)列出资料来源和实际筛选结果。

```sh
shasum -a 256 -c seal.sha256
python3 -B check.py
```

[选题程序 select_panel.py](select_panel.py) · [冻结判分器 judge.py](judge.py) · [核验程序 check.py](check.py) · [敏感性分析 sensitivity.py](sensitivity.py) · [逐题记录 cases.csv](cases.csv) · [源文件校验 sources.csv](sources.csv)
