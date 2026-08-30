# Model adapter images

七个模型必须分别构建镜像，不能共享一个可变 Conda 环境。镜像的唯一公共接口是：

```text
/opt/muscle-adapter infer /work/input.json /work
```

成功时写 `/work/result.json`，字段符合 `AdapterResult`；失败时返回非零退出码，OOM、许可、磁盘
和损坏 artifact 由 host runner 分类。容器默认 `--network none`，因此所有权重和数据库必须经只读
mount 提供。

`result.json` 可用 `candidates` 返回无 ID 的候选 payload（sequence、相对结构路径、score、cluster、
unique-success 标记），并用 `trajectory_files` 返回相对轨迹路径。Host runner 校验文件存在后统一生成
内容寻址的 Candidate/Trajectory/Artifact ID；shim 不得自行伪造 lineage ID。

构建顺序：

1. clone 官方 repo 并 checkout 模型卡中固定 commit；
2. 安装固定依赖和本仓库 adapter shim；
3. 在镜像内写入 repo commit 和依赖 lockfile；
4. 构建后记录 `docker inspect --format '{{index .RepoDigests 0}}'`；
5. 更新 adapter YAML 的 `image_digest`，禁止使用 floating tag 执行正式 pilot。

每个 shim 必须完成真实的 `capabilities → prepare → infer → normalize → collect_artifacts`，并为
unsupported task 返回 `not_applicable`。Protenix-v2/Chai-1 shim 还必须检查
`MUSCLE_FROZEN_JUDGE=1`，拒绝 training/selection/reward 请求。

当前仓库不会为未下载的第三方代码虚构 commit 或镜像 digest；`muscle-p0 doctor` 会把这些项列为
blocker，直到云主机完成真实构建。
