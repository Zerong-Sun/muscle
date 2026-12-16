# Route 研发档案前端

这是一个零依赖静态前端，用来持续维护 Route 03–10 的小型综述、研发进展、决策、方法、证据、
里程碑、风险和下一步。页面代码与内容分离；未来更新通常只改 `data/routes/<id>.json`。

## 本地查看

从仓库根目录启动服务：

```bash
python3 -m http.server 4173
```

打开 `http://127.0.0.1:4173/archive/route-dashboard/`。不要直接双击 `index.html`，浏览器的 `file://`
安全策略会阻止读取 JSON。

## 更新一条 Route

1. 只编辑对应文件，例如 `data/routes/04.json`。
2. 追加新的 decision/evidence/update/milestone；不要改写已经发生的历史记录。
3. 更新 Route 顶层 `updated_at` 和 `progress`。
4. 决策状态只使用 `accepted/provisional/open/rejected`。
5. 证据状态只使用 `verified/partial/pending/gap`。`verified` 必须有可复核来源。
6. 使用 Node.js 22+ 做本地校验与单元测试：

```bash
node archive/route-dashboard/scripts/validate-data.mjs
npm --prefix archive/route-dashboard test
```

完整字段约束见 `data/route.schema.json`。新增 Route 时，同时更新 `data/routes/index.json`；当前项目
范围固定为 03–10，因此默认不允许重新加入 00–02。

本轮需求、逻辑、边界、质量、测试与实际运行的完整验收记录见 [VALIDATION.md](VALIDATION.md)。

## 记录原则

- 综述回答“为什么值得做、原理是什么、和现有方法差在哪”。
- 决策记录回答“做了什么选择、依据是什么、谁负责、何时生效”。
- 证据记录区分论文/官方资料、仓库验证、benchmark、真实实验和 evidence gap。
- 进展只按 Definition of Done 更新，不按主观完成感更新。
- mock、teacher self-score 和未冻结结果不能标记为 `verified`。
- 本前端是导航与研发档案，不替代原始 PRD、不可变运行账本或实验原始数据。
