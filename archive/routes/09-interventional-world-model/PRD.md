# Route 09 PRD — Interventional Protein World Model

版本：v1.0｜优先级：P3｜长期旗舰

## 1. 研究主张

系统从多个 protein engineering campaigns 的干预与结果中学习持久 scientific state，能够：

1. 在新 protein family 上以 8–32 个实验快速形成有用预测；
2. 区分“突变通过稳定性、表达、底物识别还是催化几何起作用”等竞争机制；
3. 选择最大化 hypothesis discrimination 或长期知识价值的实验，而非只最大化当前 UCB。

PRAXIS 已证明单一 GH1 组合空间内的多 agent、共享模型和机器人闭环。Route 09 必须展示跨 campaign transfer 和 interventional reasoning，才是新增贡献。

## 2. World state

状态包含 sequence/structure/ensemble、assay context、environment、protocol、intervention、phenotype vector、uncertainty、causal/mechanistic latent、candidate hypotheses 和 evidence provenance。

模型输出：outcome distribution、counterfactual intervention effect、mechanism posterior、transfer prior、next-experiment information gain。自然语言解释只从结构化 state 生成，不作为机制正确性的证据。

## 3. 数据门槛

- 最低 5–10、理想 20+ campaigns；
- 至少 3 个 protein families、多个 endpoint；
- 完整 negative/build-failure 与未选择 candidate pool；
- 明确 intervention：mutation/recombination/condition/protocol；
- 重复、batch、censoring、selection propensity；
- leave-one-protein/family/campaign-out split。

数据不足时只定义本路线最小 campaign/intervention schema，不训练名义上的 world model，也不启动额外基础路线。

## 4. 模型路线

P0：统一 observational multitask model 与 retrieval baseline。  
P1：intervention-conditioned latent dynamics / structural causal surrogate。  
P2：显式 hypothesis set 与 Bayesian posterior update。  
P3：utility + information-gain experiment design。  
P4：prospective cross-family transfer；必要时人类科学家审批实验。

知识图谱用于 provenance、entity resolution 和检索；它不是因果 world model 本身。

## 5. 评估

- 8/16/32-shot held-out protein adaptation；
- unseen intervention effect 与 counterfactual calibration；
- mechanism/hypothesis ranking；
- hypothesis-discriminating experiment 的 information gain；
- 相同实验预算下的 cumulative scientific utility；
- 是否发现预先未指定但可复现实验验证的决定因素。

基线：per-campaign surrogate、pooled PLM model、retrieval+in-context、hierarchical Bayes、UCB/BO、PRAXIS-like shared model。

## 6. 阶段门

- 离线：至少 3 个 held-out campaigns 的 few-shot transfer 显著优于 pooled/per-task baseline。
- 机制：预注册的 intervention test 上方向和校准可靠，而非只拟合相关性。
- 前瞻：选择的 hypothesis-discriminating experiments 实际减少 competing posterior entropy。
- No-Go：campaign identity 泄漏、跨 assay 负迁移、不可识别机制被强行解释。

## 7. 资源

AI 10k–100k H100 等效 GPU-hours、8–64 GPU；8–15 人。离线原型 6–12 月，可靠前瞻 12–36 月；实验 campaign 是决定性瓶颈。

## 8. 参考

- [PRAXIS（2026 预印本）](https://www.biorxiv.org/content/10.64898/2026.08.14.744985v1)
- [Autonomous laboratory perspective](https://www.nature.com/articles/s43246-026-01219-5)
- [EVOLVEpro](https://doi.org/10.1126/science.adr6006)
- [ORI](https://doi.org/10.1038/s41467-026-69855-6)
- [Teacher/Baseline 注册表](../../prd/08-Teacher模型与Baseline注册表.md)
- [当前路线图](../../prd/09-Route03至10创新项目路线图.md)
