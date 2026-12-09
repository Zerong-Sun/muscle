# 碱后酶残活前瞻验证接入

已锁定两套开发候选。M1 使用工况和复测条件，35M 候选加入冻结的 ESM‑2 表征。两套候选均使用同一 62 条开发观测拟合，并在保存后逐条重载核对。当前前瞻盲测结果为 0，现有五个回顾性独立组不足以提供有限的 90% 组级区间，也缺少前瞻校准队列。本地生成路径以仓库根目录为基准。模型文件与哈希 `outputs/alkali-mac-training/model-lock/lock_manifest.json` · 当前盲测输入审计 `outputs/alkali-mac-training/model-lock/prospective_readiness.json`

## 盲测输入

本轮盲测登记的是功能维度的碱后酶残活端点 `enzyme_residual_activity_after_alkali`，单位为 `percent`，标签绑定处理后的复测和原始参照。开发快照已包括全部用于拟合与选择的观测。有效盲测家族、谱系和同源关系按项目已有的登记与复核流程留档。现有私有参考候选筛查中的部分蛋白属于完整性任务，酶残活候选须有本端点可测的确切蛋白和参照。[私有前瞻数据接入](../../datasets/alkaliprotein/README.md#私有前瞻数据接入)

| 文件 | 字段或作用 |
| --- | --- |
| `cases.csv` | `case_id,condition_id,task_id,unit,construct_id,exposure_ph,exposure_alkali_molar,exposure_temperature_c,exposure_duration_h,exposure_cycles,denominator,exposure_alkali,exposure_metadata_json,readout_protocol_json` |
| `chains.csv` | `construct_id,chain_id,sequence_sha256,sequence,chain_role,copy_number` |
| `cohort.csv` | `case_id,condition_id,task_id,unit,family_id,parent_id,sequence_sha256,family_evidence` |
| `registration.json` | 引用开发快照、真实登记、冻结模型字节、同源审阅、预测表回执及时间和哈希 |
| `prediction_input_receipt.json` | 固定模型及锁清单、实际评分输入、链表、预测表和 35M 表征文件的哈希 |
| `results.csv` 与 `results_manifest.json` | 记录实测、失败和未测，按原登记哈希回连。点值、区间和删失保留原表达 |

`cases.csv` 只放预测时可知的数据。缺失工况留空，NaOH 浓度字段用终浓度 M，暴露 pH 和复测 pH 分别进入对应字段。多链 35M 预测使用每条受测链的表征和已报告的计量。高浓度 NaOH 工况的范围支持须单独核查。

现有模型已经冻结，新队列登记将 `reservation_mode` 设为 `post_freeze_prospective`。模型冻结、队列预留、预测回执和实测按这个顺序发生，时间保留时区。登记需填写实际预留、预测回执和同源审阅出处，并保存候选表、预测表和模型文件的 SHA‑256。核验器同时检查模型旁的 `lock_manifest.json`。外部评分至少需要三个与开发集隔离的家族。每个登记个案都留存实测、失败或未测记录。

## 预测、支持范围与测后评分

从仓库根目录运行。`batch` 指向私有盲测输入目录，`checkpoint_35m` 指向已核验的官方 35M 权重目录。保存预测并完成真实登记后再接入结果。

```bash
work=outputs/alkali-mac-training
src=datasets/alkaliprotein
locked="$work/model-lock"

python "$src/mac_training_lock.py" predict "$locked/M1.json" \
  "$batch/cases.csv" "$batch/predictions_m1.csv" \
  --chains "$batch/chains.csv" --input-receipt "$batch/prediction_input_receipt_m1.json"
python "$src/mac_training_embeddings.py" --chains "$batch/chains.csv" \
  --model 35m --device mps --checkpoint-dir "$checkpoint_35m" --output "$batch/esm2_35m.npz"
python "$src/mac_training_lock.py" predict "$locked/M3_35M.json" \
  "$batch/cases.csv" "$batch/predictions_35m.csv" \
  --chains "$batch/chains.csv" --embedding "$batch/esm2_35m.npz" \
  --input-receipt "$batch/prediction_input_receipt_35m.json"
python "$src/mac_training_external.py" support "$locked/M1.json" "$work/views" \
  "$batch/cases.csv" "$batch/chains.csv" "$batch/input_support.json"
```

每套模型的登记目录保存该次的 `predictions.csv`、`prediction_input_receipt.json`、`cases.csv` 和 `chains.csv`。35M 队列同时保留回执所指的表征及元数据文件原名。将输入回执的 SHA‑256 填入登记 `prediction_input_receipt_sha256`。审计核对输入文件、输出文件和实际序列哈希，实验室执行的条件仍按登记及原始实验记录复核。测量前核验登记包，测量后的结果哈希写入独立的 `results_manifest.json`，并引用原登记哈希。登记文件内联 `results_sha256` 的格式仅用于兼容训练前登记的旧批次。所有登记个案须使用锁定端点和单位。已出现在开发集中的亲本不能通过更换家族名进入前瞻队列。评分器检查结果哈希、缺失个案记录、预测回执顺序与家族准入，再计算各家族的绝对区间误差。支持报告比较暴露工况的训练边际范围和双向覆盖不少于 80% 的最近训练链。

```bash
snapshot=outputs/alkaliprotein/local-v0.6.2-sequence-review
python "$src/audit_prospective.py" "$snapshot" "$registered_m1_batch/preflight.json" \
  --plan-dir "$registered_m1_batch" --model-artifact "$locked/M1.json"

python "$src/mac_training_external.py" score "$snapshot" \
  "$registered_m1_batch" "$locked/M1.json" "$registered_m1_batch/scoring_report.json"
```

## 90% 组级区间

校准和最终盲测分别登记。两份 `cohort.csv` 都为每个个案填写 `independent_group_id`。同一家族的个案归入同一个组。登记填写 `validation_role`，分别取 `calibration` 和 `final_test`，并保存共同的 `group_sampling_protocol` 和各自的 `independent_group_review_reference`。审阅引用应支持按同一采样和测量规则组织独立组。执行时核对两批的个案、家族、亲本、链哈希和组名均无交叉，且沿用同一个模型锁。两批的输入回执绑定状态都必须为 `verified`。

校准使用每个预设组内误差的最大值。点测量取绝对误差，双侧区间取离预测更远的端点，单侧删失保留无界上限。按 `ceil((n+1)×0.9)` 取秩，至少需要 9 个独立校准组才能取得有限秩。只有登记个案均有定量结果、且所取的误差值有限时才生成区间半宽。90% 覆盖目标的单位是按相同规则抽取的新组，覆盖解释依赖组之间的交换性。[共形预测方法](https://arxiv.org/abs/2107.07511)

校准实测齐全后生成 `calibration.json`。将它的 SHA‑256 填入最终盲测登记的 `calibration_sha256`。最终预测回执应晚于校准实测，并早于最终测量。

```bash
python "$src/mac_training_calibration.py" calibrate "$snapshot" "$calibration_batch" \
  "$locked/M1.json" "$calibration_batch/calibration.json"
python "$src/mac_training_calibration.py" evaluate "$snapshot" "$calibration_batch" \
  "$calibration_batch/calibration.json" "$final_batch" "$locked/M1.json" \
  "$final_batch/interval_evaluation.json"
```

测量前运行第二条命令可检查登记并生成逐个案区间。收到结果后指定一个新的报告路径复跑。最终结果同时列出确认覆盖、确认未覆盖和无法判定的组。若一个组的定量结果与预测区间完全不相交，该组记为确认未覆盖。其余仍有缺失结果或部分重叠删失结果的组记为无法判定。至少收到一个定量结果后才计算经验覆盖上下界。当前已完成流程核验，前瞻实测和实际区间半宽仍待登记结果。[校准入口](../../datasets/alkaliprotein/mac_training_calibration.py)

### 登记 pH 网格的联合区间和阈值

需要查询 pH 曲线时，在校准和最终队列的 `registration.json` 预先登记同一个数值数组 `ph_profile_grid`。每个独立组包含一个构建体，并覆盖该数组的每个唯一格点。除暴露 pH 外，两队列使用同一个已登记的单阶段暴露和复测协议，明确温度、时长、缓冲配方或定量试剂、复测及参照。已验证的输入回执提供实际工况与受测链的关联，实验室执行及组的可交换性仍由原始记录和分组审阅支持。

```bash
python "$src/mac_training_calibration.py" profile "$snapshot" "$calibration_batch" \
  "$calibration_batch/calibration.json" "$final_batch" "$locked/M1.json" \
  "$final_batch/ph_profile_report.json" --threshold 80
```

报告按登记组返回锁定模型的原始预测、联合区间和格点状态。只有两个相邻格点的区间分别完整落在阈值两侧，才报告夹住阈值的 pH 范围。预测区间的覆盖解释适用于按相同规则抽取的可交换新组。实际覆盖率另按最终测量计算，在尚无定量结果时留空。当前实测证据仍不足以签发正式 pH 区间。 [登记网格入口](../../datasets/alkaliprotein/mac_training_calibration.py)

最终队列可预登记 `ph_profile_thresholds_percent`，例如 `[50, 80]`。验收报告会标明此次阈值是否预登记，未登记的阈值按探索性结果呈现。读取经回执核验的最终测量后，`threshold_validation` 逐格点保留实测区间或删失界，再逐对比较相邻格点的跨越方向。报告分别计入同向、反向、误报、漏报和预测弃判。实测缺失、定性或区间跨阈值时，该格点对留为未判定，中间缺失格点不会被跳过。汇总同时记录独立组数和全部格点都可判定的组数。
