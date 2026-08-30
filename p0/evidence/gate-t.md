# Gate T Evidence Report

- Status: **FAIL**
- Evaluated at: `2026-08-30T19:09:43.308561+00:00`
- Benchmark snapshot: `not frozen`

## Checks

| Check | Status | Expected | Result |
|---|---|---|---|
| model_registry | PASS | seven model cards and at least two isolated judges | Model registry is valid. |
| frozen_model_artifacts | NEEDS_REVIEW | commit, checkpoint SHA256, container digest, cutoff and reviewed license snapshot | Model artifacts remain unfrozen. |
| judge_isolation | PASS | Protenix-v2 and Chai-1 are judges and cannot enter training/selection views | Judge role isolation is enforced. |
| benchmark_v1 | FAIL | 500-2,000 unique conditions with at least 100 encrypted holdout conditions | Only 74 unique source conditions are available. |
| gpu_smoke | NEEDS_REVIEW | at least six real-GPU models, including both independent judges | Real GPU evidence is incomplete. |
| repeatability | NEEDS_REVIEW | maximum timing coefficient of variation < 0.20 | No repeated real-GPU timing groups are available. |
| trajectory_smoke | NEEDS_REVIEW | 100-500 readable trajectory records | Trajectory smoke set is incomplete. |
| cost_ledger | NEEDS_REVIEW | GPU-hour, wall time, retries and unique successes from real runs | Cost ledger lacks real-run evidence. |
| lineage | NEEDS_REVIEW | 100% real runs trace model/config/condition/artifacts | No complete real-run lineage is available. |

## Blockers

- Model commits/checkpoints/images/licenses are not fully frozen.
- Benchmark v1 has not been frozen with an encrypted holdout.
- Real Linux/NVIDIA pilot evidence is not present.
- Real-GPU repeatability evidence is incomplete or exceeds 20% variation.
- The readable real trajectory set is outside the required 100-500 range.
- The cost ledger is missing real evidence or failed integrity validation.
- Real-run model, container, checkpoint, or artifact lineage is incomplete.

## Next actions

- Run registry validation after installing weights and recording immutable hashes.
- Build at least 500 unique conditions and seal at least 100 holdout conditions.
- Execute the frozen pilot plan on the approved 80/96GB GPU host.
- Repeat identical model/config timing groups and investigate unstable groups.
- Collect and hash 100-500 readable Complexa/RFD3 trajectory records.
- Regenerate the cost ledger directly from the immutable run ledger.
- Re-run incomplete cases with frozen lineage and readable hashed artifacts.
