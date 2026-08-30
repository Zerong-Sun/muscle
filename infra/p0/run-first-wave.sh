#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
  echo "usage: $0 p0/private/gpu-handoff.yaml [wave-yaml] [conditions-jsonl]" >&2
  exit 64
fi

profile_path="$1"
wave_path="${2:-p0/pilot/wave00-v100-interface.yaml}"
conditions_path="${3:-p0/pilot/smoke-conditions.jsonl}"
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$repo_root"

if [[ ! -x .venv/bin/muscle-p0 ]]; then
  echo "Run infra/p0/prepare-gpu-host.sh first." >&2
  exit 69
fi

.venv/bin/muscle-p0 runtime preflight --profile "$profile_path" --level launch \
  --output outputs/p0/runtime/launch-preflight.json

readarray -t profile_values < <(.venv/bin/python - "$profile_path" <<'PY'
import sys
import yaml
with open(sys.argv[1], encoding="utf-8") as handle:
    profile = yaml.safe_load(handle)
print(int(profile["expected_gpu_count"]))
print(float(profile.get("hourly_instance_price_rmb") or 0.0))
PY
)
gpu_count="${profile_values[0]}"

wave_name="$(basename "$wave_path" .yaml)"
run_root="outputs/p0/${wave_name}"
mkdir -p "$run_root"

.venv/bin/muscle-p0 pilot plan \
  --conditions "$conditions_path" \
  --matrix-path "$wave_path" \
  --gpu-count "$gpu_count" \
  --output "$run_root/plan.jsonl"

run_command=run
if [[ -f "$run_root/runs.jsonl" ]]; then
  run_command=resume
fi
.venv/bin/muscle-p0 pilot "$run_command" \
  --plan "$run_root/plan.jsonl" \
  --conditions "$conditions_path" \
  --runs-dir "$run_root/runs" \
  --ledger-path "$run_root/runs.jsonl" \
  --candidates-path "$run_root/candidates.jsonl" \
  --trajectories-path "$run_root/trajectories.jsonl" \
  --workers "$gpu_count"

.venv/bin/muscle-p0 ledger summarize \
  --runs "$run_root/runs.jsonl" \
  --summary-path "$run_root/cost-ledger.json" \
  --parquet-path "$run_root/runs.parquet"

echo "First wave completed at $run_root."
echo "Do not start the next wave until failure classes, OOM boundaries, artifacts and"
echo "cost-per-usable-label have been reviewed and signed off."
