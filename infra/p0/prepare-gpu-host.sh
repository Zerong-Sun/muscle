#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "usage: $0 p0/private/gpu-handoff.yaml" >&2
  exit 64
fi

profile_path="$1"
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$repo_root"

if [[ ! -f "$profile_path" ]]; then
  echo "GPU handoff profile not found: $profile_path" >&2
  exit 66
fi

python_bin="$(command -v python3.11 || true)"
if [[ -z "$python_bin" ]]; then
  echo "python3.11 is required; run the reviewed Ansible playbook first" >&2
  exit 69
fi

if [[ ! -x .venv/bin/muscle-p0 ]]; then
  "$python_bin" -m venv .venv
  .venv/bin/pip install -e '.[dev]'
fi

.venv/bin/muscle-p0 runtime profile-validate --profile "$profile_path"
.venv/bin/muscle-p0 materials validate
.venv/bin/muscle-p0 runtime preflight --profile "$profile_path" --level repo
.venv/bin/muscle-p0 runtime preflight --profile "$profile_path" --level host \
  --output outputs/p0/runtime/host-preflight.json
.venv/bin/muscle-p0 materials fetch-code
.venv/bin/muscle-p0 benchmark fetch
.venv/bin/muscle-p0 benchmark ingest --overwrite

gpu_count="$($python_bin - "$profile_path" <<'PY'
import sys
import yaml
with open(sys.argv[1], encoding="utf-8") as handle:
    print(int(yaml.safe_load(handle)["expected_gpu_count"]))
PY
)"

.venv/bin/muscle-p0 pilot plan \
  --conditions p0/pilot/smoke-conditions.jsonl \
  --matrix-path p0/pilot/wave00-v100-interface.yaml \
  --gpu-count "$gpu_count" \
  --output outputs/p0/pilot/wave00-plan.jsonl

echo "Host preparation passed. No real model has been run."
echo "Next: review '.venv/bin/muscle-p0 materials plan', acquire/hash checkpoints,"
echo "build digest-pinned adapter images, freeze license snapshots and benchmark,"
echo "then require runtime preflight --level launch to pass."
