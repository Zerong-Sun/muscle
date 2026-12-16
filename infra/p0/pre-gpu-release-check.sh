#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$repo_root"

python_bin="$(command -v python3.11 || command -v python3 || true)"
if [[ -z "$python_bin" ]]; then
  echo "Python 3.11+ is required." >&2
  exit 69
fi

node_bin="$(command -v node || true)"
if [[ -z "$node_bin" ]] || [[ "$("$node_bin" -p 'Number(process.versions.node.split(".")[0])')" -lt 22 ]]; then
  echo "Node.js 22+ is required for Route dashboard validation." >&2
  exit 69
fi

if [[ ! -x .venv/bin/muscle-p0 ]]; then
  "$python_bin" -m venv .venv
  .venv/bin/pip install -e '.[dev]'
fi

.venv/bin/ruff check src tests properties
.venv/bin/mypy src/muscle_p0
.venv/bin/pytest --cov=muscle_p0 --cov-report=term-missing --cov-fail-under=80
"$node_bin" archive/route-dashboard/scripts/validate-data.mjs
"$node_bin" --test archive/route-dashboard/tests/*.test.mjs
.venv/bin/muscle-p0 registry validate
.venv/bin/muscle-p0 registry export-schema
.venv/bin/muscle-p0 materials validate
.venv/bin/muscle-p0 runtime preflight \
  --profile p0/runtime/gpu-handoff.example.yaml \
  --level repo
.venv/bin/muscle-p0 runtime preflight \
  --profile p0/runtime/gpu-handoff-large-memory.example.yaml \
  --level repo

plan_dir="$(mktemp -d /tmp/muscle-pre-gpu-plan.XXXXXX)"
.venv/bin/muscle-p0 pilot plan \
  --conditions p0/pilot/smoke-conditions.jsonl \
  --matrix-path p0/pilot/wave00-v100-interface.yaml \
  --gpu-count 2 \
  --output "$plan_dir/wave00.jsonl"
.venv/bin/muscle-p0 pilot plan \
  --conditions p0/pilot/smoke-conditions.jsonl \
  --matrix-path p0/pilot/wave01-large-memory-smoke.yaml \
  --gpu-count 4 \
  --output "$plan_dir/wave01.jsonl"
.venv/bin/muscle-p0 pilot plan \
  --conditions p0/pilot/smoke-conditions.jsonl \
  --matrix-path p0/pilot/wave02-repeatability-throughput.yaml \
  --gpu-count 4 \
  --output "$plan_dir/wave02.jsonl"

bash -n \
  infra/p0/pre-gpu-release-check.sh \
  infra/p0/prepare-gpu-host.sh \
  infra/p0/run-first-wave.sh
git diff --check

set +e
.venv/bin/muscle-p0 gate report
gate_exit="$?"
set -e
if [[ "$gate_exit" -ne 0 && "$gate_exit" -ne 2 ]]; then
  echo "Gate report failed unexpectedly with exit code $gate_exit." >&2
  exit "$gate_exit"
fi

echo "Repository release checks passed."
echo "Gate exit code: $gate_exit (0=ready; 2=scientific/external blockers remain)."
echo "Generated pilot plans: $plan_dir"
