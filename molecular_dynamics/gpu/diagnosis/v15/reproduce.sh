#!/bin/sh
# Run from the repository. Preserve all scratch data, also on failure.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
tmp=$(mktemp -d)
printf 'V15 scratch %s\n' "$tmp"
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE V15_MODE
cd "$tmp"
sh "$here/setup.sh" "$@"
sh "$here/screen.sh"
sh "$here/validate.sh"
python3 "$here/pack15.py" "$tmp/archive"
python3 "$here/verify15.py" "$tmp/archive"
