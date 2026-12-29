#!/bin/sh
# Run from the repository. Preserve all scratch data, also on failure.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
tmp=$(mktemp -d)
printf 'V16 scratch %s\n' "$tmp"
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}" PYTHONDONTWRITEBYTECODE=1
unset OPENMM_PLUGIN_DIR PROFILE_HEADER PYTHONOPTIMIZE V16_DUMP V16_LAYOUT
cd "$tmp"
sh "$here/setup.sh" "$@"
sh "$here/screen.sh"
sh "$here/inspect.sh"
sh "$here/validate.sh"
python3 "$here/pack16.py" "$tmp/archive"
python3 "$here/verify16.py" "$tmp/archive"
