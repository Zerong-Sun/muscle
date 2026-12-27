#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")"; pwd -P)
mkdir -p probe
cd probe
for sub in omm; do [ -e "$sub" ] || ln -s "../$sub" .; done
export PROFILE_HEADER="$src/events.h"
sh "$src/build.sh"
