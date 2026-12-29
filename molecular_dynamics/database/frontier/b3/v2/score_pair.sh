#!/bin/sh
set -eu
dir=$(cd "$(dirname "$0")" && pwd)
result=${1:?path to directory containing hold-base and hold-local}
base="$result/hold-base"
localrun="$result/hold-local"
seal=9e6bd0bcb592725a65de1e9e666a7d840b0c883836c293f2ee13472175e19d3b
sha() { shasum -a 256 "$1" | cut -d ' ' -f 1; }
test -s "$base/freeze.json" && test -s "$localrun/freeze.json" || exit 1
left=$(sha "$base/freeze.json")
right=$(sha "$localrun/freeze.json")
test ! -e "$result/pair.sha256" || { echo "Pair already frozen, use verify.py." >&2; exit 1; }
printf "%s  hold-base/freeze.json\n%s  hold-local/freeze.json\n" "$left" "$right" > "$result/pair.sha256"
/usr/bin/python3 -B "$dir/stage.py" score hold base "$base" "$left" "$seal" "$right"
/usr/bin/python3 -B "$dir/stage.py" score hold local "$localrun" "$right" "$seal" "$left"
/usr/bin/python3 -B "$dir/stage.py" audit hold base "$base"
/usr/bin/python3 -B "$dir/stage.py" audit hold local "$localrun"
