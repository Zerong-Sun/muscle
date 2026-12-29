#!/bin/sh
# Offline archive checks. Python with NumPy, a C++17 compiler and shasum are required.
set -eu
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
for script in \
    tests/check.py \
    short_range/src/verify.py \
    short_range/screening/src/check.py \
    short_range/screening/ordered/src/check.py \
    short_range/screening/geometry/src/check.py \
    short_range/screening/arithmetic/src/check.py \
    short_range/screening/ewald/src/check.py \
    gpu/src/check.py \
    gpu/diagnosis/src/check_motion.py \
    gpu/diagnosis/src/check_sample.py \
    gpu/diagnosis/src/check_halves.py \
    gpu/diagnosis/src/check_tiers.py \
    gpu/diagnosis/src/check_split.py \
    gpu/diagnosis/src/check_rounds.py \
    gpu/diagnosis/src/check_joint.py \
    gpu/diagnosis/src/check_fp.py \
    gpu/diagnosis/src/check_energy.py \
    gpu/diagnosis/src/check_origin.py \
    gpu/diagnosis/src/check_precision.py \
    gpu/diagnosis/v13/check.py \
    gpu/diagnosis/v14/check.py \
    gpu/diagnosis/v15/verify15.py \
    gpu/diagnosis/v16/verify16.py
do
    printf '\n%s\n' "$script"
    python3 "$script"
done
printf '\nV5 archive checksums\n'
(cd gpu/diagnosis/results/v5 && shasum -a 256 -c SHA256SUMS)
printf '\nV12 database screens and GPU runs\n'
(cd database/v12 && shasum -a 256 -c SHA256SUMS)
python3 database/v12/check.py
python3 database/v12/timing.py | diff - database/v12/timing.csv
