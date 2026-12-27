#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")";pwd -P)
base=$(cd "$src/../../src";pwd -P)
mkdir -p diagnosis/obj
python3 - "$src" <<'PY'
from pathlib import Path
import sys
p=Path('gen/OpenCLNonbondedUtilities.cpp').read_text()
token='downloadCountEvent.wait();'
assert p.count(token)==1
Path('diagnosis/dump.cpp').write_text('#include <fstream>\n'+p.replace(token,token+'\n'+(Path(sys.argv[1])/'probe.inc').read_text()))
PY
sh "$base/build.sh" object diagnosis/dump.cpp
mv obj/dump.o diagnosis/obj/
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
clang++ -dynamiclib -o diagnosis/libOpenMMOpenCL.dylib diagnosis/obj/dump.o $(ls obj/*.o | grep -v OpenCLNonbondedUtilities.o) -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
if [ "${1:-}" = build ]; then exit 0; fi
if [ "${1:-}" = halves ]; then
    SAMPLE_VARIANT=wg128-narrow-dual-wide-center-motion-rank-split16 python3 "$src/sample.py" windows
    for control in splitall packed16; do
        mkdir "$control"
        (
            cd "$control"
            mkdir diagnosis
            ln -s ../../diagnosis/libOpenMMOpenCL.dylib diagnosis/
            for f in ../*.top ../*.itp ../warm.gro; do ln -s "$f" .; done
            SAMPLE_VARIANT=wg128-narrow-dual-wide-center-motion-rank-$control python3 "$src/sample.py" windows
        )
    done
    python3 "$src/compare_halves.py"
    clang++ -std=c++17 -O3 -DHALVES "$src/count.cpp" -o diagnosis/count
    diagnosis/count diagnosis/windows_*/*.bin > halves_coverage.csv
    mkdir -p uniform/diagnosis
    (
        cd uniform
        ln -s ../../diagnosis/libOpenMMOpenCL.dylib diagnosis/
        for f in ../*.top ../*.itp ../warm.gro; do ln -s "$f" .; done
        DUMP_VELOCITY=1 SAMPLE_VARIANT=wg128-narrow-dual-wide-center python3 "$src/sample.py" windows
    )
    clang++ -O3 -std=c++17 "$src/cuts.cpp" -o diagnosis/cuts
    diagnosis/cuts uniform/diagnosis > cuts.csv
    clang++ -O3 -std=c++17 "$src/levels.cpp" -o diagnosis/levels
    diagnosis/levels uniform/diagnosis > levels.csv
    exit
fi
if [ "${1:-}" = motion ]; then
    DUMP_VELOCITY=1 python3 "$src/sample.py" windows
    mkdir device
    (
        cd device
        mkdir diagnosis
        ln -s ../../diagnosis/libOpenMMOpenCL.dylib diagnosis/
        for f in ../*.top ../*.itp ../warm.gro; do ln -s "$f" .; done
        SAMPLE_VARIANT=wg128-narrow-dual-wide-center-motion-rank python3 "$src/sample.py" windows
        clang++ -O3 -std=c++17 "$src/count.cpp" -o count
        ./count diagnosis/windows_*/*.bin > ../device.csv
    )
    exit
fi
python3 "$src/sample.py"
clang++ -O3 -std=c++17 "$src/count.cpp" -o diagnosis/count
clang++ -O3 -std=c++17 "$src/windows.cpp" -o diagnosis/window_count
diagnosis/count diagnosis/live_*/*.bin diagnosis/snap_*/*.bin diagnosis/sorted_*/*.bin > diagnosis/frames.csv
diagnosis/window_count > diagnosis/windows.csv
python3 "$src/example.py" diagnosis
python3 "$src/report.py" diagnosis
