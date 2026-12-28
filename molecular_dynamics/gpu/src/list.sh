#!/bin/sh
set -eu
src=$(cd "$(dirname "$0")";pwd -P)
mkdir -p list
python3 - "$src" <<'PY'
from pathlib import Path
import sys
text=Path('gen/OpenCLNonbondedUtilities.cpp').read_text()
key='downloadCountEvent.wait();'
assert text.count(key)==1
Path('list/checked.cpp').write_text(text.replace(key,key+'\n'+(Path(sys.argv[1])/'check_list.inc').read_text()+(Path(sys.argv[1])/'check_rounds.inc').read_text()))
PY
sh "$src/build.sh" object list/checked.cpp
mv obj/checked.o list/
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
clang++ -dynamiclib -o list/libOpenMMOpenCL.dylib list/checked.o $(ls obj/*.o | grep -v OpenCLNonbondedUtilities.o) -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
