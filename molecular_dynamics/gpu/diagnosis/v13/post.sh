#!/bin/sh
# Recheck the list after several molecular reorders, without changing the timed plugin.
set -eu
here=$(cd "$(dirname "$0")"; pwd -P)
src=$(cd "$here/../../src"; pwd -P)
mkdir post
sed 's/++iteration==0 || iteration==4/++iteration==251 || iteration==252/; s/iteration==9 || iteration==30 || iteration==101 || iteration==250/iteration==300 || iteration==502 || iteration==755 || iteration==1000/' list/checked.cpp > post/after.cpp
sh "$src/build.sh" object post/after.cpp
mv obj/after.o post/
lib=$(python3 -c 'import openmm,pathlib;print(pathlib.Path(openmm.__file__).resolve().parents[1]/"OpenMM.libs/lib")')
clang++ -dynamiclib -o post/libOpenMMOpenCL.dylib post/after.o $(ls obj/*.o | grep -v OpenCLNonbondedUtilities.o) -framework OpenCL -L"$lib" -Wl,-rpath,"$lib" -lOpenMM
python3 "$here/validate.py" post
