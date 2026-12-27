#!/bin/sh
# macOS only, profile fresh child jobs separately from production timings.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
export OPENMM_CPU_THREADS=2
export GMX_INC="${GMX_INC:-/opt/homebrew/share/gromacs/top}"
for app in gmx omm;do
  if [ "$app" = gmx ];then
    MallocStackLogging=1 gmx mdrun -s nve2.tpr -nsteps 1200 -ntmpi 1 -ntomp 2 -deffnm mem -pin off -noconfout > mem.out 2>&1 &
  else
    MallocStackLogging=1 python3 "$here/openmm_run.py" 2 profile > memomm.out 2>&1 &
  fi
  pid=$!
  sleep 2
  malloc_history $pid -allBySize > "$app.alloc" 2> "$app.histlog" || { cat "$app.histlog"; exit 1; }
  wait $pid
done
python3 "$here/openmm_run.py" 2 sample > sample.out 2>&1 &
pid=$!
while ! grep -q initial_energy sample.out && kill -0 "$pid" 2>/dev/null; do sleep 0.02; done
sample "$pid" 120 2 -file omm.sample
wait "$pid"
