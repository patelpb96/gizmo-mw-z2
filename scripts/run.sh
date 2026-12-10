#!/bin/bash
# usage: run.sh <params-file-in-scripts-dir> [restartflag]
export PATH=$HOME/gizmo_mw/env/bin:$PATH
export OMPI_MCA_rmaps_base_oversubscribe=1
export OMP_NUM_THREADS=1
cd ~/gizmo_mw/run
cp /mnt/c/Users/patel/gizmo_mw/scripts/$1 ./$1
# TREECOOL must sit in the run dir with ## comment lines removed
grep -v '^##' ~/gizmo_mw/gizmo/cooling/TREECOOL > TREECOOL
mkdir -p $(awk '/^OutputDir/{print $2}' ./$1)
NP=${NP:-12}
echo "running with $NP ranks"
mpirun --use-hwthread-cpus -np $NP ~/gizmo_mw/gizmo/GIZMO ./$1 $2 > gizmo_${1%.params}.out 2> gizmo_${1%.params}.err
echo "EXIT $?"
