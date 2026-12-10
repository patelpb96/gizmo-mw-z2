#!/bin/bash
# usage: status.sh <outdir> <outfile>
cd ~/gizmo_mw/run
D=${1:-output}; O=${2:-gizmo_mw_z2.out}
echo "--- cpu.txt (last step) ---"; grep -E '^Step|^ *total' $D/cpu.txt 2>/dev/null | tail -2
echo "--- timing ---"; tail -3 $D/timings.txt 2>/dev/null
grep -E 'Sync-Point|Time:' $O 2>/dev/null | tail -2
echo "--- snapshots ---"; ls $D/snapshot_*.hdf5 2>/dev/null | wc -l; ls $D/snapshot_*.hdf5 2>/dev/null | tail -1
echo "--- sfr (last) ---"; tail -1 $D/sfr.txt 2>/dev/null
stat -c '%y' $O 2>/dev/null; date
tail -3 ${O%.out}.err 2>/dev/null
