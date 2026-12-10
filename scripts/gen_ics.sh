#!/bin/bash
set -e
export PATH=$HOME/gizmo_mw/env/bin:$PATH
mkdir -p ~/gizmo_mw/run
cd ~/gizmo_mw/run
python -I /mnt/c/Users/patel/gizmo_mw/scripts/make_mw_z2_ics.py --out mw_z2_ics.hdf5 "$@"
ls -la
