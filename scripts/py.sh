#!/bin/bash
# run a python script from the scripts dir inside the WSL env, cwd = run dir
export PATH=$HOME/gizmo_mw/env/bin:$PATH
cd ~/gizmo_mw/run
S=$1; shift
python -I /mnt/c/Users/patel/gizmo_mw/scripts/$S "$@"
