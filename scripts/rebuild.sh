#!/bin/bash
export CONDA_ENV=$HOME/gizmo_mw/env
export PATH=$CONDA_ENV/bin:$PATH
cd ~/gizmo_mw/gizmo
sed -i 's/^OPTIMIZE = -fcommon -O2 -march=native -funroll-loops$/OPTIMIZE = -fcommon -O2 -g -funroll-loops/' Makefile
grep -n 'OPTIMIZE = -fcommon -O2' Makefile
cp /mnt/c/Users/patel/gizmo_mw/scripts/Config.sh Config.sh
make clean > /dev/null 2>&1
make -j16 > build3.log 2>&1 && echo BUILD_OK || tail -20 build3.log
