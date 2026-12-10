#!/bin/bash
export PATH=$HOME/gizmo_mw/env/bin:$PATH
cd ~/gizmo_mw/run
tail -8 gizmo_smoke.out
x86_64-conda-linux-gnu-addr2line -f -C -e ~/gizmo_mw/gizmo/GIZMO 0x6dea 0x15712 0x396d
