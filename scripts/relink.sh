#!/bin/bash
cd ~/gizmo_mw
MAMBA_ROOT_PREFIX=$HOME/gizmo_mw/mamba ./bin/micromamba install -y -p $HOME/gizmo_mw/env -c conda-forge zlib >/dev/null 2>&1
ls env/lib/libz.so*
export CONDA_ENV=$HOME/gizmo_mw/env
export PATH=$CONDA_ENV/bin:$PATH
cd gizmo && make -j16 > build2.log 2>&1 && echo BUILD_OK
tail -3 build2.log
ls -la GIZMO
