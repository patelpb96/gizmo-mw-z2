#!/bin/bash
# Build GIZMO inside WSL against the micromamba env at ~/gizmo_mw/env
set -e
export CONDA_ENV=$HOME/gizmo_mw/env
export PATH=$CONDA_ENV/bin:$PATH
cd ~/gizmo_mw/gizmo

if ! grep -q 'wsl-mamba' Makefile; then
python3 - <<'EOF'
s = open("Makefile").read()
block = '''#----------------------------
ifeq ($(SYSTYPE),"wsl-mamba")
CC       =  mpicc
CXX      =  mpicxx
FC       =  $(CC)
OPTIMIZE = -fcommon -O2 -march=native -funroll-loops
MKL_INCL = #
MKL_LIBS = #
GSL_INCL = -I$(CONDA_ENV)/include
GSL_LIBS = -L$(CONDA_ENV)/lib -Wl,-rpath,$(CONDA_ENV)/lib
FFTW_INCL= -I$(CONDA_ENV)/include
FFTW_LIBS= -L$(CONDA_ENV)/lib
HDF5INCL = -I$(CONDA_ENV)/include -DH5_USE_16_API
HDF5LIB  = -L$(CONDA_ENV)/lib -lhdf5 -lz
MPICHLIB = #
OPT     += -DDISABLE_ALIGNED_ALLOC
endif

'''
marker = '#----------------------------\nifeq ($(SYSTYPE),"github-ubuntu")'
assert marker in s, "marker not found"
s = s.replace(marker, block + marker, 1)
open("Makefile", "w").write(s)
EOF
fi

echo 'SYSTYPE="wsl-mamba"' > Makefile.systype
cp /mnt/c/Users/patel/gizmo_mw/scripts/Config.sh Config.sh
make clean > /dev/null 2>&1 || true
make -j16 > build.log 2>&1 && echo BUILD_OK || { echo BUILD_FAIL; grep -iE "error" build.log | head -30; tail -20 build.log; }
ls -la GIZMO 2>/dev/null || true
