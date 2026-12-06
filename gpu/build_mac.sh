#!/bin/bash
# Build DynEarthSol of this folder's repository, with the GPU link (gpu_bridge.hpp), and install
# Quadrants into a Python environment.
# usage: gpu/build_mac.sh [PYTHON]    default PYTHON: the python of the active conda env, else python3
#
# Makes dynearthsol2d, with MMG (remeshing), HDF5 (the .vtkhdf output files) and OpenMP.
# DynEarthSol needs both MMG and HDF5: MMG is built here from the mmg submodule, with cmake, and
# HDF5 and OpenMP come from Homebrew (or HDF5 from the active conda environment).
# Needs: Apple command line tools, and  brew install cmake hdf5 libomp
set -e
des="$(cd "$(dirname "$0")/.." && pwd)"
py="${1:-$(command -v python || command -v python3)}"

# what MMG, HDF5 and OpenMP need, before a long build stops half way
missing=""
command -v cmake >/dev/null || missing="$missing cmake"
brew_has() { command -v brew >/dev/null && [ -d "$(brew --prefix "$1" 2>/dev/null)" ]; }
brew_has hdf5 || [ -f "${CONDA_PREFIX:-/nonexistent}/include/hdf5.h" ] || missing="$missing hdf5"
brew_has libomp || missing="$missing libomp"
if [ -n "$missing" ]; then
    echo "DynEarthSol needs MMG (built with cmake), HDF5 and OpenMP. Missing:$missing"
    echo "Install them with:  brew install$missing"
    exit 1
fi

"$py" -m pip install -q quadrants==1.5.0 numpy
git -C "$des" submodule update --init --recursive        # mmg and the other libraries
make -C "$des" ndims=2 openmp=1 -j6

# check that the program has what it needs
otool -L "$des/dynearthsol2d" | grep -q libhdf5 || { echo "Error: dynearthsol2d is not linked with HDF5"; exit 1; }
otool -L "$des/dynearthsol2d" | grep -q libomp || { echo "Error: dynearthsol2d is not linked with OpenMP"; exit 1; }
ls "$des"/mmg/build/lib/libmmg2d.* >/dev/null 2>&1 || { echo "Error: MMG was not built"; exit 1; }
echo
echo "Ready: dynearthsol2d with MMG, HDF5 and OpenMP. Run a model with:"
echo "  \"$py\" \"$des/gpu/run.py\" model.cfg --des \"$des/dynearthsol2d\""
