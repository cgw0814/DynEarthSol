#!/bin/bash
# Build the two DynEarthSol programs of this folder's repository, with the GPU link
# (gpu_bridge.hpp), and install Quadrants into a Python environment.
# usage: gpu/build_mac.sh [PYTHON]        default PYTHON: the python of the active conda env, else python3
#
# Makes dynearthsol2d-mmg (remeshes with MMG, needs cmake) and dynearthsol2d (remeshes with Triangle).
# Needs: Apple command line tools, and  brew install libomp hdf5 cmake
set -e
des="$(cd "$(dirname "$0")/.." && pwd)"
py="${1:-$(command -v python || command -v python3)}"
"$py" -m pip install -q quadrants==1.5.0 numpy
make -C "$des" ndims=2 hdf5=1 usemmg=1 -j6
mv "$des/dynearthsol2d" "$des/dynearthsol2d-mmg"
make -C "$des" ndims=2 hdf5=1 usemmg=0 -j6
echo
echo "Ready. Run a model with:"
echo "  \"$py\" \"$des/gpu/run.py\" model.cfg --des \"$des/dynearthsol2d-mmg\""
