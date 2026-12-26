"""Compare the bottom and the side walls of a run with the exact bent plate: check_base.py run.cfg"""
import sys

import numpy as np

from bmf import Run

run = Run(sys.argv[1])
print(" t (yr)  interlimb   base off the plate   ends of the base   walls off their planes   (m)")
for i in range(len(run)):
    f = run.frame(i)
    base = f.side(16)
    walls = np.concatenate([f.side(1), f.side(2)])
    s, h = run.to_plate(f.x[base], f.z[base], f.tilt)
    s_wall, _ = run.to_plate(f.x[walls], f.z[walls], f.tilt)
    ends, wall = abs(abs(s[[0, -1]]) - run.L / 2), abs(abs(s_wall) - run.L / 2)
    print(f"{f.t:7.3f} {f.interlimb:9.2f} {abs(h).max():18.2e} {ends.max():18.2e} {wall.max():20.2e}")
