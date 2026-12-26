"""Put faults of known slip into a layer on the bent plate and print what faults.py finds: check_faults.py run.cfg"""
import sys
from types import SimpleNamespace

import numpy as np
from scipy.ndimage import gaussian_filter

from bmf import Run
from faults import Horizons, find_faults

BEND = np.radians(18)      # tilt of each limb
BAND = 1.8                 # m: the slip is spread over a band as wide as in the model
NOISE = 0.05               # m: scatter of the displacements, as between the markers
# name: faults (place at the surface, direction of the dip, dip, slip), turn of all blocks (deg). The faults slip one
# after another, so a later one cuts an earlier one in two pieces where they cross.
CASES = {
    "no fault, turned blocks": ([], 15),
    "one fault": ([(0, 1, 60, 10)], 0),
    "two parallel faults, 11 m apart, turned blocks": ([(-5, 1, 60, 10), (6, 1, 60, 6)], 15),
    "four parallel faults, 10 m apart, turned blocks": ([(-16, 1, 58, 8), (-6, 1, 58, 14), (5, 1, 58, 5),
                                                         (15, 1, 58, 10)], 15),
    "two faults that cross": ([(20, -1, 60, 5), (-20, 1, 60, 14)], 10),
    "a graben": ([(28, -1, 62, 9), (-24, 1, 60, 6), (-13, 1, 60, 12), (-2, 1, 60, 4)], 8),
}


class Known(Horizons):
    def __init__(self, run, faults, turn):
        self.s, self.h = np.arange(-190, 191.0), np.arange(1.0, run.H - 0.4)
        s0, h0 = np.meshgrid(self.s, self.h)
        x, z = s0.copy(), h0 - run.H
        for place, sign, dip, slip in faults:
            hanging = 0.5 * (1 + np.tanh(sign * (x - place + sign * z / np.tan(np.radians(dip))) / BAND))
            x = x + hanging * slip * sign * np.cos(np.radians(dip))
            z = z - hanging * slip * np.sin(np.radians(dip))
        x, z = x * np.cos(turn) - z * np.sin(turn), z * np.cos(turn) + x * np.sin(turn)
        top = run.from_plate(0.0, run.H, BEND)
        s, h = run.to_plate(x + top[0], z + top[1], BEND)
        random = np.random.default_rng(1)
        us, uh = (u + 3.5 * gaussian_filter(random.normal(0, NOISE, u.shape), 1) for u in (s - s0, h - h0))
        self.set(run, SimpleNamespace(t=1.0, tilt=BEND), us, uh)


def text(faults):
    return ", ".join(f"{slip:.1f} m to the {'right' if sign > 0 else 'left'}" for sign, slip in faults) or "none"


if __name__ == "__main__":
    run = Run(sys.argv[1])
    for name, (faults, turn) in CASES.items():
        found = [f for f in find_faults(Known(run, faults, np.radians(turn))) if f.slip.max() >= 1]
        print(f"{name}\n  true:  {text(sorted(((f[1], f[3]) for f in faults), key=lambda f: -f[1]))}")
        print(f"  found: {text(sorted(((f.sign, np.median(f.slip)) for f in found), key=lambda f: -f[1]))}")
