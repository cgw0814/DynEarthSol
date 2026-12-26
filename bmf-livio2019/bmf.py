"""Read a run of the bending-moment-fault model and measure it in the frame of the bent base plate."""
import configparser
import glob
import os

import h5py
import numpy as np


class Run:
    """One model run: Run("runs/10B/bmf-10B.cfg")."""

    def __init__(self, cfg):
        c = configparser.ConfigParser(inline_comment_prefixes="#", strict=False)
        c.read(cfg)
        self.cfg, self.dir = c, os.path.dirname(os.path.abspath(cfg))
        self.name = c["sim"]["modelname"]
        self.H = c.getfloat("mesh", "zlength")
        self.L = c.getfloat("mesh", "xlength")
        bc = lambda k: c.getfloat("bc", k, fallback=0.0)
        self.rate = np.radians(bc("bending_rate"))                    # tilt of each limb, rad/yr
        self.xc, self.W, self.depth = bc("bending_xcenter"), bc("bending_width"), bc("bending_neutral_depth")
        edge = bc("bending_edge_width")
        share = bc("bending_edge_share") if edge > 0 else 0.0
        middle = self.W / 2 - edge
        self.s0 = np.array([0, middle, self.W / 2])                   # start of each part: middle, edge, limb
        self.per_tilt = np.array([(1 - share) / middle, share / edge if edge > 0 else 0.0, 0.0])
        self.sediment = c.getint("mat", "mattype_sediment", fallback=0)
        self.files = sorted(glob.glob(f"{self.dir}/{self.name}.save.*.vtkhdf"))

    def frame(self, i):
        return Frame(self, self.files[i])

    def __len__(self):
        return len(self.files)

    def plate(self, a):
        """Start points (x, z from the crest of the neutral line), tilts and curvatures of the parts at tilt a (rad)."""
        k = self.per_tilt * a
        th = np.array([0, k[0] * self.s0[1], a])
        P = np.zeros((3, 2))
        for i in range(2):
            ds = self.s0[i + 1] - self.s0[i]
            half = 0.5 * k[i] * ds
            chord = ds * np.sinc(half / np.pi)
            P[i + 1] = P[i] + chord * np.array([np.cos(th[i] + half), -np.sin(th[i] + half)])
        return P, th, k

    def layer_tilt(self, s, a):
        """Tilt (rad, down to +s) of a layer that follows the plate, at the arc length s from the crest."""
        _, th, k = self.plate(a)
        i = np.digitize(np.abs(s), self.s0[1:])
        return np.sign(s) * (th[i] + k[i] * (np.abs(s) - self.s0[i]))

    def stretch(self, s, h, a):
        """Length of a layer at the height h over the base that follows the plate, against its first length."""
        return 1 + self.plate(a)[2][np.digitize(np.abs(s), self.s0[1:])] * (h + self.depth)

    def to_plate(self, x, z, a):
        """(s, h) of points: arc length along the neutral line from the crest, height over the base along its normal."""
        P, th, k = self.plate(a)
        X, Z = np.asarray(x, float) - self.xc, np.asarray(z, float) + self.H + self.depth
        sign, X = np.where(X < 0, -1.0, 1.0), np.abs(X)
        part = np.zeros(X.shape, int)
        for i in (1, 2):
            part[(X - P[i, 0]) * np.cos(th[i]) - (Z - P[i, 1]) * np.sin(th[i]) >= 0] = i
        s, h = np.empty(X.shape), np.empty(X.shape)
        for i in range(3):
            m = part == i
            t = (X[m] - P[i, 0]) * np.cos(th[i]) - (Z[m] - P[i, 1]) * np.sin(th[i])
            n = (X[m] - P[i, 0]) * np.sin(th[i]) + (Z[m] - P[i, 1]) * np.cos(th[i])
            if k[i] > 1e-9:
                s[m] = np.arctan2(t, n + 1 / k[i]) / k[i]
                h[m] = np.hypot(t, n + 1 / k[i]) - 1 / k[i]
            else:
                s[m], h[m] = t, n
            s[m] += self.s0[i]
        return sign * s, h - self.depth

    def from_plate(self, s, h, a):
        P, th, k = self.plate(a)
        s, h = np.broadcast_arrays(np.asarray(s, float), np.asarray(h, float) + self.depth)
        sign, S = np.where(s < 0, -1.0, 1.0), np.abs(s)
        i = np.digitize(S, self.s0[1:])
        ds = S - self.s0[i]
        half = 0.5 * k[i] * ds
        chord, mid, end = ds * np.sinc(half / np.pi), th[i] + half, th[i] + 2 * half
        X = P[i, 0] + chord * np.cos(mid) + h * np.sin(end)
        Z = P[i, 1] - chord * np.sin(mid) + h * np.cos(end)
        return self.xc + sign * X, Z - self.H - self.depth


class Frame:
    def __init__(self, run, path):
        self.run, self.path = run, path
        with h5py.File(path) as f:
            self.t = float(f["time_yr"][0])
            self.x, self.z = f["coordinate"][:].T
            self.v = f["velocity"][:]
            self.coord0 = f["coord0"][:]
            self.conn = f["connectivity"][:]
            self.flag = f["bcflag"][:]
            self.pls = f["plastic strain"][:]
            self.dpls = f["plastic strain-rate"][:]
            self.stress = f["stress"][:]
            self.strain = f["strain"][:]
            self.seg, self.segflag = f["segment"][:], f["segflag"][:, 0]
            self.mx, self.mz = f["markerset.coord"][:].T
            self.mmat = f["markerset.mattype"][:]
            self.mtime = f["markerset.time"][:]            # deposition, yr
            self.melem = f["markerset.elem"][:]
        self.tilt = run.rate * self.t                 # of each limb, rad
        self.interlimb = 180 - 2 * np.degrees(self.tilt)

    def side(self, bit):
        """Nodes of a side in order of x: 1, 2 the x walls, 16 the base, 32 the surface."""
        n = np.flatnonzero(self.flag & bit)
        return n[np.argsort(self.x[n] if bit >= 16 else self.z[n])]

    def area(self):
        x, z, c = self.x, self.z, self.conn
        return 0.5 * abs((x[c[:, 1]] - x[c[:, 0]]) * (z[c[:, 2]] - z[c[:, 0]])
                         - (x[c[:, 2]] - x[c[:, 0]]) * (z[c[:, 1]] - z[c[:, 0]]))
