"""Find the faults of a frame and measure them on marker horizons, as the paper does on photos.

A material point is named by its place before the folding: s0 along the layer from the crest, h0 over the base.
Markers keep their id, so frame 0 gives (s0, h0) of each one. Faults are found where a horizon jumps down and
opens against the rock around it, and their slip is that jump along the fault, in real space.
"""
import h5py
import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.ndimage import gaussian_filter, median_filter
from scipy.signal import find_peaks

STEP = 1.0     # grid spacing, m
SMOOTH = 1.0   # Gaussian smoothing of the displacements, in grid steps
REACH = 12     # distance, in grid steps, over which the rock beside a fault shows how it turned and stretched
ROCK = 1.25    # a piece of a horizon that is longer than this, against its first length, belongs to a fault
ANGLE = np.radians(60)     # between a fault and the layer, until the trace of the fault is known


def markers(run, i):
    with h5py.File(run.files[i]) as f:
        return f["markerset.id"][:], f["markerset.coord"][:], f["markerset.time"][:]


class Horizons:
    """Displacements (us, uh) of the pre-growth layer in frame i on a grid of (s0, h0)."""

    def __init__(self, run, i, reach=190):
        f = run.frame(i)
        id0, c0, _ = markers(run, 0)
        id1, c1, _ = markers(run, i)
        _, a, b = np.intersect1d(id0, id1, return_indices=True)
        s0, h0 = c0[a, 0] - run.xc, c0[a, 1] + run.H
        s, h = run.to_plate(c1[b, 0], c1[b, 1], f.tilt)
        near = abs(s0) < reach + 10
        self.s = np.arange(-reach, reach + STEP, STEP)
        self.h = np.arange(STEP, run.H - 0.4, STEP)
        gs, gh = np.meshgrid(self.s, self.h)
        u = LinearNDInterpolator(np.c_[s0, h0][near], np.c_[s - s0, h - h0][near])(gs, gh)
        for k in range(2):      # the thin rim outside the markers takes the nearest row
            bad = np.isnan(u[..., k])
            for j in np.flatnonzero(bad.any(axis=1)):
                good = ~bad[j]
                u[j, bad[j], k] = np.interp(self.s[bad[j]], self.s[good], u[j, good, k]) if good.any() else 0
        self.set(run, f, *(gaussian_filter(u[..., k], SMOOTH) for k in range(2)))

    def set(self, run, f, us, uh):
        """Keep the displacements, and cut each horizon into pieces of one grid step.

        `jump` is what a piece has more than the rock around it, along the layer and normal to it (up). It is zero in
        rock that only turned or stretched evenly, and the slip of a fault is the sum of it across the fault.
        """
        self.run, self.f, self.t, self.us, self.uh = run, f, f.t, us, uh
        s = self.s + us
        self.xz = np.stack(run.from_plate(s, self.h[:, None] + uh, f.tilt), axis=-1)
        d, tilt = np.diff(self.xz, axis=1) / STEP, run.layer_tilt(0.5 * (s[:, 1:] + s[:, :-1]), f.tilt)
        piece = np.stack([d[..., 0] * np.cos(tilt) - d[..., 1] * np.sin(tilt),
                          d[..., 0] * np.sin(tilt) + d[..., 1] * np.cos(tilt)])
        rock = np.where(np.hypot(*piece) < ROCK, piece, np.nan)
        wide = np.pad(rock, ((0, 0), (0, 0), (REACH, REACH)), constant_values=np.nan)
        wide = np.lib.stride_tricks.sliding_window_view(wide, 2 * REACH + 1, axis=2)
        enough = np.isfinite(wide[0]).sum(axis=-1) >= 4
        beside = np.zeros(piece.shape)
        beside[0] = 1.0         # where no rock is left between the faults: neither turned nor stretched
        beside[:, enough] = np.nanmedian(wide[:, enough], axis=-1)
        self.jump = piece - beside


def along_fault(jump, sign, angle):
    """The part of a jump that is slip of a normal fault at this angle to the layer; sign +1 dips to +s."""
    return jump[0] * np.cos(angle) - sign * jump[1] * np.sin(angle)


class Fault:
    """One fault: sign +1 dips to +s; h0, s0 of its trace, slip and angle to the layer at each level, from the top."""

    def __init__(self, hz, sign, rows):
        self.sign = sign
        self.h0, self.s0, *jump = np.array(rows).T
        j, i = np.round((self.h0 - hz.h[0]) / STEP).astype(int), np.round((self.s0 - hz.s[0]) / STEP).astype(int)
        s, h = (gaussian_filter(v, 2.0, mode="nearest") for v in (self.s0 + hz.us[j, i], self.h0 + hz.uh[j, i]))
        n = np.arange(len(s))
        a, b = np.maximum(n - 6, 0), np.minimum(n + 6, len(s) - 1)
        stretch = np.interp(s, hz.s, hz.run.stretch(hz.s, h.mean(), hz.f.tilt))
        self.angle = np.arctan2(h[a] - h[b], np.maximum(sign * (s[b] - s[a]) * stretch, 1e-6))
        self.slip = median_filter(np.maximum(0.0, along_fault(np.array(jump), sign, self.angle)), 5, mode="nearest")

    @property
    def dip(self):
        """Mean dip (deg) of the trace in the undeformed layer."""
        if len(self.h0) < 4:
            return np.nan
        return np.degrees(np.arctan(1 / abs(np.polyfit(self.h0, self.s0, 1)[0])))


def jumps(hz, j, sign, floor):
    """Faults that cut the level j: (s0, jump along the layer, jump normal to it) of each."""
    g = np.maximum(0, along_fault(hz.jump[:, j], sign, ANGLE))
    top, _ = find_peaks(g, height=floor, prominence=0.4 * floor, distance=5)
    out = []
    for p in top:
        a = b = p       # the band of the fault: down to 5 % of the peak or to the next rise
        while a > 0 and g[a - 1] > 0.05 * g[p] and g[a - 1] <= g[a] * 1.02:
            a -= 1
        while b < len(g) - 1 and g[b + 1] > 0.05 * g[p] and g[b + 1] <= g[b] * 1.02:
            b += 1
        along, up = hz.jump[:, j, a:b + 1].sum(axis=1) * STEP
        if along > 0:       # a normal fault opens the layer, a block that only turned does not
            out.append((hz.s[p] + 0.5 * STEP, along, up))
    return out


def find_faults(hz, floor=0.1, min_slip=0.5, dip_range=(38, 89), gap=6):
    """Faults that cut at least 15 % of the layer: jumps of the horizons, linked downward along the dip.

    The slip must change little from level to level. So a trace does not go on along another fault where two cross.
    """
    H, faults = hz.run.H, []
    slip = lambda p: along_fault(p[1:], sign, ANGLE)
    for sign in (1, -1):
        levels = [[p for p in jumps(hz, j, sign, floor) if slip(p) >= min_slip] for j in range(len(hz.h))]
        used = [np.zeros(len(l), bool) for l in levels]
        for top in range(len(hz.h) - 1, -1, -1):
            for q in range(len(levels[top])):
                if used[top][q]:
                    continue
                rows, s, last, slope = [], levels[top][q][0], top, sign / np.tan(np.radians(63))
                for j in range(top, -1, -1):
                    d = (last - j) * STEP
                    if d > gap:
                        break
                    guess, best, miss = s + slope * d, None, 2.5 + 0.5 * d
                    before = np.median([slip(r[1:]) for r in rows[-7:]]) if len(rows) >= 5 else None
                    for k, p in enumerate(levels[j]):
                        if before and not before / 1.8 - 1 <= slip(p) <= 1.8 * before + 1:
                            continue
                        if not used[j][k] and abs(p[0] - guess) <= miss:
                            best, miss = k, abs(p[0] - guess)
                    if best is not None:
                        used[j][best] = True
                        p = levels[j][best]
                        rows.append((hz.h[j], *p))
                        s, last = p[0], j
                        if len(rows) >= 8:      # the local slope of the trace steers the search
                            r = np.array(rows[-12:])
                            slope = -np.polyfit(r[:, 0], r[:, 1], 1)[0] * sign
                            slope = sign * np.clip(slope, *(1 / np.tan(np.radians(v)) for v in dip_range[::-1]))
                if rows and rows[0][0] - rows[-1][0] >= 0.15 * H:
                    faults.append(Fault(hz, sign, rows))
    return sorted(faults, key=lambda f: f.s0[0] - f.sign * (H - f.h0[0]) / np.tan(np.radians(63)))


def follow(hz, faults, near=4.0, floor=0.04):
    """Slip of known faults (traces in material coordinates) in another frame: one array per fault, 0 where not cut."""
    cache, out = {}, []
    for f in faults:
        slip = np.zeros(len(f.h0))
        for n, (h0, s0) in enumerate(zip(f.h0, f.s0)):
            j = int(round((h0 - hz.h[0]) / STEP))
            if (j, f.sign) not in cache:
                cache[j, f.sign] = jumps(hz, j, f.sign, floor)
            hits = [p for p in cache[j, f.sign] if abs(p[0] - s0) <= near]
            if hits:
                slip[n] = max(0.0, along_fault(min(hits, key=lambda p: abs(p[0] - s0))[1:], f.sign, f.angle[n]))
        out.append(median_filter(slip, 5, mode="nearest"))
    return out


def place(hz, fault):
    """x, z of the trace of a fault in the folded layer."""
    j = np.round((fault.h0 - hz.h[0]) / STEP).astype(int)
    i = np.round((fault.s0 - hz.s[0]) / STEP).astype(int)
    return hz.run.from_plate(fault.s0 + hz.us[j, i], fault.h0 + hz.uh[j, i], hz.f.tilt)


def local_dips(hz, fault, half=6):
    """Dip (deg from the horizontal) along the trace in the folded layer, over +-half levels."""
    x, z = (gaussian_filter(v, 2.0, mode="nearest") for v in place(hz, fault))
    half = min(half, (len(x) - 1) // 2)
    d = np.full(len(x), np.nan)
    for n in range(len(x)):
        a, b = max(0, n - half), min(len(x) - 1, n + half)
        if b - a >= half:
            d[n] = np.degrees(np.arctan2(abs(z[a] - z[b]), abs(x[b] - x[a])))
    return d


def growth_profile(hz, fault, tops, away=5.0, half=3.0):
    """Tops of the growth layers (deposited by the times `tops`) where a fault cuts them: rows (s, h, slip)."""
    run, f = hz.run, hz.f
    s, h = run.to_plate(f.mx, f.mz, f.tilt)
    young = np.where(f.mmat == run.sediment, f.mtime, 0.0)
    top = f.side(32)
    ss, hs = run.to_plate(f.x[top], f.z[top], f.tilt)
    i = np.argmin(abs(hz.s - fault.s0[0]))
    s_top, h_top = fault.s0[0] + hz.us[-1, i], fault.h0[0] + hz.uh[-1, i]      # the fault at the pre-growth top
    angle = np.radians(np.nanmean(local_dips(hz, fault)[:15])) - fault.sign * run.layer_tilt(s_top, f.tilt)
    rows = []
    for t in tops:
        sk = s_top
        for _ in range(3):      # the horizon and the place where the fault cuts it, by turns
            level = []
            for side in (-1, 1):      # footwall, hanging wall
                at = sk + side * fault.sign * away
                m = abs(s - at) < half
                old, new, surface = h[m & (young <= t)], h[m & (young > t)], np.interp(at, ss, hs)
                a = np.sort(old)[-2:].mean() if len(old) > 1 else np.nan
                b = np.sort(new)[:2].mean() if len(new) > 1 else surface
                level.append(min(surface, 0.5 * (a + b)))
            mean = np.mean(level)
            sk = s_top - fault.sign / np.tan(angle) * (mean - h_top) / run.stretch(s_top, mean, f.tilt)
        rows.append((sk, mean, max(0.0, level[0] - level[1]) / np.sin(angle)))
    return np.array(rows)
