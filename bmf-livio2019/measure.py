"""Measure a run as the paper does, print it beside the sandbox and write measure.json: measure.py run.cfg ..."""
import json
import sys

import numpy as np
from scipy.ndimage import gaussian_filter, uniform_filter1d
from scipy.spatial import cKDTree

import paper
from bmf import Run
from faults import Horizons, find_faults, follow, growth_profile, local_dips, place

GAUGE = 197.0      # m: the length over which the paper measures Sn, from the slope of its Fig. 5
VISIBLE = 1.0      # m of slip (1 mm in the sandbox) that counts as a cut horizon
CLEAR = 0.02       # slip of a clear fault, as a part of the layer thickness
STEEP = 30, 40     # deg against the layer: a step in the top of the pre-growth layer is a fault, a sharp fault


def stretch(H, neutral, depth, tilt):
    """The paper's Sn at a depth below the top of the pre-growth layer, from the bend (rad) of both limbs together."""
    return 1 + 2 * tilt * (H + neutral - depth) / GAUGE


def section(H):
    """The experiment with this layer thickness."""
    return min(paper.THICKNESS, key=lambda name: abs(paper.THICKNESS[name] - H))


def crossing(t, y, level):
    """First time that y(t) passes level, linear between frames; nan if never."""
    k = np.flatnonzero(y >= level)
    if not len(k):
        return np.nan
    k = k[0]
    return t[0] if k == 0 else t[k - 1] + (level - y[k - 1]) / (y[k] - y[k - 1]) * (t[k] - t[k - 1])


def graben_area(hz):
    """Area between the initial level over the bent base and the top of the pre-growth layer (Fig. 14)."""
    run = hz.run
    s, h = hz.s + hz.us[-1], hz.h[-1] + hz.uh[-1]
    k = run.per_tilt[np.digitize(abs(s), run.s0[1:])] * hz.f.tilt
    hi, lo = hz.h[-1] + run.depth, h + run.depth
    return float(np.sum(((hi - lo) + k * (hi ** 2 - lo ** 2) / 2) * np.gradient(s)))


def corners(line, tolerance=1.0):
    """The points of a line that a person would trace (Ramer-Douglas-Peucker)."""
    keep, parts = {0, len(line) - 1}, [(0, len(line) - 1)]
    while parts:
        a, b = parts.pop()
        if b - a > 1:
            d, q = line[b] - line[a], line[a + 1:b] - line[a]
            away = abs(d[0] * q[:, 1] - d[1] * q[:, 0]) / np.hypot(*d)
            if away.max() > tolerance:
                k = a + 1 + int(away.argmax())
                keep.add(k)
                parts += [(a, k), (k, b)]
    return line[sorted(keep)]


def on_steps(top, base, length):
    """Share of the stretch (length) on steep steps in the top of the pre-growth layer, for each limit in STEEP."""
    d, x = np.diff(top, axis=0), 0.5 * (top[1:, 0] + top[:-1, 0])
    slope = np.arctan2(np.interp(x + 30, *base.T) - np.interp(x - 30, *base.T), 60.0)       # of the layer
    along, up = d[:, 0] * np.cos(slope) + d[:, 1] * np.sin(slope), d[:, 1] * np.cos(slope) - d[:, 0] * np.sin(slope)
    angle = np.degrees(np.arctan2(abs(up), abs(along)))
    return [float(abs(along[angle > limit]).sum() / length) for limit in STEEP]


def sandbox_steps(name, neutral):
    """The same for the photo of an experiment, from the lines traced on it."""
    lines, H = paper.SECTION[name], paper.THICKNESS[name]
    top, base = np.array(lines["top and base of the growth strata"][1]), np.array(sorted(lines["base"][0]))
    return on_steps(top, base, np.radians(paper.BEND[name]) * (H + neutral))


def valleys(s, thickness):
    """Growth strata in the left valley, at the crest and in the right valley: the most, the least and the most."""
    s, t = np.array(s), uniform_filter1d(np.array(thickness, float), 5)
    return t[s < -15].max(), t[abs(s) <= 15].min(), t[s > 15].max()


def fill_starts(run):
    """Times (yr) at which the growth layers start.

    With option 104 sediment comes all the time. A layer there ends when the same layer of option 103 is full, so that
    the layers of both can be compared.
    """
    c = run.cfg["control"]
    option = c.getint("surface_process_option", fallback=0)
    if option not in (103, 104):
        return np.array([])
    start = np.array([float(v) for v in c["bending_fill_time_in_yr"].strip("[]").split(",")])
    return start if option == 103 else np.r_[0, start[:-1] + c.getfloat("bending_fill_duration_in_yr")]


def layer_tops(run, t):
    """Times (yr) at which the growth layers that start before t are full."""
    start = fill_starts(run)
    if run.cfg["control"].getint("surface_process_option", fallback=0) == 104:
        return start[1:][start[1:] < t].tolist()
    return [s + run.cfg["control"].getfloat("bending_fill_duration_in_yr", fallback=0) for s in start if s < t]


def growth_thickness(run, f, reach=190, pixel=0.25):
    """Thickness of each growth layer normal to the base: s along the plate, and one row per layer."""
    s, h = np.arange(-reach, reach + 1.0), np.arange(pixel / 2, 1.1 * run.H, pixel)
    S, h2 = np.meshgrid(s, h)
    x, z = run.from_plate(S, h2, f.tilt)
    top = f.side(32)
    inside = z <= np.interp(x, f.x[top], f.z[top])
    k = cKDTree(np.c_[f.mx, f.mz]).query(np.c_[x[inside], z[inside]])[1]
    start = fill_starts(run)
    layer = np.full(S.shape, -1)
    layer[inside] = np.where(f.mmat[k] == run.sediment, np.searchsorted(start, f.mtime[k] + 1e-6) - 1, -1)
    return s, np.array([(layer == n).sum(axis=0) * pixel for n in range(len(start))])


def smooth(v):
    return gaussian_filter(np.asarray(v, float), 2.0, mode="nearest")


def profiles(run, hz, faults):
    """Slip, dip and place of each fault along its trace, from the surface of the growth strata down."""
    tops, out = layer_tops(run, hz.t), []
    for f in faults:
        x, z = place(hz, f)
        # The part in the growth layers: the slip of their tops, and how far each is from the surface along the fault
        down, slip, d0 = [], [], 0.0
        if tops and run.H - f.h0[0] < 6:
            g = growth_profile(hz, f, tops)[::-1]
            gx, gz = run.from_plate(g[:, 0], g[:, 1], hz.f.tilt)
            path = np.hypot(np.diff(np.r_[gx, x[0]]), np.diff(np.r_[gz, z[0]])).cumsum()
            down, slip, d0 = np.r_[0, path[:-1]].tolist(), g[:, 2].tolist(), path[-1]
        path = d0 + np.r_[0, np.hypot(np.diff(smooth(x)), np.diff(smooth(z))).cumsum()]
        out.append(dict(sign=int(f.sign), s0=f.s0.tolist(), h0=f.h0.tolist(), slip=f.slip.tolist(), x=x.tolist(),
                        z=z.tolist(), dip=local_dips(hz, f).tolist(), down=path.tolist(), growth_down=down,
                        growth_slip=slip))
    return out


def stage(run, hz):
    """What a section shows: slip and dip of the clear faults, stretch on steep steps, graben area, growth strata."""
    faults = [f for f in find_faults(hz) if f.slip.max() >= CLEAR * run.H]
    base = np.stack(run.from_plate(hz.s, 0.0, hz.f.tilt), axis=1)
    out = dict(t=hz.t, faults=profiles(run, hz, faults), area=graben_area(hz) / (run.H ** 2 * hz.f.tilt),
               steps=on_steps(corners(hz.xz[-1]), base, 2 * hz.f.tilt * (run.H + run.depth)))
    s, layers = growth_thickness(run, hz.f)
    out.update(growth_s=s.tolist(), growth=layers.tolist())
    return out


def measure(cfg):
    run = Run(cfg)
    last = len(run) - 1
    end = Horizons(run, last)
    faults = find_faults(end)
    times, areas, slips = [], [], [[] for _ in faults]
    for i in range(1, last + 1):
        hz = end if i == last else Horizons(run, i)
        times.append(hz.t)
        areas.append(graben_area(hz))
        for n, s in enumerate(follow(hz, faults)):
            slips[n].append(s)
    times = np.array(times)
    found = profiles(run, end, faults)
    for f, s in zip(found, slips):
        s = np.array(s)                                 # time by level
        f["onset"] = [float(crossing(times, s[:, n], VISIBLE)) for n in range(len(f["h0"]))]
    bend = np.degrees(2 * run.rate * times)
    photo = 1 + int(abs(bend - paper.BEND[section(run.H)]).argmin())
    out = dict(cfg=cfg, H=run.H, neutral=run.depth, rate=run.rate, t=end.t, interlimb=end.f.interlimb,
               times=times.tolist(), areas=areas, faults=found, end=stage(run, end),
               photo=stage(run, end if photo == last else Horizons(run, photo)))
    json.dump(out, open(run.dir + "/measure.json", "w"))
    return out


def clear_faults(m):
    """The faults with a slip of at least CLEAR, the largest first."""
    return sorted((f for f in m["faults"] if max(f["slip"]) >= CLEAR * m["H"]), key=lambda f: -max(f["slip"]))


def stretch_when_cut(m, faults, depth):
    """Sn at a depth when each of these faults cuts it."""
    out = []
    for f in faults:
        q, on = m["H"] - np.array(f["h0"]), np.array(f["onset"])
        k = abs(q - max(depth, 2)).argmin()
        if abs(q[k] - max(depth, 2)) < 3 and np.isfinite(on[k]):
            out.append(stretch(m["H"], m["neutral"], q[k], m["rate"] * on[k]))
    return out


def report(m):
    H, name = m["H"], section(m["H"])
    print(f"{m['cfg']}: t {m['t']:.2f}, interlimb angle {m['interlimb']:.1f} deg, {len(m['faults'])} faults")
    print("  dips to  s0 at top   depths (m)  mean dip   max slip (m) at depth")
    for f in m["faults"]:
        d, slip = H - np.array(f["h0"]), np.array(f["slip"])
        print(f"  {'right' if f['sign'] > 0 else 'left ':5s} {f['s0'][0]:9.0f} {d[0]:9.0f}-{d[-1]:3.0f} "
              f"{np.nanmean(f['dip']):9.0f} {slip.max():12.1f} {d[slip.argmax()]:9.0f}")
    sandbox = sorted((max(p[0] for p in v) for v in paper.SLIP[name].values()), reverse=True)
    main = clear_faults(m)[:len(sandbox)]         # as many as the paper measures
    both = m["photo"], m["end"]
    slips = [sorted((max(f["slip"]) for f in v["faults"]), reverse=True) for v in both]
    layers = [np.array(v["growth"]) for v in both]
    four = lambda values: " ".join(f"{x:.1f}" for x in values[:4])
    three = lambda s, thickness: " ".join(f"{x:.0f}" for x in valleys(s, thickness))
    grid = np.arange(-80, 81)
    steps = both[0]["steps"], both[1]["steps"], sandbox_steps(name, m["neutral"])
    dips = [np.nanmean([np.nanmean(f["dip"]) for f in v["faults"]]) for v in both]
    rows = [("time (yr)", *(f"{v['t']:.2f}" for v in both), ""),
            ("largest slips (m; mm)", *(four(v) for v in slips), four(sandbox)),
            *((f"stretch on steps over {limit} deg", *(f"{100 * v[n]:.0f} %" for v in steps))
              for n, limit in enumerate(STEEP)),
            ("mean dip (deg)", *(f"{v:.0f}" for v in dips), f"{paper.DIP:.0f} (10B)"),
            ("graben area / (H^2 bend/2)", *(f"{v['area']:.2f}" for v in both),
             f"{paper.AREA[0] + paper.AREA[1] / 44:.2f} (10B)"),
            ("growth strata left, crest, right", *(three(v["growth_s"], t.sum(axis=0)) for v, t in zip(both, layers)),
             three(grid, np.interp(grid, *np.array(paper.GROWTH[name]).T))),
            ("one growth layer, thickest", *(f"{v.max():.0f}" for v in layers), "10-12 (10B)")]
    for depth, sn, sd in paper.CUT[name]:
        v = stretch_when_cut(m, main, depth)
        bend = lambda x: np.degrees((x - 1) * GAUGE / (H + m["neutral"] - depth))
        rows.append((f"Sn when cut at depth {depth:g} ({len(main)} faults)", "",
                     f"{np.mean(v):.3f} +- {np.std(v):.3f}" if v else "-", f"{sn:.3f} +- {sd:.3f}"))
        rows.append(("  bend of the fold then (deg)", "", f"{bend(np.mean(v)):.1f}" if v else "-", f"{bend(sn):.1f}"))
    print(f"  {'':38s}{'bent like the photo':22s}{'at the end':22s}sandbox {name}")
    for row in rows:
        print(f"  {row[0]:38s}{row[1]:22s}{row[2]:22s}{row[3]}")


if __name__ == "__main__":
    for cfg in sys.argv[1:]:
        report(measure(cfg))
