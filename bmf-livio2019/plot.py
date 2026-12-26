"""Figures of runs.

plot.py evolution out.png run.cfg [t ...]          sections of one run at some times (yr)
plot.py at out.png t run.cfg "label" run.cfg ...   sections of several runs at one time
plot.py compare out.png run.cfg                    the run beside the paper's numbers, after measure.py
plot.py movie out.gif run.cfg                      sections of every frame of one run, with OMP_NUM_THREADS processes
plot.py model out.png run.cfg                      the model setup: start, boundary conditions, bend and strength
plot.py path out.png run.cfg ...                   parameters and results of runs, one step each, after measure.py
plot.py setup out.png run.cfg                      how the base plate drives the model
plot.py beside out.png [t] run.cfg "label" ...     each run, at time t or at its end, below the traced sandbox section
"""
import io
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
from matplotlib.patheffects import withStroke
from PIL import Image
from scipy.spatial import cKDTree

import paper
from bmf import Run
from faults import Horizons, find_faults, place
from measure import (GAUGE, clear_faults, fill_starts, sandbox_steps, section as experiment, smooth, stretch,
                     stretch_when_cut)

INK, SOFT, GRID = "#191919", "#666666", "#e7e7e7"
LAYERS = ["#cfd3cb", "#3f8f50"]          # pre-growth, as in the sandbox: grey and green
GROWTH = ["#7a3b2e", "#f0e2d0"]          # growth layers by turns: brown and white
plt.rcParams.update({"font.family": ["Helvetica Neue", "Arial", "DejaVu Sans"],
                     "font.size": 9, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT,
                     "ytick.color": SOFT, "axes.edgecolor": "#c2c2c2", "axes.linewidth": 0.8})


def strata(ax, run, f, window, pixel=0.4):
    """Paint the section like the photo: each pixel takes the layer of the nearest marker."""
    x0, x1, z0, z1 = window
    X, Z = np.meshgrid(np.arange(x0, x1, pixel), np.arange(z0, z1, pixel))
    s, h = run.to_plate(X, Z, f.tilt)
    top = f.side(32)
    inside = (h >= 0) & (Z <= np.interp(X, f.x[top], f.z[top]))
    near = (f.mx > x0 - 5) & (f.mx < x1 + 5)
    k = cKDTree(np.c_[f.mx, f.mz][near]).query(np.c_[X[inside], Z[inside]])[1]
    mat, time = f.mmat[near], f.mtime[near]
    color = np.array([to_rgb(c) for c in LAYERS])[np.minimum(mat, 1)]
    young = mat == run.sediment
    if young.any():
        layer = np.searchsorted(fill_starts(run), time[young] + 1e-6) - 1
        color[young] = np.array([to_rgb(c) for c in GROWTH])[layer % 2]
    img = np.ones(X.shape + (3,))
    img[inside] = color[k]
    ax.imshow(img, extent=(x0, x1, z0, z1), origin="lower", interpolation="nearest")
    ax.plot(f.x[top], f.z[top], color=INK, lw=0.7)
    base = f.side(16)
    ax.plot(f.x[base], f.z[base], color=INK, lw=1.6)


def sandbox(ax, name, x0=300):
    """The final section of an experiment, drawn from the lines traced on its photo; 1 mm there is 1 m here."""
    lines = {k: [np.array(v) + [x0, 0] for v in polys] for k, polys in paper.SECTION[name].items()}
    base, (top, bottom) = lines["base"][0], lines["top and base of the growth strata"]
    ax.fill(*np.r_[base, top[::-1]].T, color=LAYERS[0], lw=0)
    ax.fill(*np.r_[bottom, top[::-1]].T, color="#b07a69", lw=0)
    for v in lines["green layers"]:
        ax.plot(*v.T, color=LAYERS[1], lw=3, solid_capstyle="butt")
    for v in lines["faults"]:
        ax.plot(*v.T, color=INK, lw=0.9)
    ax.plot(*top.T, color=INK, lw=0.7)
    ax.plot(*base.T, color=INK, lw=1.6)


def frame_at(run, t):
    times = [run.frame(i).t for i in range(len(run))]
    return int(np.argmin(abs(np.array(times) - t)))


def section(row, run, i, label, vmax):
    """One frame: strata with faults on row[0], plastic strain on row[1]; returns the latter's color map."""
    f = run.frame(i)
    window = (150, 450, -run.H - 32, 6)
    strata(row[0], run, f, window)
    if i > 0:
        hz = Horizons(run, i)
        for flt in find_faults(hz):
            if flt.slip.max() >= 1:
                row[0].plot(*place(hz, flt), color=INK, lw=0.9)
    m = row[1].tripcolor(f.x, f.z, f.conn, f.pls, cmap="turbo", vmin=0, vmax=vmax, rasterized=True)
    row[0].set_title(label or f"Interlimb angle {f.interlimb:.0f}°", loc="left", fontsize=10, color=INK)
    for ax in row:
        ax.set(xlim=window[:2], ylim=window[2:], aspect="equal")
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_ylabel("z (m)")
    return m


def sections(rows, out, vmax=2.0, dpi=130):
    """Strata with faults (left) and plastic strain (right), one row per (run, frame, label)."""
    n = len(rows)
    height = 0.018 * (rows[0][0].H + 38) + 0.37      # inches, of a row: the window of section() at the width of a panel
    fig, axes = plt.subplots(n, 2, figsize=(13, height * n + 0.5), constrained_layout=True, squeeze=False)
    for row, (run, i, label) in zip(axes, rows):
        m = section(row, run, i, label, vmax)
    axes[0, 1].set_title("Plastic strain", loc="left", fontsize=10, color=INK)
    for ax in axes[-1]:
        ax.set_xlabel("x (m)")
    fig.colorbar(m, ax=axes[:, 1], shrink=min(0.8, 1.3 / n), extend="max")
    fig.savefig(out, dpi=dpi)
    plt.close(fig)


def setup(cfg, out):
    """The base plate at the end of the folding, its parts, and what the program does with it."""
    run = Run(cfg)
    f = run.frame(len(run) - 1)
    a, H, edge = f.tilt, run.H, run.s0[1:]
    fig, ax = plt.subplots(figsize=(11, 5.6), constrained_layout=True)
    s = np.linspace(-190, 190, 761)
    top, base, neutral = (run.from_plate(s, h, a) for h in (H, 0.0, -run.depth))
    ax.fill(np.r_[top[0], base[0][::-1]], np.r_[top[1], base[1][::-1]], color="#eceee9", lw=0)
    ax.plot([110, 490, 490, 110, 110], [0, 0, -H, -H, 0], color="#a8a8a8", lw=1, dashes=(2, 2))
    ax.text(112, 3, "the layer before the folding", color=SOFT, fontsize=9)
    ax.plot(*top, color=INK, lw=1)
    parts = [(s >= -edge[0]) & (s <= edge[0]), (abs(s) >= edge[0]) & (abs(s) <= edge[1]), abs(s) >= edge[1]]
    for m, color, width in zip(parts, ("#6aaaf0", "#0f4fa8", "#7d7d7d"), (5, 5, 5)):
        for side in (s <= 0, s >= 0):
            ax.plot(base[0][m & side], base[1][m & side], color=color, lw=width, solid_capstyle="butt")
    ax.plot(*neutral, color=INK, lw=1, dashes=(6, 4))
    b = f.side(16)
    b = b[np.searchsorted(f.x[b], run.xc + np.r_[-150:-10:14, 10:151:14])]
    v = f.v[b] * 3.15576e7 / 4      # the way of a quarter of a year
    ax.quiver(f.x[b], f.z[b] - 3, v[:, 0], v[:, 1], angles="xy", scale_units="xy", scale=1, width=0.0022,
              color="#257de0")
    middle, share = 2 * edge[0], run.per_tilt[1] * (edge[1] - edge[0])
    note = dict(fontsize=9.5, color=INK, ha="center", arrowprops=dict(arrowstyle="-", color=SOFT, lw=0.8))
    ax.annotate(f"middle, {middle:.0f} m:\n{100 * (1 - share):.0f}% of the bend", (300, -H + 1), (300, -H + 28), **note)
    x, z = run.from_plate(0.5 * (edge[0] + edge[1]), 0.0, a)
    ax.annotate(f"hinge zone, {edge[1] - edge[0]:.0f} m:\n{50 * share:.0f}% on each side", (x, z + 1), (x + 12, z + 42),
                **note)
    x, z = run.from_plate(125.0, 0.0, a)
    ax.annotate(f"rigid limb, turns\n{np.degrees(run.rate):.0f}° per model year", (x, z + 1), (x + 8, z + 38), **note)
    x, z = run.from_plate(-20.0, -run.depth, a)
    ax.annotate(f"neutral line, {run.depth:.0f} m below the base: keeps its length;\neverything above it is stretched",
                (x, z), (300, -H - 42), **note)
    x, z = run.from_plate(-62.0, H, a)
    ax.annotate(f"growth strata fill the surface up to this level,\n{H:.0f} m above the bent base", (x, z), (175, 24),
                **note)
    x, z = run.from_plate(-128.0, 0.0, a)
    ax.text(x - 14, z - 40, "arrows: velocity given\nto the base nodes", color="#1b62b5", fontsize=9.5, ha="center")
    ax.set(xlim=(105, 495), ylim=(-H - 90, 42), aspect="equal", xlabel="x (m)", ylabel="z (m)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(out, dpi=130)


def model(cfg, out):
    """The model setup: the start, the boundary conditions with the velocities of the run, the bend and the strength."""
    run = Run(cfg)
    H, L, c, end = run.H, run.L, run.cfg, run.frame(len(run) - 1)
    value = lambda key, part="mat": float(c[part][key].strip("[] ").split(",")[0])
    name = experiment(H)
    low = end.z.min()
    fig, axes = plt.subplot_mosaic("AA;BB;CD", figsize=(12, 8.8 + 3.2 * H / 100), constrained_layout=True,
                                   height_ratios=[H + 95, 85 - low, 235])
    note = dict(fontsize=9.5, color=INK, ha="center", va="center")
    line = dict(arrowstyle="-", color=SOFT, lw=0.8)
    blue, held = "#1b62b5", "#257de0"

    ax = axes["A"]
    ax.set_title(f"a  Start: a flat layer, {L:.0f} m long and {H:.0f} m thick", loc="left")
    strata(ax, run, run.frame(0), (0, L, -H, 0.1))
    ax.vlines([0, L], -H, 0, color=INK, lw=1)
    half = run.W / 2
    parts = ((0, run.xc - half, "#7d7d7d", "rigid limb"), (run.xc - half, run.xc + half, held, "flexible part"),
             (run.xc + half, L, "#7d7d7d", "rigid limb"))
    for a, b, color, text in parts:
        ax.plot([a, b], [-H - run.depth] * 2, color=color, lw=5, solid_capstyle="butt")
        ax.text((a + b) / 2, -H - 26, f"{text}, {b - a:.0f} m", **note)
    a, b = (L * float(v) for v in c["mesh"]["refined_zonex"].strip("[]").split(","))
    ax.annotate("", (a, 13), (b, 13), arrowprops=dict(arrowstyle="<->", color=SOFT, lw=0.8))
    ax.text((a + b) / 2, 25, f"fine mesh, {value('resolution', 'mesh'):g} m", **note)
    ax.set(xlim=(-105, L + 105), ylim=(-H - 45, 38))

    ax = axes["B"]
    ax.set_title(f"b  Boundary conditions, at the end of the folding (interlimb angle {end.interlimb:.0f}°)", loc="left")
    strata(ax, run, end, (-30, L + 30, low, 0.3))
    ax.plot([0, L, L, 0, 0], [0, 0, -H, -H, 0], color="#a8a8a8", lw=1, dashes=(2, 2))
    top, base = end.side(32), end.side(16)
    edge = np.r_[top, end.side(2)[::-1], base[::-1], end.side(1)]
    ax.images[0].set_clip_path(Polygon(np.c_[end.x[edge], end.z[edge]], transform=ax.transData))
    ax.plot(end.x[top], end.z[top], color="#d9822b", lw=2.5)
    ax.plot(end.x[base], end.z[base], color=blue, lw=2.5)
    nodes = [base[np.unique(np.searchsorted(end.x[base], np.linspace(20, L - 20, 21)))]]
    for bit in (1, 2):
        wall = end.side(bit)
        ax.plot(end.x[wall], end.z[wall], color=blue, lw=2.5)
        nodes.append(wall[np.unique(np.searchsorted(end.z[wall], np.linspace(end.z[wall][0], end.z[wall][-1], 4)))])
    nodes = np.concatenate(nodes)
    v = end.v[nodes] * 3.15576e7
    q = ax.quiver(end.x[nodes], end.z[nodes], v[:, 0], v[:, 1], angles="xy", scale_units="xy", scale=3.2, width=0.0018,
                  color=held, zorder=4)
    ax.quiverkey(q, 0.5, 0.05, 100, "100 m per model year", coordinates="axes", labelpos="E", color=held)
    ax.annotate("SURFACE: free, no load.\nGrowth strata fill it 7 times up to the level of an unbroken layer",
                (run.xc, 0), (run.xc, 34), arrowprops=line, **note)
    for side, x in ((1, -62), (2, L + 62)):
        wall = end.side(side)
        middle = wall[len(wall) // 2]
        ax.annotate("SIDE WALL:\nvelocity given,\nturns rigidly\nwith the limb", (end.x[middle], end.z[middle]),
                    (x, end.z[wall].min() + 20), arrowprops=line, **note)
    ax.text(run.xc, -H - 62, "BASE: velocity given, moves exactly like the bending plate.\n"
            "The layer cannot slide on it or lift off it", **note)
    ax.text(5, -5, "layer before the folding", fontsize=8.5, color=SOFT, va="top")
    ax.set(xlim=(-105, L + 105), ylim=(low - 35, 50))
    for k in "AB":
        axes[k].set(aspect="equal", xlabel="x (m)", ylabel="z (m)")

    ax = axes["C"]
    ax.set_title("c  Bend of the fold and times of the growth strata", loc="left")
    rate, T = 2 * np.degrees(run.rate), value("max_time_in_yr", "sim")
    ax.plot([0, T], [0, rate * T], color=blue, lw=2)
    starts = fill_starts(run)
    ax.plot(starts, rate * starts, "o", ms=8, color=GROWTH[0], label="the surface is filled")
    ax.plot(paper.BEND[name] / rate, paper.BEND[name], "D", ms=8, mfc="white", mec=INK, label=f"bend of the photo of {name}")
    ax.set(xlabel="time (model year)", ylabel="bend, both limbs together (°)", xlim=(0, 1.04 * T),
           ylim=(0, 1.08 * rate * T))
    ax.legend(frameon=False, loc="upper left")

    ax = axes["D"]
    ax.set_title("d  Cohesion of a fault as it slips", loc="left")
    slip = value("pls1") * value("resolution", "mesh") / 0.30
    c0, c1 = value("cohesion0") / 1e3, value("cohesion1") / 1e3
    ax.plot([0, slip, 2.4 * slip], [c0, c1, c1], color=blue, lw=2)
    ax.text(0.12 * slip, 1.02 * c0, f"intact rock: {c0:g} kPa", fontsize=9.5, va="center")
    ax.text(1.7 * slip, c1 + 6, f"mature fault: {c1:g} kPa", fontsize=9.5, ha="center", va="bottom")
    ax.text(2.4 * slip, 0.72 * c0, f"friction angle {value('friction_angle0'):g}° throughout\n"
            f"density {value('rho0'):g} kg/m³\nK = {value('bulk_modulus') / 1e6:g} MPa, G = {value('shear_modulus') / 1e6:g} MPa", fontsize=9.5, ha="right",
            va="center")
    for text in ax.texts:
        text.set_bbox(dict(fc="white", ec="none", pad=1.5))
    ax.set(xlabel="slip on the fault (m)", ylabel="cohesion (kPa)", xlim=(0, 2.45 * slip), ylim=(0, 1.12 * c0))
    for ax in axes.values():
        ax.spines[["top", "right"]].set_visible(False)
    for k in "CD":
        axes[k].grid(color=GRID, lw=0.8)
        axes[k].set_axisbelow(True)
    fig.savefig(out, dpi=150)


def path(cfgs, out):
    """How the parameters and the results change from run to run, with the sandbox as a dashed line."""
    keys = ["cohesion of the intact rock (kPa)", "friction angle of a weak fault (°)", "slip until a fault is weak (m)",
            "largest slip (m)", "bend when the faults cut the surface (°)", "stretch on steps over 30° (%)"]
    rows, box, names = [], [], []
    for cfg in cfgs:
        run = Run(cfg)
        m, name = json.load(open(run.dir + "/measure.json")), experiment(run.H)
        value = lambda key: float(run.cfg["mat"][key].strip("[]"))
        slips = [max(p[0] for p in v) for v in paper.SLIP[name].values()]
        depth, sn, _ = paper.CUT[name][0]
        bend = lambda x: np.degrees((x - 1) * GAUGE / (run.H + run.depth - depth))
        rows.append([value("cohesion0") / 1e3, value("friction_angle1"),
                     value("pls1") * run.cfg["mesh"].getfloat("resolution") / 0.30,
                     max(max(f["slip"]) for f in m["photo"]["faults"]),
                     bend(np.mean(stretch_when_cut(m, clear_faults(m)[:len(slips)], depth))), 100 * m["photo"]["steps"][0]])
        box.append([np.nan] * 3 + [max(slips), bend(sn), 100 * sandbox_steps(name, run.depth)[0]])
        names.append(name)
    rows, box, n = np.array(rows), np.array(box), len(cfgs)
    fig, axes = plt.subplots(3, 2, figsize=(12, 8.4), constrained_layout=True, sharex=True)
    for k, (ax, key) in enumerate(zip(axes.T.flat, keys)):
        color = "#1b62b5" if k < 3 else GROWTH[0]
        for name in dict.fromkeys(names):
            i = np.array([j for j in range(n) if names[j] == name])
            ax.plot(i + 1, rows[i, k], "-o", color=color, lw=2, ms=7)
            if k >= 3:
                ax.hlines(box[i[0], k], i[0] + 0.6, i[-1] + 1.4, color=INK, lw=1.2, linestyles=(0, (4, 3)))
        for j in range(n):
            text = f"{rows[j, k]:.{2 if k == 2 else 0 if k == 5 else 1}f}"
            ax.annotate(text, (j + 1, rows[j, k]), (0, 9), textcoords="offset points", ha="center", zorder=5,
                        path_effects=[withStroke(linewidth=3, foreground="white")])
        first = names.index(names[-1])
        ax.axvspan(first + 0.5, n + 0.5, color="#f3f4f1", lw=0, zorder=0)
        ax.set_title(key, loc="left", fontsize=10.5, color=INK)
        ax.set(xlim=(0.5, n + 0.5), ylim=(0, 1.2 * np.nanmax(np.c_[rows[:, k], box[:, k]])), xticks=range(1, n + 1))
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel(f"step (shaded: {names[-1]}; before it: {names[0]})")
    axes[0, 1].legend(handles=[Line2D([], [], color=INK, lw=1.2, dashes=(4, 3), label="sandbox")], frameon=False,
                      loc="upper right", borderaxespad=0)
    fig.savefig(out, dpi=140)


def beside(runs, out, t=None):
    """The traced sandbox section and, below it, each run at time t or at its end, at the same scale."""
    name, window = ("10B", (115, 485, -165, 6)) if Run(runs[0][0]).H == 100 else ("11B", (195, 405, -95, 4))
    width, n = 8.4, len(runs) + 1
    height = 0.92 * width * (window[3] - window[2]) / (window[1] - window[0]) + 0.35
    fig, ax = plt.subplots(n, 1, figsize=(width, height * n + 0.3), constrained_layout=True)
    sandbox(ax[0], name)
    ax[0].set_title(f"Sandbox {name}, redrawn after Fig. 3 of Livio et al. (2019); 1 mm there is 1 m here", loc="left",
                    fontsize=10, color=INK)
    for a, (cfg, label) in zip(ax[1:], runs):
        run = Run(cfg)
        hz = Horizons(run, len(run) - 1 if t is None else frame_at(run, t))
        strata(a, run, hz.f, window, pixel=0.4 * run.H / 100)
        for f in find_faults(hz):
            if f.slip.max() >= 0.01 * run.H:
                a.plot(*place(hz, f), color=INK, lw=0.9)
        a.set_title(label, loc="left", fontsize=10, color=INK)
    for a in ax:
        a.set(xlim=window[:2], ylim=window[2:], aspect="equal", ylabel="z (m)")
        a.spines[["top", "right"]].set_visible(False)
    ax[-1].set_xlabel("x (m)")
    fig.savefig(out, dpi=130)


def picture(job):
    cfg, i = job
    png = io.BytesIO()
    sections([(Run(cfg), i, None)], png, dpi=100)
    return png.getvalue()


def movie(cfg, out):
    jobs = [(cfg, i) for i in range(len(Run(cfg)))]
    with ProcessPoolExecutor(int(os.environ.get("OMP_NUM_THREADS", 6))) as pool:
        frames = [Image.open(io.BytesIO(png)).convert("RGB") for png in pool.map(picture, jobs)]
    palette = frames[-1].quantize(255)      # one palette for all frames, so that the colors do not flicker
    frames = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    frames[0].save(out, save_all=True, append_images=frames[1:], duration=[140] * (len(frames) - 1) + [2500], loop=0)


def compare(cfg, out):
    """The run beside the numbers of the paper, in metres of the model (mm of the sandbox).

    Slips, dips and growth strata are those of the run when it is as bent as the photo that the paper measured.
    """
    m = json.load(open(Run(cfg).dir + "/measure.json"))
    H, MODEL, SAND = m["H"], "#257de0", "#f47230"
    name = "10B" if H == 100 else "11B"
    photo = m["photo"]
    main = clear_faults(m)[:len(paper.SLIP[name])]      # as many as the paper measures
    fig, axes = plt.subplots(2, 3, figsize=(13, 8.2), constrained_layout=True)
    ax = axes.ravel()

    for pts in paper.SLIP[name].values():
        ax[0].plot(*np.array(pts).T, color=SAND, lw=1.6)
    for f in photo["faults"]:
        if H - f["h0"][0] < 6:
            ax[0].plot(f["growth_slip"] + smooth(f["slip"]).tolist(), f["growth_down"] + f["down"], color=MODEL, lw=1.6)
    ax[0].set(xlabel="slip (m; mm in the sandbox)", ylabel="distance down the fault (m; mm)", ylim=(1.15 * H, 0),
              xlim=(0, None))
    ax[0].set_title("Slip along each fault", loc="left", fontsize=10, color=INK)

    d = np.array(paper.CUT[name])
    ax[1].errorbar(d[:, 1], d[:, 0], xerr=d[:, 2], color=SAND, fmt="o", ms=7, lw=1.6, capsize=3)
    depth = np.arange(2, 0.95 * H, 2.0)
    sn = np.full((len(main), len(depth)), np.nan)
    for row, f in zip(sn, main):
        q = H - np.array(f["h0"])
        for j, e in enumerate(depth):
            if abs(q - e).min() < 1.5:
                row[j] = stretch(H, m["neutral"], e, m["rate"] * f["onset"][abs(q - e).argmin()])
    for row in sn:
        ax[1].plot(row, depth, color=MODEL, lw=0.8, alpha=0.45)
    with np.errstate(all="ignore"):
        ok = np.isfinite(sn).sum(axis=0) >= 3
        ax[1].plot(np.nanmean(sn[:, ok], axis=0), depth[ok], color=MODEL, lw=2.4)
    ax[1].set(xlabel="stretch of the level when a fault cuts it, Sn", ylabel="depth in the pre-growth layer (m; mm)",
              ylim=(H, -2), xlim=(1, 1.3))
    ax[1].set_title("Strain at which the main faults cut each level", loc="left", fontsize=10, color=INK)

    for f in photo["faults"]:
        ax[2].plot(f["dip"], H - np.array(f["h0"]), color=MODEL, lw=1.2, alpha=0.7)
    ax[2].axvline(paper.DIP, color=SOFT, lw=1.5, dashes=(6, 4))
    ax[2].text(paper.DIP + 1, H * 0.985, f"sandbox 10B, mean {paper.DIP:.0f}°", color=SOFT, va="bottom", fontsize=8)
    ax[2].set(xlabel="dip in the folded section (°)", ylabel="depth in the pre-growth layer (m; mm)", ylim=(H, 0),
              xlim=(20, 95))
    ax[2].set_title("Fault dip", loc="left", fontsize=10, color=INK)

    bend = 2 * np.degrees(m["rate"] * np.array(m["times"]))
    predicted = np.degrees(2 * np.array(m["areas"]) / H ** 2)
    x = np.array([0, 46.0])
    ax[3].plot(x, paper.AREA[0] * x + paper.AREA[1], color=SAND, lw=1.6)
    if name != "10B":
        ax[3].text(45, paper.AREA[0] * 35 + paper.AREA[1], "sandbox 10B", color=SOFT, ha="right", va="top", fontsize=8)
    ax[3].plot(bend, predicted, color=MODEL, marker="o", ms=4, lw=1.6)
    ax[3].set(xlabel="bend of the fold, 180° − interlimb angle (°)", ylabel="bend from the graben area, 2A/H² (°)",
              xlim=(0, 46), ylim=(0, None))
    ax[3].set_title("Area balance of the graben", loc="left", fontsize=10, color=INK)

    layers, s, base = np.array(photo["growth"]), np.array(photo["growth_s"]), 0
    for n, t in enumerate(layers):
        ax[4].fill_between(s, base, base + t, color=GROWTH[n % 2], lw=0, step="mid")
        base = base + t
    ax[4].plot(s, base, color=MODEL, lw=1.6, drawstyle="steps-mid")
    ax[4].plot(*np.array(paper.GROWTH[name]).T, color=SAND, lw=1.8)
    ax[4].set(xlabel="distance from the crest along the layer (m; mm)", ylabel="thickness of the growth strata (m; mm)",
              xlim=(-175, 175), ylim=(0, 0.4 * H))
    ax[4].set_title("Growth strata, layer by layer", loc="left", fontsize=10, color=INK)
    ax[5].axis("off")

    for a in ax[:5]:
        a.grid(color=GRID, lw=0.8)
        a.set_axisbelow(True)
        a.spines[["top", "right"]].set_visible(False)
    fig.legend(handles=[Line2D([], [], color=SAND, lw=2.4, label="sandbox (Livio et al., 2019)"),
                        Line2D([], [], color=MODEL, lw=2.4, label="this model")],
               loc="center", bbox_to_anchor=(0.84, 0.27), frameon=False, fontsize=11)
    fig.savefig(out, dpi=130)


if __name__ == "__main__":
    kind, out, *rest = sys.argv[1:]
    if kind == "evolution":
        run, times = Run(rest[0]), [float(v) for v in rest[1:]] or [0.2, 0.33, 0.6, 0.8, 1.0]
        sections([(run, frame_at(run, t), None) for t in times], out)
    elif kind == "at":
        t, runs = float(rest[0]), rest[1:]
        rows = [(Run(c), label) for c, label in zip(runs[::2], runs[1::2])]
        sections([(run, frame_at(run, t), label) for run, label in rows], out)
    elif kind == "compare":
        compare(rest[0], out)
    elif kind == "movie":
        movie(rest[0], out)
    elif kind == "model":
        model(rest[0], out)
    elif kind == "path":
        path(rest, out)
    elif kind == "setup":
        setup(rest[0], out)
    elif kind == "beside":
        t = float(rest.pop(0)) if len(rest) % 2 else None
        beside(list(zip(rest[::2], rest[1::2])), out, t)
