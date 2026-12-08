"""Strict check: do the Python kernels give the same numbers as the C++?

  check.py model.cfg --des ~/des_gpu_build/dynearthsol2d [--at 1000] [--steps 1,10,100]

DynEarthSol runs the model and saves its state at step --at and some steps later. The Python
kernels start from the first state, run the same steps in 64-bit on the CPU, and are compared
with the later ones. Errors are relative to how much each field changed. A correct kernel
gives very small errors: about 1e-8 for most fields, and 1e-7 for dvol, which DynEarthSol itself
does not have more exactly. A mistake of only 0.1% in one equation gave 4e-4 in the stress.

  --isostasy    check the isostasy adjustment before the first step instead
  --arch cpu --real f32      the 32-bit rounding error on its own
  --arch metal --real f32    the 32-bit rounding error of the GPU

It starts with precision_selftest, which stops if the compiler loses what the split storage of
port/variables.py keeps. Run it on every new GPU, macOS or Quadrants.
"""
import argparse
import os
import pathlib
import subprocess
import sys
import tempfile

import numpy as np
import quadrants as qd

sys.dont_write_bytecode = True
import cfg
from port.dynearthsol import DynEarthSol
from port.state import AVERAGES, RESULT, read_state


def precision_selftest(real):
    """Can the compiler keep what name_h + name_l (port/variables.py) stores? 1 mm added 10,000 times
    (a rebase interval) must stay 10 m, and (h_b - h_a) + (l_b - l_a) for nodes 0.1 mm apart at
    400 km must stay 0.1 mm. In IEEE arithmetic (h_b + l_b) - (h_a + l_a) is 0 there; if it is not,
    the compiler regroups additions (Metal does, whatever fast_math is). Returns (failure, note)."""
    out = qd.field(real, 3)

    @qd.kernel
    def run(h_a: real, h_b: real, l_a: real, l_b: real, step: real, n: qd.i32):
        for _ in range(1):                              # one thread: the additions in order
            acc = l_a
            for k in range(n):
                acc += step
            out[0] = acc
            out[1] = (h_b - h_a) + (l_b - l_a)          # as in BC.push and geometry.py
            out[2] = (h_b + l_b) - (h_a + l_a)

    run(4.0e5, 4.0e5, 0.0, 1.0e-4, 1.0e-3, 10000)
    kept, distance, regrouped = out.to_numpy()
    failure = note = None
    if abs(kept - 10.0) > 1e-3 * 10.0:
        failure = f"1 mm added 10,000 times gave {kept:.6g} m, not 10 m"
    elif abs(distance - 1.0e-4) > 1e-6 * 1.0e-4 + 1e-12:
        failure = f"two nodes 0.1 mm apart at 400 km came out {distance:.6g} m apart"
    if real == qd.f32 and regrouped != 0.0:
        note = "this compiler regroups additions (fast math), so compare with --arch cpu --real f32"
    return failure, note


def snapshots(des, model, at, steps, isostasy, options):
    """Run DynEarthSol and return its states at `at` and at + each of steps."""
    model = pathlib.Path(model).resolve()
    text = cfg.absolute_paths(model.read_text(), model.parent)
    fixed = [("sim.modelname", "check"), ("sim.max_steps", 1 if isostasy else at + max(steps) + 1),
             ("sim.output_step_interval", 10**9), ("mesh.quality_check_step_interval", 10**8)]
    for k, v in fixed + [o.split("=", 1) for o in options]:
        text = cfg.put(text, *k.strip().split("."), v)
    tags = [("iso" if isostasy else "") + str(at + n) for n in [0] + steps]
    with tempfile.TemporaryDirectory() as d:
        pathlib.Path(d, "check.cfg").write_text(text)
        env = dict(os.environ, DES_GPU_SNAP="s:" + ",".join(tags), OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "6"))
        r = subprocess.run([os.path.abspath(os.path.expanduser(des)), "check.cfg"], cwd=d, env=env, stdin=subprocess.DEVNULL,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        out = []
        for t in tags:
            p = pathlib.Path(d, f"s.{t}.state")
            if not p.exists():
                sys.exit(f"DynEarthSol did not reach step {t}. Its last lines:\n" + "\n".join(r.stdout.splitlines()[-8:]))
            with open(p, "rb") as f:
                out.append(read_state(f))
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model")
    ap.add_argument("--des", required=True, help="dynearthsol2d, built by build_mac.sh")
    ap.add_argument("--at", type=int, default=1000, help="step to start from")
    ap.add_argument("--steps", default="1,10,100")
    ap.add_argument("--isostasy", action="store_true")
    ap.add_argument("--arch", default="cpu", choices=["cpu", "metal"])
    ap.add_argument("--real", default="f64", choices=["f64", "f32"])
    ap.add_argument("--set", action="append", default=[], metavar="section.key=value", help="change an option of the model")
    a = ap.parse_args()
    steps = [int(x) for x in a.steps.split(",")]
    start, *ends = snapshots(a.des, a.model, a.at, steps, a.isostasy, a.set)
    m = DynEarthSol(start, a.arch, a.real)
    failed, note = precision_selftest(m.R)
    if failed:
        sys.exit(f"precision self-test on {a.arch} {a.real} failed: {failed}")
    print(f"precision self-test on {a.arch} {a.real}: passed" + (f"; {note}" if note else ""))
    print(f"{start['nelem']} triangles, {m.nmat} rock types, {a.arch} {a.real}, from "
          f"{'isostasy round' if a.isostasy else 'step'} {a.at}. Error relative to the change of each field:")
    avg = m.averaged and not a.isostasy                 # also compare the averaged fields (port/output.py)
    print(f"{'steps':>6s}" + "".join(f"{k:>13s}" for k in RESULT) + f"{'dt':>11s}  yielding"
          + ("".join(f"{k:>13s}" for k in AVERAGES) + f"{'avg_time0':>11s}" if avg else ""))
    done = 0
    for n, end in zip(steps, ends):
        (m.isostasy_adjustment if a.isostasy else m.run)(n - done)
        done = n
        r = m.result()
        row = ""
        for k in RESULT:
            base = np.linalg.norm(end[k] if k in ("vel", "dvol") else end[k] - start[k])
            err = np.linalg.norm(r[k] - end[k])
            row += f"{err / base:13.1e}" if base > 0 else f"{'same' if err == 0 else 'WRONG':>13s}"
        row += f"{abs(m.dt[None] / end['dt'] - 1):11.1e}  {m.nyield[None]:8d}"
        if avg:
            if not r["avg_on"] or len(end["avg_stress"]) != len(r["avg_stress"]):
                row += "  no averaging window on " + ("the GPU" if not r["avg_on"] else "the CPU")
            else:
                for k in AVERAGES:
                    ref = {"avg_coord0": "coord", "avg_strain0": "strain"}.get(k)
                    base = np.linalg.norm(end[k] - start[ref] if ref else end[k])
                    err = np.linalg.norm(r[k] - end[k])
                    row += f"{err / base:13.1e}" if base > 0 else f"{'same' if err == 0 else 'WRONG':>13s}"
                row += f"{abs(r['avg_time0'] - end['avg_time0']) / (end['time'] - start['time']):11.1e}"
        print(f"{n:6d}{row}")
    if m.nfail[None]:
        print(f"{m.nfail[None]} plastic returns failed")
