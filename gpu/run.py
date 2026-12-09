"""Run a DynEarthSol model with the time steps on the Apple GPU.

  run.py model.cfg --des ~/des_gpu_build/dynearthsol2d [--set section.key=value ...]

Use the .cfg file as it is. DynEarthSol (C++, CPU) makes the mesh and the rocks, checks the
mesh, remeshes and writes the output files in the current folder, as always. The time steps
in between run in the Python kernels on the GPU.

Tips: set mesh.quality_check_step_interval to 1000 or more, because the state goes back to the
CPU at each check. If a setting is not supported, the run stops at once and says which.
"""
import argparse
import os
import pathlib
import signal
import subprocess
import sys
import tempfile
import time

import numpy as np

sys.dont_write_bytecode = True
import cfg
from port.dynearthsol import DynEarthSol
from port.state import read_state, write_result


def ask_phase_changes(fin, fout, nmat, step, t, coord, T, stress):
    """The request of gpu_bridge.hpp's answer_phase_changes: returns rows (element, counts...)."""
    fout.write(np.array([-1, step, t, 0], np.float64).tobytes())
    for a in (coord, T, stress):
        fout.write(memoryview(np.ascontiguousarray(a, np.float64)).cast("B"))
    fout.flush()
    n = int(np.frombuffer(fin.read(4), np.int32)[0])
    if n == 0:
        return np.zeros((0, 1 + nmat), np.int32)
    return np.frombuffer(fin.read(4 * n * (1 + nmat)), np.int32).reshape(n, 1 + nmat)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model")
    ap.add_argument("--des", required=True, help="dynearthsol2d, built by build_mac.sh")
    ap.add_argument("--arch", default="metal", choices=["metal", "cpu"])
    ap.add_argument("--real", default="f32", choices=["f32", "f64"], help="f64 only works with --arch cpu")
    ap.add_argument("--set", action="append", default=[], metavar="section.key=value", help="change an option of the model")
    a = ap.parse_args()
    model = pathlib.Path(a.model).resolve()
    if a.set:
        text = cfg.absolute_paths(model.read_text(), model.parent)
        for o in a.set:
            name, value = o.split("=", 1)
            text = cfg.put(text, *name.strip().split("."), value)
        tmp = tempfile.TemporaryDirectory()
        model = pathlib.Path(tmp.name, model.name)
        model.write_text(text)

    from_des, des_out = os.pipe()
    des_in, to_des = os.pipe()
    env = dict(os.environ, DES_GPU_FDS=f"{des_out},{des_in}", OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "6"))
    env.setdefault("KMP_BLOCKTIME", "1")                    # let the CPU threads sleep while the GPU works
    des = subprocess.Popen([os.path.abspath(os.path.expanduser(a.des)), str(model)], env=env,
                           stdin=subprocess.DEVNULL, pass_fds=(des_out, des_in))
    os.close(des_out)
    os.close(des_in)
    signal.signal(signal.SIGPIPE, signal.SIG_DFL)
    m, steps, trips, gpu, link = None, 0, 0, 0.0, 0.0
    with os.fdopen(from_des, "rb", 1 << 20) as fin, os.fdopen(to_des, "wb", 1 << 20) as fout:
        while True:
            s = read_state(fin)                             # waits while DynEarthSol works
            if s is None:
                break
            t0 = time.perf_counter()
            if m is None or not m.fits(s):
                m = DynEarthSol(s, a.arch, a.real)          # also after a remesh to a much larger mesh
            else:
                m.load(s)
            m.phase_hook = lambda step, t, coord, T, stress, nmat=m.nmat: ask_phase_changes(
                fin, fout, nmat, step, t, coord, T, stress)
            t1 = time.perf_counter()
            if "isostasy" in s:
                n = int(s["nsteps"])
                m.isostasy_adjustment(n)
            else:
                n = m.run(int(s["nsteps"]), s["t_stop"])
            if m.nfail[None]:
                sys.exit(f"{m.nfail[None]} plastic returns failed before step {m.steps}")
            t2 = time.perf_counter()
            write_result(fout, m.result(), n, m.time(), m.dt[None])
            steps, trips = steps + n, trips + 1
            gpu, link = gpu + t2 - t1, link + (t1 - t0) + (time.perf_counter() - t2)
    code = des.wait()
    if steps:
        print(f"GPU: {steps} steps in {gpu:.1f} s ({gpu / steps * 1e3:.3f} ms each, with compiling), "
              f"{trips} trips, {link:.1f} s to copy data and set up")
    sys.exit(code)


if __name__ == "__main__":
    main()
