"""Read and write the state that gpu_bridge.hpp sends (on the CPU, in 64-bit)."""
import numpy as np

# what goes back to DynEarthSol, in this order
RESULT = ["coord", "vel", "temperature", "stress", "strain", "plstrain", "dvol", "dhacc", "edvacc_surf"]
# then, with averaged fields, the time and these
AVERAGES = ["avg_coord0", "avg_strain0", "avg_stress", "avg_dpls"]


def read_state(f):
    """Returns a dict of numbers and arrays, or None if DynEarthSol has closed the pipe."""
    if f.readline() != b"DESGPU 1\n":
        return None
    s, arrays = {}, []
    while (line := f.readline().split()) != [b"end"]:
        if not line:
            return None
        name = line[1].decode()
        if line[0] == b"p":
            s[name] = float(line[2])
        else:
            arrays.append((name, np.float64 if line[2] == b"d" else np.int32, int(line[3]), int(line[4])))
    for name, dtype, rows, cols in arrays:
        a = np.empty((rows, cols) if cols > 1 else rows, dtype)
        if a.size and f.readinto(memoryview(a).cast("B")) != a.nbytes:
            return None
        s[name] = a
    s["elemmarkers"] = s["elemmarkers"].reshape(-1, s["rho0"].size)
    s["nnode"], s["nelem"] = len(s["coord"]), len(s["connectivity"])
    return s


def write_result(f, r, steps, time, dt):
    f.write(np.array([steps, time, dt, len(r["coord"]) + len(r["stress"])], np.float64).tobytes())
    for k in RESULT:
        f.write(memoryview(np.ascontiguousarray(r[k], np.float64)).cast("B"))
    if "avg_on" in r:                                       # the averaging window, see port/output.py
        f.write(np.array([r["avg_time0"], float(r["avg_on"])], np.float64).tobytes())
        if r["avg_on"]:
            for k in AVERAGES:
                f.write(memoryview(np.ascontiguousarray(r[k], np.float64)).cast("B"))
    for a in r.get("phases", ()):                           # markers' materials, elemmarkers, dominant cells
        f.write(memoryview(np.ascontiguousarray(a, np.int32)).cast("B"))
    f.flush()
