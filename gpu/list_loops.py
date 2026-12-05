"""List the parallel loops of DynEarthSol and the functions they are in, converted or not.

  list_loops.py DES_FOLDER [file.cxx ...]

A function counts as converted if port/ has a function of the same name. It may cover only the
options that run.py accepts: apply_damping, for example, has only damping_option 1. Without
file names it shows the five files of the time step.
"""
import pathlib
import re
import sys

STEP_FILES = ["fields.cxx", "geometry.cxx", "bc.cxx", "rheology.cxx", "matprops.cxx"]
# functions that exist under another name or in another place
ELSEWHERE = {"refresh_elem_cache": "in NumPy, Variables.load", "surface_processes": "port/bc.py; markers: left to the C++ step",
             "compute_surface_dh": "port/bc.py, surface_processes", "worst_elem_quality": "left to the C++ step",
             "calculate_residual_force": "left to the C++ step"}

des = pathlib.Path(sys.argv[1])
here = pathlib.Path(__file__).parent
ported = {}
for p in sorted((here / "port").glob("*.py")):
    for name in re.findall(r"^    def (\w+)\(", p.read_text(), re.M):
        ported.setdefault(name, p.name)
counts = [0, 0]
for name in sys.argv[2:] or STEP_FILES:
    print(name)
    func, loops = "?", {}
    for i, line in enumerate((des / name).read_text(errors="replace").splitlines(), 1):
        m = re.match(r"(?:static |inline )*[\w:<>*&]+ (?:\w+::)?(\w+)\s*\(", line)
        if m:
            func = m.group(1)
        if re.match(r"\s*#pragma acc parallel loop", line):
            loops.setdefault(func, []).append(i)
    for f, lines in loops.items():
        where = ELSEWHERE.get(f) or (f"port/{ported[f]}" if f in ported else "")
        counts[0] += 1
        counts[1] += bool(where)
        print(f"  {f:28s} {len(lines)} loop(s), line {', '.join(map(str, lines)):24s} {where or '-'}")
print(f"{counts[1]} of {counts[0]} functions are covered. '-' means not converted. Those belong to options that run.py"
      "\nrefuses, or to remeshing, which the C++ does.")
