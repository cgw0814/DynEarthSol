"""Which DynEarthSol C++ changed since port/ last followed it?

  des_changes.py [NEW]        NEW: a commit or branch, default upstream/master

gpu/DES_VERSION names the DynEarthSol commit that port/ follows. This lists the commits from there
to NEW that touch the C++ of the time step, and the C++ functions they change. A function marked
"port/..." has a Python copy that must change with it; then check it with check.py, and write the
new commit into DES_VERSION. A function marked "-" is not converted (other options, remeshing,
output, 3D ...): look whether the change matters for a model the GPU runs.

Run it in the repository, after  git fetch upstream.
"""
import pathlib
import re
import subprocess
import sys

# the C++ of the time step, of the numbers it uses, and of what gpu_bridge.hpp sends and reads
FILES = ["dynearthsol.cxx", "fields.cxx", "geometry.cxx", "bc.cxx", "rheology.cxx", "matprops.cxx",
         "matprops.hpp", "output.cxx", "output.hpp", "parameters.hpp", "constants.hpp", "utils.hpp",
         "array2d.hpp", "input.cxx", "phasechanges.cxx"]
# C++ functions whose Python copy has another name or is in another place
ELSEWHERE = {"elasto_plastic": "port/rheology.py plastic_return", "elasto_plastic2d": "port/rheology.py plastic_return",
             "weakening_means": "port/matprops.py weakened", "strength_here": "port/matprops.py weakened, cohesion",
             "strength_piece": "port/rheology.py plastic_return", "piece_strength": "port/rheology.py plastic_return",
             "refresh_elem_cache": "port/variables.py load (NumPy)", "compute_surface_dh": "port/bc.py surface_processes",
             "fill": "gpu_bridge.hpp", "advance": "gpu_bridge.hpp", "main": "port/dynearthsol.py step",
             "isostasy_adjustment": "port/dynearthsol.py isostasy_round", "update_mesh": "port/dynearthsol.py update_mesh",
             "update_element_volumes": "port/geometry.py compute_volume",
             "save_surface_element_volumes": "port/bc.py correct_surface_element",
             "restore_top_volumes": "port/bc.py correct_surface_element",
             "temperature_step": "port/fields.py update_temperature"}
FUNC = re.compile(r"(?:static |inline |template\s*<[^>]*>\s*)*[\w:<>*&,\s]+?[\s*&](?:\w+::)?(~?\w+)\s*\([^;]*$")

here = pathlib.Path(__file__).resolve().parent
repo = here.parent


def git(*args):
    return subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True, check=True).stdout


def ported():
    names = dict(ELSEWHERE)
    for p in sorted((here / "port").glob("*.py")):
        for name in re.findall(r"^    def (\w+)\(", p.read_text(), re.M):
            names.setdefault(name, "port/" + p.name)
    return names


def functions(text):
    """For each line (1-based), the C++ function it is in, or '' outside functions."""
    owner, current = [""], ""
    for line in text.splitlines():
        if line and not line[0].isspace() and not line.startswith(("#", "//", "/*", "*", "}")):
            m = FUNC.match(line)
            if m and m.group(1) not in ("if", "for", "while", "switch", "return"):
                current = m.group(1)
            elif line.startswith(("struct ", "class ", "namespace ")):
                current = ""
        owner.append(current)
    return owner


def changed_lines(old, new, f):
    """Line numbers in the new file that the diff changes (a deletion counts at its place)."""
    lines = set()
    for m in re.finditer(r"^@@ -\d+(?:,\d+)? \+(\d+)(?:,(\d+))? @@", git("diff", "-U0", old, new, "--", f), re.M):
        start, count = int(m.group(1)), int(m.group(2) or 1)
        lines.update(range(start, start + max(count, 1)))
    return lines


def main():
    new = sys.argv[1] if len(sys.argv) > 1 else "upstream/master"
    old = (here / "DES_VERSION").read_text().split()[0]
    log = git("log", "--no-merges", "--format=%h %ad %s", "--date=short", f"{old}..{new}", "--", *FILES)
    print(f"port/ follows DynEarthSol {old}. Commits to {new} that touch the time-step C++:")
    print(log or "  none\n")
    if not log:
        return
    have = ported()
    for f in FILES:
        lines = changed_lines(old, new, f)
        if not lines:
            continue
        owner = functions(git("show", f"{new}:{f}"))
        count = {}
        for n in lines:
            name = owner[n] if n < len(owner) else ""
            count[name] = count.get(name, 0) + 1
        print(f"{f}")
        for name, n in sorted(count.items(), key=lambda x: (x[0] not in have, x[0])):
            where = have.get(name, "-") if name else "(outside functions)"
            print(f"  {name or '':32s} {n:5d} lines  {where}")
    print("\nPort the functions marked port/..., run check.py, then put the new commit into gpu/DES_VERSION.")


if __name__ == "__main__":
    main()
