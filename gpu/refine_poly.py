"""Make a finer copy of a .poly mesh file: refine_poly.py in.poly out.poly FACTOR

In a .poly model the triangle size comes from the last number of each region line (the largest
area, in m2), not from mesh.resolution. FACTOR 4 makes triangles 4 times smaller in length, so
about 16 times more of them. Regions without a limit (-1) stay without a limit.

Divide mesh.resolution in the .cfg by the same FACTOR: remeshing uses it.
"""
import sys

src, dst, factor = sys.argv[1], sys.argv[2], float(sys.argv[3])
lines = open(src).read().splitlines()
blocks = []                         # numbers of the lines that hold data
for i, line in enumerate(lines):
    if line.split("#")[0].strip():
        blocks.append(i)
words = lambda i: lines[i].split("#")[0].split()
at = 0
at += 1 + int(words(blocks[at])[0])     # nodes
at += 1 + int(words(blocks[at])[0])     # segments
at += 1 + int(words(blocks[at])[0])     # holes
for i in blocks[at + 1:at + 1 + int(words(blocks[at])[0])]:
    w = words(i)
    if float(w[-1]) > 0:
        w[-1] = f"{float(w[-1]) / factor**2:g}"
        lines[i] = "  " + " ".join(w)
    print(lines[i])
open(dst, "w").write("\n".join(lines) + "\n")
