# Notes on the tests

What was tested, what came out and what is still open. The numbers of every run are in `all-tests.md`, the settings of the
final models in `parameters.md` and `boundary-conditions.md`.

**Question:** can DynEarthSol reproduce the bending-moment faults in the sandbox of Livio et al. (2019), with clear fault
offsets and well-developed growth strata?

**Answer:** 11B, the thin layer, fits well. 10B, the thick layer, has the right structure, but its faults slip about 50 %
too far. The key is the weakening: how much strength a fault loses, and after how much slip.

## The chosen rock

A fault loses only cohesion, from 120 to 4.8 kPa over 1.25 m of slip. Friction stays at the 37° of the paper. The same
rock is used for 10B and 11B.

Three rocks ran for both experiments on the fine mesh (1.5 m):

| What a fault loses | Weak after | Runs | 10B, largest slips (m) | 10B, cut at a bend of | 11B, largest slips (m) | 11B, cut at a bend of |
|---|---|---|---|---|---|---|
| **cohesion only (chosen)** | 1.25 m | `runs/10B`, `runs/11B` | 21.4, 14.3, 12.6, 9.2 | 6.4° | 8.0, 6.8, 5.2, 5.0 | 12.5° |
| cohesion and friction (to 30.5°) | 1.25 m | `10B_120_D1.25`, `11B_120_D1.25` | 20.3, 17.3, 10.5, 8.2 | 4.4° | 5.4, 4.8, 4.5, 4.2 | 15.1° |
| cohesion and friction (to 30.5°) | 2.4 m | `10B_120_D2.4`, `11B_120_D2.4` | 13.7, 13.3, 9.9, 6.8 | 11.0° | 3.9, 2.6, 1.7, 1.7 | 27.7° |
| Sandbox (mm) | | | 13.3, 10.9, 7.2, 5.8 | 9.3° | 6.2, 6.2, 4.3, 1.4 | 13.2° |

One rock for both is a compromise: 10B fits better with the slow loss, 11B with the fast one.

## What each group of tests showed

| Tested | Runs to compare | Result |
|---|---|---|
| Very weak rock, 4.8 to 0.48 kPa | `hinge`, `arc`, `coarse` | the layers bend and the faults are not clear: no stretch on steep steps |
| The strength of the paper, 48 to 4.8 kPa | `coh2`, `paper_11B` | the rock between the faults gets as weak as the faults, so the stretch spreads out: 16 % on steep steps in 10B, none in 11B |
| Rock like `examples/core-complex` | `cc` | clear faults (54 %), but the slip gathers on three faults and goes too far: 19.8 m |
| Rock like `examples/sedimentary_basin` | `sb`, `sb_nt` | most of the slip on one fault: 17.5 and 17.6 m |
| Friction after the weakening, 48 kPa | `f10`, `f20` | the lower the friction, the farther the faults slip: 21.8 m at 10°, 14.5 m at 20° |
| Cohesion at the start, weak after 1.25 m | `k70_15`, `10B_90_D1.25_coarse`, `k120_15` | the higher, the clearer the faults: 0, 32 and 66 % on steep steps for 70, 90 and 120 kPa |
| Slip until a fault is weak, 11B | `11B_120_D0.6`, `D1.25`, `D1.75`, `D2.4` | the slower the loss, the later the faults: cut at 9°, 15°, 19° and 28° |
| Limit on the tensile strength | `cc_t` with `cc`; `k120_T60_fine` with `k120_fine` | a fixed limit does not drop as a crack opens, so the faults come later (24° against 11°, 16° against 11°) |
| Dilation of 37° | `k70_21_d37` | the graben area falls to 0.65 of the prediction: ruled out |
| Plate without hinge zones | `f20_on5_arc` with `f20_on5` | the faults change (46 % against 0 % on steep steps); the photo of 10B shows hinge zones, so they stay |
| Mesh | `runs/quick` with `runs/10B` | the same rock gives a largest slip of 14.1 m at 2.5 m and 21.4 m at 1.5 m |
| Restart | `k120_restart` | bit for bit the same as the run without a stop |

## Names of the runs

| Part of the name | Meaning |
|---|---|
| `10B_120_D1.25` | experiment, cohesion at the start (kPa), slip until a fault is weak (m) |
| `phi37` | friction stays at 37° |
| `coarse`, `fine` | mesh of 2.5 m, mesh of 1.5 m; the run `coarse` itself has 8 m |
| `f20`, `r20` | friction angle after the weakening |
| `on5`, `e5` | plastic strain at which the weakening starts (0.05) and ends (0.5) |
| `k120_15` | cohesion 120 kPa, weakening ends at a plastic strain of 0.15 |
| `T60`, `nt` | tension limit of 60 kPa, no tension limit |
| `d37` | dilation angle |
| `arc`, `hinge` | plate without and with hinge zones |
| `cc`, `sb` | rock like `core-complex`, like `sedimentary_basin` |

`all-tests.md` lists the exact settings of each run.

## How sure the numbers are

- **Scatter:** the largest slip changes by about a third between similar runs. One run is one sample.
- **Base plate:** the base of the final 10B run follows the exact plate to 0.005 mm (`check_base.py`).
- **3D:** the plate and both ways to fill the surface (options 103 and 104) were tested in 3D with one small model each:
  40 m wide, a mesh of 14 m, up to a bend of 22°. The base follows the plate to 0.001 mm, and option 104 keeps the surface
  on its level. The mesh is too coarse to show faults.
- **Fault finder:** with known faults, the slips come out 4–12 % too small, and up to 25 % where faults are close or cross
  (`check_faults.py`). All complete runs in `all-tests.md` were measured with the same version.
- **Width of a fault:** about three elements, 4.5 m on the fine mesh, so the faults are blurrier than in the sandbox.
- **Weakening and mesh:** a slip of 1 m makes a plastic strain of 0.30 / mesh size, so `pls1` = 0.30 × slip / mesh size.

## What does not fit

- The faults of 10B slip about 50 % too far, and they cut the surface at a bend of 6.4° instead of 9.3°.
- The faults dip 54–57° instead of 66°. In 10B they reach under the crest, which sinks: 14 m of growth strata there
  against 9 mm in the sandbox.
- The steps are less steep: 15 % (10B) and 0 % (11B) of the stretch is on steps over 40°; in the sandbox 44 and 23 %.
- The graben area of 10B is 12 % larger than the prediction; in the sandbox it is 2 % larger.

## Ideas not tested yet

1. A tensile strength that drops as a crack opens. It needs new C++ code. It may give steeper faults and a higher crest.
2. A finer mesh: about 2 hours for 10B with 1.0 m and six threads (an estimate).
3. The bending plate on the GPU; it runs on the CPU only.
4. The model in 3D.

## Sources

- Livio, Kettermann, Reicherter and Urai (2019), *Geomorphology* 326, 152–166: the sandbox.
- [doi:10.5880/fidgeo.2025.024](https://doi.org/10.5880/fidgeo.2025.024): the friction of quartz sand after slip, 30.5°, used
  in the comparison runs.
- `code-changes.patch`: the C++ changes that the models need (`bc.bending_*` and `surface_process_option = 103` and
  `104`), for a DynEarthSol without them. In git they are the commits "feat: bend the base plate and fill the surface above
  it" and "feat: fill the surface above a bending plate in every step".
