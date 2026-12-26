# How the parameters changed until the good 11B model

Only the strength of the rock changed. The bending plate, the growth strata, the density and the stiffness are the same in
all these steps. Small changes of the mesh came on the way: its smallest elements in step 2 and the
width of its fine zone in step 4.

![Parameters and results of each step](figures/parameter-path.png)

Blue: what was changed. Brown: what came out, with the sandbox as a dashed line.

## In one table: from the strength of the paper to the final model

| Parameter | 11B with the strength of the paper (`test/paper_11B`) | Final 11B (`runs/11B`) | Why it changed |
|---|---|---|---|
| Cohesion of the intact rock, `cohesion0` | 48 kPa | **120 kPa** | the faults get clearer |
| Cohesion of a weak fault, `cohesion1` | 4.8 kPa | 4.8 kPa | – |
| Friction angle of the intact rock, `friction_angle0` | 37° | 37° | – |
| Friction angle of a weak fault, `friction_angle1` | 30.5° | **37°** | one assumption less, and a better fit |
| Slip until a fault is weak | 0.42 m | **1.25 m** | the faults come at the right time |
| the same as plastic strain, `pls1` | 0.0833 | **0.25** | |
| Limit on the tensile strength, `max_tension` | 2.39 kPa | **off** | the strength can drop as a crack opens |
| **Largest slips** (sandbox 6.2, 6.2, 4.3, 1.4) | 3.0, 2.5, 2.4, 2.0 m | **8.0, 6.8, 5.2, 5.0 m** | |
| **Bend when the faults cut the surface** (sandbox 13.2°) | 22.3° | **12.5°** | |
| **Stretch on steps over 30°** (sandbox 23 %) | 0 % | **24 %** | |

The paper gives the cohesion, the friction and the tensile strength. It does not give the weakening: the 30.5° is a
measured value for quartz sand, and the 0.42 m was a first guess.

## Step by step

Steps 1–7 used 10B, the thick layer. Steps 8–11 used 11B. **Bold** is what changed.

| Step | Run | Layer, mesh | Cohesion (kPa) | Friction | Weak after | Tension limit | What came out | What it told us |
|---|---|---|---|---|---|---|---|---|
| 1 | `hinge` | 10B, 2.5 m | 4.8 to 0.48 | 37° to 30° | 0.42 m | 2.39 kPa | no clear faults (0 %) | the rock is too weak: it bends instead of breaking |
| 2 | `coh2` | 10B, 2.5 m | **48 to 4.8** | 37° to 30° | 0.42 m | 2.39 kPa | slip 14.1 m, but only 16 % on steep steps | the faults are still not clear |
| 3 | `f20` | 10B, 2.5 m | 48 to 4.8 | **37° to 20°** | **0.83 m** | 2.39 kPa | 44 %, cut at 7.5° | more weakening makes clear faults, but they come too early |
| 4 | `r20` | 10B, 2.5 m | 48 to 4.8 | 37° to 20° | **2.35 m** | 2.39 kPa | 13 %, cut at 16.1° | a slower loss makes them too late |
| 5 | `r20_nt` | 10B, 2.5 m | 48 to 4.8 | 37° to 20° | 2.35 m | **off** | 13 %, cut at 14.9° | without the limit the faults come a little earlier |
| 6 | `k120_35` | 10B, 2.5 m | **120 to 4.8** | **37° to 30.5°** | **2.9 m** | off | slip 13.3 m, cut at 11.9° | a high cohesion works without a very low friction |
| 7 | `k120_fine` | 10B, **1.5 m** | 120 to 4.8 | 37° to 30.5° | **2.4 m** | off | 51 %, cut at 11.0° | good for 10B |
| 8 | `11B_120_D2.4` | **11B**, 1.5 m | 120 to 4.8 | 37° to 30.5° | 2.4 m | off | slip 3.9 m, cut at 27.7° | the same rock is far too slow for the thin layer |
| 9 | `11B_120_D0.6` | 11B, 1.5 m | 120 to 4.8 | 37° to 30.5° | **0.6 m** | off | 25 %, cut at 9.2° | clear faults, but too early |
| 10 | `11B_120_D1.25` | 11B, 1.5 m | 120 to 4.8 | 37° to 30.5° | **1.25 m** | off | slip 5.4 m, cut at 15.1°, but 0 % | nearly the right time, but the faults are not clear |
| **11** | **`runs/11B`** | 11B, 1.5 m | 120 to 4.8 | **37°, no loss** | 1.25 m | off | **slip 8.0 m, cut at 12.5°, 24 %** | **the good model** |

The percentages are the stretch on steps steeper than 30°; the sandbox has 53 % (10B) and 23 % (11B). "Cut at" is the bend
of the fold when the main faults cut the surface; the sandbox has 9.3° (10B) and 13.2° (11B).

## How the faults of 11B changed

![11B along the way](figures/11B-path.png)

## Beside the main path

- `11B_120_D1.75` (weak after 1.75 m, with friction loss) came too late, at 19.3°.
- Rocks like `core-complex` and `sedimentary_basin` ran between steps 2 and 3. They showed that the weakening is the key.
- Dilation, a tension limit of 60 kPa and cohesions of 70 and 90 kPa were tried and not used. See `test-notes.md`.

## How sure this is

- **Steps 8 to 9 and 10 are clear:** the slip until a fault is weak sets the time of the faults, in the same order in
  all four 11B runs with friction loss (0.6, 1.25, 1.75 and 2.4 m).
- **Step 10 to 11 is less sure.** It rests on one run of each, and similar runs differ by about a third in the largest slip.
  Part of the better fit may be chance.
- **It is not perfect:** the final 11B has no steps over 40°, the sandbox has 23 %.
