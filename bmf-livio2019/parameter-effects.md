# What each parameter does

Each picture shows models that differ in **one parameter only**; all their other settings are the same (this was checked with
the model files). Left: the layers with the faults that slipped more than 1 m. Right: plastic strain, which shows where the rock has broken.

The numbers belong to the stage in the picture. *Steep steps* is the stretch on steps over 30°, which says how clear the
faults are. *Cut at* is the bend of the fold when the main faults cut the surface.

| Sandbox | Largest slip | Steep steps | Cut at |
|---|---|---|---|
| 10B | 13.3 mm | 53 % | 9.3° |
| 11B | 6.2 mm | 23 % | 13.2° |

**Be careful with small differences:** the largest slip can change by about a third between similar runs.

## 1. Slip until a fault is weak, thin layer (`pls1`)

The faster a fault gets weak, the earlier the faults cut the surface. The sandbox has 13.2°. This is the clearest effect of all.

The same in all of them: mesh 1.5 m, cohesion 120 kPa, friction of a weak fault 30.5°. Bend in the picture: 39°.

![1. Slip until a fault is weak, thin layer (pls1)](figures/effects/slip-11B.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Weak after a slip of 0.6 m | `test/11B_120_D0.6` | 8.5 | 25 % | 9.2° | 1.24 |
| 1.25 m | `test/11B_120_D1.25` | 5.4 | 0 % | 15.1° | 1.25 |
| 1.75 m | `test/11B_120_D1.75` | 7.0 | 0 % | 19.3° | 1.25 |
| 2.4 m | `test/11B_120_D2.4` | 3.9 | 0 % | 27.7° | 1.25 |

## 2. Slip until a fault is weak, thick layer (`pls1`)

The slower the loss, the less clear the faults and, on the whole, the smaller the largest slip.

The same in all of them: mesh 2.5 m, cohesion 120 kPa, friction of a weak fault 30.5°. Bend in the picture: 35°.

![2. Slip until a fault is weak, thick layer (pls1)](figures/effects/slip-10B.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Weak after a slip of 1.25 m | `test/k120_15` | 20.3 | 66 % | 7.1° | 1.12 |
| 1.75 m | `test/10B_120_D1.75_coarse` | 19.2 | 44 % | 6.2° | 1.13 |
| 2.4 m | `test/10B_120_D2.4_coarse` | 12.1 | 23 % | 8.0° | 1.13 |
| 2.9 m | `test/k120_35` | 13.3 | 16 % | 11.9° | 1.13 |

## 3. Cohesion of the intact rock (`cohesion0`)

The higher the cohesion, the clearer the faults and the farther they slip.

The same in all of them: 10B, mesh 2.5 m, weak after 1.25 m, friction of a weak fault 30.5°. Bend in the picture: 35°.

![3. Cohesion of the intact rock (cohesion0)](figures/effects/cohesion.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Cohesion 70 kPa | `test/k70_15` | 13.6 | 0 % | 9.9° | 1.13 |
| 90 kPa | `test/10B_90_D1.25_coarse` | 16.0 | 19 % | 10.4° | 1.13 |
| 120 kPa | `test/k120_15` | 20.3 | 66 % | 7.1° | 1.12 |

## 4. Friction of a weak fault, thick layer, cohesion 48 kPa (`friction_angle1`)

A lower friction makes the faults slip farther and appear earlier.

The same in all of them: mesh 2.5 m, weak after 0.83 m. Bend in the picture: 35°.

![4. Friction of a weak fault, thick layer, cohesion 48 kPa (friction_angle1)](figures/effects/friction-10B.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Friction of a weak fault 10° | `test/f10` | 21.8 | 56 % | 5.1° | 1.11 |
| 20° | `test/f20` | 14.5 | 44 % | 7.5° | 1.10 |

## 5. Friction of a weak fault, thick layer, cohesion 120 kPa (`friction_angle1`)

Without friction loss the largest slip is smaller.

The same in all of them: mesh 2.5 m, weak after 1.25 m. Bend in the picture: 35°.

![5. Friction of a weak fault, thick layer, cohesion 120 kPa (friction_angle1)](figures/effects/friction-10B-strong.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Friction of a weak fault 30.5° | `test/k120_15` | 20.3 | 66 % | 7.1° | 1.12 |
| 37°, no loss | `test/10B_phi37_D1.25_coarse` | 13.7 | 58 % | 6.2° | 1.12 |

## 6. Friction of a weak fault, thin layer (`friction_angle1`)

Here it is the other way round: without friction loss the faults slip farther and are clearer. The thick layer shows the opposite, so part of this difference may be chance.

The same in all of them: mesh 1.5 m, cohesion 120 kPa, weak after 1.25 m. Bend in the picture: 39°.

![6. Friction of a weak fault, thin layer (friction_angle1)](figures/effects/friction-11B.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Friction of a weak fault 30.5° | `test/11B_120_D1.25` | 5.4 | 0 % | 15.1° | 1.25 |
| 37°, no loss (final model) | `runs/11B` | 8.0 | 24 % | 12.5° | 1.24 |

## 7. Limit on the tensile strength (`max_tension`)

With a fixed limit the faults cut the surface later.

The same in all of them: 10B, mesh 1.5 m, cohesion 120 kPa, weak after 2.4 m. Bend in the picture: 36°.

![7. Limit on the tensile strength (max_tension)](figures/effects/tension.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Tensile strength limited to 60 kPa | `test/k120_T60_fine` | 13.9 | 48 % | 15.8° | 1.03 |
| No limit | `test/k120_fine` | 13.7 | 51 % | 11.0° | 1.12 |

## 8. Dilation: how much the rock opens as it slips (`dilation_angle0`)

More dilation makes fewer and smaller faults, and the graben shrinks. The runs with dilation stopped early, so all four are shown at a bend of 13°, before the first growth strata.

The same in all of them: 10B, mesh 2.5 m, cohesion 48 kPa. Bend in the picture: 13°.

![8. Dilation: how much the rock opens as it slips (dilation_angle0)](figures/effects/dilation.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Dilation 0° | `test/f20` | 6.4 | 0 % | 7.5° | 1.04 |
| 10° | `test/f20_d10` | 4.8 | 0 % | run stopped early | 0.91 |
| 20° | `test/f20_d20` | 4.8 | 0 % | run stopped early | 0.77 |
| 37° | `test/f20_d37` | 4.1 | 0 % | run stopped early | 0.57 |

## 9. When the weakening starts (`pls0` and `pls1`)

If a fault must slip first before it weakens, the faults come later and are not clear.

The same in all of them: 10B, mesh 2.5 m, cohesion 48 kPa, friction of a weak fault 20°. Bend in the picture: 35°.

![9. When the weakening starts (pls0 and pls1)](figures/effects/onset.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Weakening starts at once | `test/f20` | 14.5 | 44 % | 7.5° | 1.10 |
| Weakening starts after a slip of 0.42 m | `test/f20_on5` | 13.9 | 0 % | 12.9° | 1.06 |

## 10. Hinge zones of the plate (`bending_edge_width`)

The pattern of the faults changes. The photo of 10B shows hinge zones, so the final models keep them.

The same in all of them: 10B, mesh 2.5 m, cohesion 48 kPa, friction of a weak fault 20°. Bend in the picture: 35°.

![10. Hinge zones of the plate (bending_edge_width)](figures/effects/hinge.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Plate with two hinge zones | `test/f20_on5` | 13.9 | 0 % | 12.9° | 1.06 |
| Plate that bends evenly | `test/f20_on5_arc` | 16.5 | 46 % | 10.9° | 1.06 |

## 11. Size of the elements (`resolution`)

`pls1` changes with the mesh, so that a fault is weak after the same slip. The largest slip still differs by half, so do not trust one number of one run.

The same in all of them: 10B, final rock. Bend in the picture: 36°.

![11. Size of the elements (resolution)](figures/effects/mesh.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Mesh 2.5 m | `runs/quick` | 14.1 | 57 % | 6.2° | 1.12 |
| Mesh 1.5 m (final model) | `runs/10B` | 21.4 | 30 % | 6.4° | 1.12 |

## 12. Thickness of the layer (`zlength`)

In the thick layer the faults come earlier and slip farther, and the crest sinks.

The same in all of them: mesh 1.5 m, final rock. Bend in the picture: 36°.

![12. Thickness of the layer (zlength)](figures/effects/thickness.png)

| | Run | Largest slip (m) | Steep steps | Cut at | Graben area ratio |
|---|---|---|---|---|---|
| Layer of 100 m (final 10B) | `runs/10B` | 21.4 | 30 % | 6.4° | 1.12 |
| Layer of 50 m (final 11B) | `runs/11B` | 7.6 | 25 % | 12.5° | 1.24 |
