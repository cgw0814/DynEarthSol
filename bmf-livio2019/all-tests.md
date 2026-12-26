# All test runs

Every run of the model, measured in the same way with `measure.py` when the fold is bent like the photo of the sandbox
(36° for 10B, 39° for 11B; the nearest saved frame). `runs/` holds the final models, `test/` the trials.

- The first row of each table is the sandbox, to compare with.
- **Weak after a slip of** is how far a fault slips before it has lost all the strength it can lose.
- **Stretch on steps** says how clear the faults are: the share of the stretch that sits on steep steps.
- The largest slip can differ by about a third between similar runs, so small differences between rows mean little.

## 10B, a layer of 100 m: 38 complete runs

| Run | Mesh (m) | Cohesion (kPa) | Friction | Weak after a slip of (m) | Other changes | Largest slips (m) | Stretch on steps over 30° / 40° | Bend when the main faults cut the surface | Mean dip | Graben area ratio | Growth strata left, crest, right (m) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Sandbox 10B** (mm) | | | | | | 13.3, 10.9, 7.2, 5.8 | 53 / 44 % | 9.3° | 66° | 1.02 | 25, 9, 15 |
| `runs/10B` | 1.5 | 120 to 4.8 | 37° | 1.25 | – | 21.4, 14.3, 12.6, 9.2 | 30 / 15 % | 6.4° | 54° | 1.12 | 14, 14, 29 |
| `runs/quick` | 2.5 | 120 to 4.8 | 37° | 1.25 | – | 14.1, 11.7, 10.1, 8.4 | 57 / 0 % | 6.2° | 57° | 1.12 | 21, 18, 21 |
| `test/10B_120_D1.25` | 1.5 | 120 to 4.8 | 37° to 30.5° | 1.25 | – | 20.3, 17.3, 10.5, 8.2 | 56 / 24 % | 4.4° | 55° | 1.12 | 17, 15, 26 |
| `test/10B_120_D2.4` | 1.5 | 120 to 4.8 | 37° to 30.5° | 2.38 | – | 13.7, 13.3, 9.9, 6.8 | 51 / 0 % | 11.0° | 55° | 1.12 | 19, 19, 25 |
| `test/k120_T60_fine` | 1.5 | 120 to 4.8 | 37° to 30.5° | 2.38 | tension limit 60 kPa | 13.9, 7.8, 7.7, 6.2 | 48 / 0 % | 15.8° | 55° | 1.03 | 16, 17, 22 |
| `test/k120_fine` | 1.5 | 120 to 4.8 | 37° to 30.5° | 2.38 | – | 13.7, 13.3, 9.9, 6.8 | 51 / 0 % | 11.0° | 55° | 1.12 | 19, 19, 25 |
| `test/k70_fine` | 1.5 | 70 to 4.8 | 37° to 30.5° | 1.77 | – | 10.3, 7.6, 6.6, 5.8 | 0 / 0 % | 16.5° | 53° | 1.13 | 20, 18, 22 |
| `test/10B_120_D1.75_coarse` | 2.5 | 120 to 4.8 | 37° to 30.5° | 1.75 | – | 19.7, 13.9, 12.4, 8.2 | 58 / 0 % | 6.2° | 55° | 1.13 | 23, 14, 18 |
| `test/10B_120_D2.4_coarse` | 2.5 | 120 to 4.8 | 37° to 30.5° | 2.38 | – | 12.1, 11.8, 9.6, 8.4 | 23 / 0 % | 8.0° | 54° | 1.13 | 16, 17, 22 |
| `test/10B_90_D1.25_coarse` | 2.5 | 90 to 4.8 | 37° to 30.5° | 1.25 | – | 16.4, 9.8, 8.9, 7.1 | 32 / 0 % | 10.4° | 51° | 1.13 | 23, 18, 19 |
| `test/10B_phi37_D1.25_coarse` | 2.5 | 120 to 4.8 | 37° | 1.25 | – | 14.1, 11.7, 10.1, 8.4 | 57 / 0 % | 6.2° | 57° | 1.12 | 21, 18, 21 |
| `test/arc` | 2.5 | 4.8 to 0.48 | 37° to 30° | 0.42 | tension limit 2.39 kPa, plate without hinge zones | 8.2, 7.4, 6.1, 5.6 | 0 / 0 % | 13.9° | 45° | 1.13 | 19, 19, 20 |
| `test/cc` | 2.5 | 229 to 20.8 | 30° | 4.17 | – | 19.8, 16.2, 10.8, 6.3 | 54 / 0 % | 11.3° | 56° | 1.12 | 27, 17, 19 |
| `test/cc_t` | 2.5 | 229 to 20.8 | 30° | 4.17 | tension limit 2.39 kPa | 6.6, 3.4, 2.2, 2.1 | 0 / 0 % | 24.1° | 56° | 0.41 | 7, 6, 6 |
| `test/coh2` | 2.5 | 48 to 4.8 | 37° to 30° | 0.42 | tension limit 2.39 kPa | 14.1, 11.0, 10.1, 7.5 | 16 / 0 % | 9.4° | 51° | 1.11 | 21, 20, 21 |
| `test/f10` | 2.5 | 48 to 4.8 | 37° to 10° | 0.83 | tension limit 2.39 kPa | 21.8, 20.2, 11.1, 7.9 | 56 / 0 % | 5.1° | 55° | 1.11 | 25, 21, 21 |
| `test/f20` | 2.5 | 48 to 4.8 | 37° to 20° | 0.83 | tension limit 2.39 kPa | 14.5, 12.9, 9.3, 8.8 | 44 / 0 % | 7.5° | 48° | 1.10 | 22, 19, 23 |
| `test/f20_on5` | 2.5 | 48 to 4.8 | 37° to 20° | 1.25 (starts at 0.42) | tension limit 2.39 kPa | 13.9, 9.9, 7.5, 7.4 | 0 / 0 % | 12.9° | 54° | 1.06 | 19, 15, 16 |
| `test/f20_on5_arc` | 2.5 | 48 to 4.8 | 37° to 20° | 1.25 (starts at 0.42) | tension limit 2.39 kPa, plate without hinge zones | 16.5, 11.2, 10.8, 6.2 | 46 / 0 % | 10.9° | 56° | 1.06 | 21, 15, 15 |
| `test/f25_on5` | 2.5 | 48 to 4.8 | 37° to 25° | 1.25 (starts at 0.42) | tension limit 2.39 kPa | 13.4, 7.6, 6.8, 6.4 | 0 / 0 % | 14.9° | 55° | 1.05 | 19, 14, 16 |
| `test/hinge` | 2.5 | 4.8 to 0.48 | 37° to 30° | 0.42 | tension limit 2.39 kPa | 8.5, 7.5, 6.7, 4.8 | 0 / 0 % | 21.4° | 44° | 1.13 | 18, 17, 17 |
| `test/k120_15` | 2.5 | 120 to 4.8 | 37° to 30.5° | 1.25 | – | 20.3, 13.3, 10.0, 9.9 | 66 / 11 % | 7.1° | 55° | 1.12 | 20, 13, 17 |
| `test/k120_28_T60` | 2.5 | 120 to 4.8 | 37° to 30.5° | 2.38 | tension limit 60 kPa | 8.9, 8.5, 8.0, 6.4 | 0 / 0 % | 18.4° | 56° | 1.04 | 15, 14, 18 |
| `test/k120_35` | 2.5 | 120 to 4.8 | 37° to 30.5° | 2.92 | – | 13.3, 9.8, 8.8, 6.9 | 16 / 16 % | 11.9° | 54° | 1.13 | 18, 16, 21 |
| `test/k70_15` | 2.5 | 70 to 4.8 | 37° to 30.5° | 1.25 | – | 13.6, 8.2, 6.5, 6.3 | 0 / 0 % | 9.9° | 50° | 1.13 | 19, 16, 21 |
| `test/k70_21_d37` | 2.5 | 70 to 4.8 | 37° to 30.5° | 1.77 | dilation 37° | 6.7, 6.2, 6.1, 4.8 | 0 / 0 % | 21.0° | 55° | 0.65 | 12, 9, 11 |
| `test/k70_35` | 2.5 | 70 to 4.8 | 37° to 30.5° | 2.92 | – | 6.4, 6.2, 4.8, 4.5 | 0 / 0 % | 17.0° | 53° | 1.13 | 19, 17, 18 |
| `test/r15` | 2.5 | 48 to 4.8 | 37° to 15° | 2.93 | tension limit 2.39 kPa | 13.5, 8.5, 7.2, 6.5 | 16 / 0 % | 18.7° | 51° | 1.05 | 13, 14, 18 |
| `test/r15_c5` | 2.5 | 4.8 to 0.48 | 37° to 15° | 2.93 | tension limit 2.39 kPa | 11.1, 6.6, 5.8, 5.5 | 14 / 0 % | 16.7° | 50° | 1.13 | 21, 15, 17 |
| `test/r15_nt` | 2.5 | 48 to 4.8 | 37° to 15° | 2.93 | – | 11.8, 9.1, 6.1, 5.6 | 14 / 0 % | 14.4° | 53° | 1.13 | 20, 14, 18 |
| `test/r20` | 2.5 | 48 to 4.8 | 37° to 20° | 2.35 | tension limit 2.39 kPa | 10.8, 9.3, 6.1, 6.1 | 13 / 0 % | 16.1° | 50° | 1.06 | 14, 15, 19 |
| `test/r20_c5` | 2.5 | 4.8 to 0.48 | 37° to 20° | 2.35 | tension limit 2.39 kPa | 6.4, 5.1, 5.0, 4.6 | 0 / 0 % | 21.4° | 49° | 1.13 | 19, 17, 18 |
| `test/r20_nt` | 2.5 | 48 to 4.8 | 37° to 20° | 2.35 | – | 10.5, 7.6, 6.3, 5.8 | 13 / 0 % | 14.9° | 48° | 1.13 | 18, 16, 19 |
| `test/r25` | 2.5 | 48 to 4.8 | 37° to 25° | 1.73 | tension limit 2.39 kPa | 9.7, 8.4, 6.1, 5.7 | 0 / 0 % | 17.2° | 50° | 1.06 | 15, 15, 18 |
| `test/r30` | 2.5 | 48 to 4.8 | 37° to 30.5° | 0.99 | tension limit 2.39 kPa | 10.5, 7.2, 6.7, 6.2 | 0 / 0 % | 14.1° | 47° | 1.08 | 16, 15, 20 |
| `test/sb` | 2.5 | 48 to 4.8 | 37° to 5° | 4.17 | tension limit 2.39 kPa | 17.5, 10.2, 8.0, 6.7 | 0 / 0 % | 16.8° | 47° | 1.05 | 22, 19, 21 |
| `test/sb_nt` | 2.5 | 48 to 4.8 | 37° to 5° | 4.17 | – | 17.6, 9.6, 7.8, 4.7 | 34 / 0 % | 17.9° | 51° | 1.13 | 24, 12, 14 |
| `test/coarse` | 8 | 4.8 to 0.48 | 37° to 30° | 1.33 | tension limit 2.39 kPa | 10.0, 6.7, 6.6, 4.3 | 0 / 0 % | 22.6° | 50° | 1.13 | 18, 17, 19 |

## 11B, a layer of 50 m: 7 complete runs, and 11B-104

`runs/11B-104` came after the 74 tests, to try option 104.

| Run | Mesh (m) | Cohesion (kPa) | Friction | Weak after a slip of (m) | Other changes | Largest slips (m) | Stretch on steps over 30° / 40° | Bend when the main faults cut the surface | Mean dip | Graben area ratio | Growth strata left, crest, right (m) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **Sandbox 11B** (mm) | | | | | | 6.2, 6.2, 4.3, 1.4 | 23 / 23 % | 13.2° | – | – | 12, 5, 7 |
| `runs/11B` | 1.5 | 120 to 4.8 | 37° | 1.25 | – | 8.0, 6.8, 5.2, 5.0 | 24 / 0 % | 12.5° | 57° | 1.24 | 9, 2, 10 |
| `runs/11B-104` | 1.5 | 120 to 4.8 | 37° | 1.25 | surface filled in every step (`surface_process_option = 104`) | 9.2, 5.8, 5.7, 5.0 | 28 / 0 % | 13.7° | 59° | 1.24 | 10, 3, 9 |
| `test/11B_120_D0.6` | 1.5 | 120 to 4.8 | 37° to 30.5° | 0.6 | – | 8.5, 6.9, 5.0, 4.9 | 25 / 0 % | 9.2° | 55° | 1.24 | 8, 2, 9 |
| `test/11B_120_D1.25` | 1.5 | 120 to 4.8 | 37° to 30.5° | 1.25 | – | 5.4, 4.8, 4.5, 4.2 | 0 / 0 % | 15.1° | 57° | 1.25 | 8, 3, 8 |
| `test/11B_120_D1.75` | 1.5 | 120 to 4.8 | 37° to 30.5° | 1.75 | – | 7.0, 4.1, 3.7, 3.7 | 0 / 0 % | 19.3° | 58° | 1.25 | 8, 3, 8 |
| `test/11B_120_D2.4` | 1.5 | 120 to 4.8 | 37° to 30.5° | 2.38 | – | 3.9, 2.6, 1.7, 1.7 | 0 / 0 % | 27.7° | 54° | 1.25 | 8, 4, 6 |
| `test/11B_phi37_D1.25` | 1.5 | 120 to 4.8 | 37° | 1.25 | – | 8.0, 6.8, 5.2, 5.0 | 24 / 0 % | 12.5° | 57° | 1.24 | 9, 2, 10 |
| `test/paper_11B` | 1.5 | 48 to 4.8 | 37° to 30.5° | 0.42 | tension limit 2.39 kPa | 3.0, 2.5, 2.4, 2.0 | 0 / 0 % | 22.3° | 46° | 1.15 | 6, 5, 6 |

## Stopped early: 29 runs

These never reached the bend of the photo, so they have no numbers to compare.

| Run | Mesh (m) | Cohesion (kPa) | Friction | Weak after a slip of (m) | Other changes | Bend reached |
|---|---|---|---|---|---|---|
| `test/arc2` | 2.5 | 48 to 4.8 | 37° to 30° | 0.42 | tension limit 2.39 kPa, plate without hinge zones | 11° |
| `test/coh` | 2.5 | 48 to 4.8 | 37° to 30° | 0.42 | tension limit 2.39 kPa | 11° |
| `test/f10_e5` | 2.5 | 48 to 4.8 | 37° to 10° | 4.17 (starts at 0.42) | tension limit 2.39 kPa | 15° |
| `test/f10r` | 2.5 | 48 to 4.8 | 37° to 10° | 0.83 | tension limit 2.39 kPa, mesh refined on strain | no output |
| `test/f10s` | 2.5 | 48 to 4.8 | 37° to 10° | 0.83 | tension limit 2.39 kPa, other inertial scaling | no output |
| `test/f15_on5` | 2.5 | 48 to 4.8 | 37° to 15° | 1.25 (starts at 0.42) | tension limit 2.39 kPa | 18° |
| `test/f20_d10` | 2.5 | 48 to 4.8 | 37° to 20° | 0.83 | tension limit 2.39 kPa, dilation 10° | 13° |
| `test/f20_d20` | 2.5 | 48 to 4.8 | 37° to 20° | 0.83 | tension limit 2.39 kPa, dilation 20° | 13° |
| `test/f20_d20_on` | 2.5 | 48 to 4.8 | 37° to 20° | 1.25 (starts at 0.42) | tension limit 2.39 kPa, dilation 20° | 13° |
| `test/f20_d37` | 2.5 | 48 to 4.8 | 37° to 20° | 0.83 | tension limit 2.39 kPa, dilation 37° | 13° |
| `test/f20_e3` | 2.5 | 48 to 4.8 | 37° to 20° | 2.5 (starts at 0.42) | tension limit 2.39 kPa | 15° |
| `test/f20_e5` | 2.5 | 48 to 4.8 | 37° to 20° | 4.17 (starts at 0.42) | tension limit 2.39 kPa | 15° |
| `test/f20_on5_s` | 2.5 | 48 to 4.8 | 37° to 20° | 1.25 (starts at 0.42) | tension limit 2.39 kPa, other inertial scaling | 22° |
| `test/f20_on8` | 2.5 | 48 to 4.8 | 37° to 20° | 1.5 (starts at 0.67) | tension limit 2.39 kPa | 18° |
| `test/f25_m2.3` | 2.3 | 48 to 4.8 | 37° to 25° | 1.25 (starts at 0.42) | tension limit 2.39 kPa | 18° |
| `test/f25_m2.6` | 2.6 | 48 to 4.8 | 37° to 25° | 1.25 (starts at 0.42) | tension limit 2.39 kPa | 18° |
| `test/f25_on3` | 2.5 | 48 to 4.8 | 37° to 25° | 1.08 (starts at 0.25) | tension limit 2.39 kPa | 15° |
| `test/f30_e5` | 2.5 | 48 to 4.8 | 37° to 30.5° | 4.17 (starts at 0.42) | tension limit 2.39 kPa | 11° |
| `test/fine_on5` | 1.5 | 48 to 4.8 | 37° to 20° | 1.09 (starts at 0.25) | tension limit 2.39 kPa | 8° |
| `test/k120_restart` | 1.5 | 120 to 4.8 | 37° to 30.5° | 2.38 | restart test of `k120_fine` | 17° |
| `test/k70_21` | 2.5 | 70 to 4.8 | 37° to 30.5° | 1.77 | – | 24° |
| `test/k70_21_T35` | 2.5 | 70 to 4.8 | 37° to 30.5° | 1.77 | tension limit 35 kPa | 26° |
| `test/lab15` | 1.5 | 48 to 4.8 | 37° to 30.5° | 5.25 (starts at 0.25) | tension limit 2.39 kPa | 3° |
| `test/on8` | 2.5 | 48 to 4.8 | 37° to 10° | 1.5 (starts at 0.67) | tension limit 2.39 kPa | no output |
| `test/r25_fine` | 1.5 | 48 to 4.8 | 37° to 25° | 1.73 | tension limit 2.39 kPa | 22° |
| `test/sb_arc` | 2.5 | 48 to 4.8 | 37° to 5° | 4.17 | tension limit 2.39 kPa, plate without hinge zones | 9° |
| `test/sb_d20` | 2.5 | 48 to 4.8 | 37° to 5° | 4.17 | tension limit 2.39 kPa, dilation 20° | 13° |
| `test/sb_d37` | 2.5 | 48 to 4.8 | 37° to 5° | 4.17 | tension limit 2.39 kPa, dilation 37° | 13° |
| `test/sb_s` | 2.5 | 48 to 4.8 | 37° to 5° | 4.17 | tension limit 2.39 kPa, other inertial scaling | 0° |

## Same run twice

- `runs/11B` is a copy of `test/11B_phi37_D1.25`.
- `runs/quick` is a copy of `test/10B_phi37_D1.25_coarse`.
- `test/10B_120_D2.4` and `test/k120_fine` have the same settings and give the same numbers.
