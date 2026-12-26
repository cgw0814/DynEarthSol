# Boundary conditions of the model

The model is a 2D cut through the fold: nothing moves out of the section. Both final models, `bmf-10B.cfg` and `bmf-11B.cfg`, have the same
boundary conditions; only the thickness of the layer differs (100 m and 50 m).

![Setup of the model of 10B](figures/10B-model.png)

`figures/11B-model.png` shows the same for 11B.

## The four sides

| Side | In the sandbox | In the model | Settings in `[bc]` |
|---|---|---|---|
| Base | two rigid panels with a flexible part between them; pulling the sides down bends it | velocity given in x and z: each node moves exactly like the bending plate. The layer cannot slide on it or lift off it | `vbc_z0 = 3`, `bending_*` |
| Left wall | laterally confined | velocity given in x and z: the wall turns rigidly with the left limb | `vbc_x0 = 3`, `vbc_val_x0 = 0` |
| Right wall | laterally confined | the same, with the right limb | `vbc_x1 = 3`, `vbc_val_x1 = 0` |
| Surface | open; filled to the top at selected times | free: no velocity given and no load, no water. Growth strata fill it 7 times | `vbc_z1 = 0`, `has_water_loading = no`, `surface_process_option = 103` in `[control]` |
| Front and back | glass panels | none in 2D: nothing moves in y | – |

Code 3 holds both velocity components at the given value, here 0, and code 0 leaves the side free. With `bending_rate`
above 0 the program replaces the zeros on the base and the walls by the velocity of the plate at that moment.

## The bending plate

| Setting | Value | Meaning | Where it comes from |
|---|---|---|---|
| `bending_rate` | 22° per model year | how fast each limb tilts; the interlimb angle goes from 180° to 136° in 1 yr | the last angle in Fig. 5 of the paper; the bend grows steadily there too |
| `bending_xcenter` | 300 m | the crest, in the middle of the model; it stays in place | symmetric fold |
| `bending_width` | 130 m | length of the flexible part; the limbs beside it are rigid, 235 m each | fitted to the photo of the final 10B |
| `bending_edge_width` | 25 m | the hinge zone at each end of the flexible part | fitted to the photo; the paper describes two hinge zones |
| `bending_edge_share` | 0.6 | part of the bend that the two hinge zones take together; the 80 m between them take 0.4 | fitted to the photo |
| `bending_neutral_depth` | 8 m | depth below the base of the line that keeps its length; everything above it is stretched | the middle of the base plate, as in the paper |

Speed of the sides, from the finished runs:

| | 10B | 11B |
|---|---|---|
| Base, at the crest | 0 | 0 |
| Base, at the walls | 100 m/yr | 100 m/yr |
| Walls, fastest point (the top) | 108–109 m/yr | 103 m/yr |

The strength of the rock does not depend on the rate, so the year is only a clock: 1 yr is the whole fold.

## The surface: growth strata

Each filling raises the surface to the level of an unbroken layer, 100 m (10B) or 50 m (11B) above the bent base, and
takes 0.01 yr. Nothing is eroded.

| Filling | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| Starts at (yr) | 0.316 | 0.427 | 0.593 | 0.698 | 0.795 | 0.923 | 0.99 |
| Interlimb angle | 166° | 161° | 154° | 149° | 145° | 139° | 136° |

The angles are those of Fig. 5 of the paper, for 10B. The paper does not list them for 11B, so 11B uses the same ones.

Two options of `control.surface_process_option` fill the surface to this level:

| Option | When it fills | What it needs |
|---|---|---|
| 103 | at the times of the table, like the authors, who stopped the bending to add a layer | `num_bending_fills`, `bending_fill_time_in_yr`, `bending_fill_duration_in_yr` |
| 104 | in every step, so the surface never sinks below the level | nothing more |

Both need the bending plate (`bc.bending_rate`). All runs use 103, except `runs/11B-104`.

## Conditions that are off or have no effect

| Condition | Setting | Why |
|---|---|---|
| Support of the base by a fluid mantle | `has_winkler_foundation = no` | the plate carries the layer |
| Water on the surface | `has_water_loading = no` | the sandbox is dry |
| Temperature | 273 K at the top and the bottom, `has_thermal_diffusion = no` | the rock does not depend on temperature |

## The test runs

All 74 test runs in `all-tests.md` have these boundary conditions, except four: `test/arc`, `test/arc2`,
`test/f20_on5_arc` and `test/sb_arc` have no hinge zones (`bending_edge_width = 0`), so the flexible part bends evenly.

## Where the model differs from the sandbox

- The limbs are shorter: the model is 600 m long, the sandbox 100 cm (1000 m at this scale). The limbs only turn.
- The paper does not say whether the sand slides on the base plate. The model does not let it.
- The glass panels rub on the sand; the 2D model has no such friction.
