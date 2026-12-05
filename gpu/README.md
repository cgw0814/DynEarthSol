# Run DynEarthSol 2D models on the Apple GPU

You use your normal `.cfg` file. DynEarthSol (C++, on the CPU) keeps doing the mesh, rocks,
remeshing and output files. The time steps in between run on the GPU, in Python with
[Quadrants](https://github.com/Genesis-Embodied-AI/quadrants).

| Part | Where it runs | Code |
|---|---|---|
| Read the model, make the mesh, place the rocks | CPU | DynEarthSol, unchanged |
| Isostasy adjustment and time steps | **GPU** | `port/*.py` |
| The last step before an output or mesh check | CPU | DynEarthSol, unchanged |
| Mesh check, remeshing, markers, `.vtkhdf` files | CPU | DynEarthSol, unchanged |

![How it works](figures/workflow.png)

## 1. Install (once)

This folder (`gpu/`) is part of the `apple_gpu` branch of DynEarthSol
([cgw0814/DynEarthSol](https://github.com/cgw0814/DynEarthSol), forked from GeoFLAC). The C++ side
of the link is `gpu_bridge.hpp` and three lines in `dynearthsol.cxx`.

```bash
git clone -b apple_gpu --recurse-submodules git@github.com:cgw0814/DynEarthSol.git ~/des_gpu_build
conda activate des
~/des_gpu_build/gpu/build_mac.sh
```

`build_mac.sh` installs Quadrants into the active Python, and builds DynEarthSol in the repository folder. (The `build.sh` in the top folder is DynEarthSol's own Docker build, not this one.)

It makes two programs. `dynearthsol2d-mmg` remeshes with MMG (it needs `brew install cmake`), and
`dynearthsol2d` remeshes with Triangle. Choose one with `--des`.

## 2. Run a model

```bash
python ~/des_gpu_build/gpu/run.py model.cfg --des ~/des_gpu_build/dynearthsol2d-mmg
```

The output files appear in the current folder. Open the `.vtkhdf` files in ParaView.

Change an option without editing the file with `--set`, for example
`--set sim.is_outputting_averaged_fields=no`.

**Two options matter:**

- `sim.is_outputting_averaged_fields = no` is required. Averages need every step on the CPU.
- `mesh.quality_check_step_interval = 1000` or more. The data goes back to the CPU at each
  check. The default of 100 works but is slower.

If a model uses something the GPU version does not have, the run stops at the start and lists it.

## 3. Make it high resolution

- **Box meshes:** make `mesh.resolution` smaller.
- **`.poly` meshes:** the triangle size is in the `.poly` file. Make a finer copy, and divide
  `mesh.resolution` by the same number:

```bash
python3 refine_poly.py rifting-2d.poly rifting-fine.poly 4
```

Triangles 4 times smaller give 16 times more triangles, and also about 4 times more steps,
because the time step shrinks with the smallest triangle.

Also make `sim.output_step_interval` larger. `rifting-2d.cfg` has 1,000,000, and a fine model can
reach that before its `output_time_interval_in_yr`, so that a frame comes early.

## What is supported

| | Supported | Not yet |
|---|---|---|
| Rheology | elastic, Maxwell, elasto-plastic, elasto-visco-plastic | viscous only, rate-and-state friction, plane strain |
| Rocks | any number, strain weakening, dilation | phase changes, hydration |
| Temperature | diffusion, radiogenic heat, thermal expansion | |
| Side walls | `vbc_x0`, `vbc_x1` = 1 or 3, speeds that change with time (`vbc_period_*`) | speeds that change with depth |
| Bottom and top | free, fixed, Winkler foundation, water load | elastic foundation, stress boundaries |
| Surface | free, erosion and sedimentation by diffusion (`surface_process_option` = 0 or 1, with different rates on land and under the sea), and 102 (diffusion + basin filling from both sides + hemipelagic deposition; checked with check.py and the sedimentary basin example, see `figures/basin_102_compare.png`) | `surface_process_option` = 11, 101 |
| Other | remeshing with Triangle or MMG, isostasy adjustment | 3D, pore pressure, pseudo-transient, global velocity scaling, monitor points |

## Is it correct?

**Strict check.** `check.py` runs DynEarthSol and the Python code from the same state, in
64-bit on the CPU, and compares every field:

```bash
python ~/des_gpu_build/gpu/check.py model.cfg --des ~/des_gpu_build/dynearthsol2d --at 20000
```

Largest error after 100 steps, relative to how much each field changed:

| Model | Stress | Plastic strain | Temperature |
|---|---|---|---|
| rifting-2d, elastic only | 1e-11 | not used | 3e-9 |
| Elasto-plastic, one rock | 1e-11 | 1e-12 | not used |
| rifting-2d | 3e-9 | 4e-9 | 3e-9 |
| rifting-2d, two very different rocks | 3e-9 | 5e-9 | 2e-9 |
| The same, elasto-plastic | 9e-12 | 1e-11 | 2e-9 |
| Maxwell, fixed walls, no Winkler | 4e-9 | not used | 3e-9 |
| rifting-2d with 500 m of water | 4e-9 | 4e-9 | 3e-9 |
| Isostasy adjustment | 3e-11 | 5e-11 | not used |
| diffusion benchmark | not used | not used | 5e-14 |
| core-complex, with its erosion, 197 triangles breaking | 1e-10 | 1e-11 | not used |
| rifting-2d with erosion | 3e-9 | 4e-9 | 3e-9 |
| inversion-2d, while the walls change direction | 6e-10 | 4e-9 | not used |

The surface height change by erosion itself (`dhacc`) has an error of about 1e-10 or less, also with different rates
on land and under the sea, and during the isostasy adjustment. When erosion limits the time step, the
time step matches to 1e-12.

A mistake of 0.1% put into one equation on purpose gave a stress error of 4e-4, so the check sees it.

**Whole runs.** The GPU works in 32-bit, so long runs are not identical. The fair comparison is
with DynEarthSol against itself, compiled so that only the last digit rounds differently.

![rifting-2d](figures/rift_compare.png)

rifting-2d, 300,000 years, about 1.1 million steps with 8 to 9 remeshes, compared with the first CPU run:

| Model time | Surface height difference: GPU | Surface height difference: second CPU run | Height range of the surface |
|---|---|---|---|
| 50,000 years | 0.8 m | 0.1 m | 262 m |
| 100,000 years | 2.9 m | 0.5 m | 430 m |
| 200,000 years | 25 m | 9 m | 2,035 m |
| 300,000 years | 89 m | 70 m | 4,248 m |

The total plastic strain at the end differs by 0.2%, and the temperature by 0.8 K on average.
Early on the GPU differs more than the second CPU run does, so 32-bit has a small real cost.
Later the faults amplify any difference, and the two become similar.

**Whole runs with erosion.** `core-complex.cfg` runs as it is. Its erosion is weak, so I also ran it
with `surface_diffusivity = 1e-5`, which is 100 times stronger:

![erosion](figures/erosion_compare.png)

Average (rms) surface height difference from the first CPU run, after 49,500 years:

| Model | GPU | Second CPU run | CPU without erosion | Height range | Remeshes |
|---|---|---|---|---|---|
| core-complex as it is | 0.08 m | 13 m | 25 m | 2,674 m | 10 |
| 100 times stronger erosion | 0.11 m | 1.0 m | 174 m | 1,530 m | 16 |

The sediment markers agree too: 26 and 26 in the CPU runs, 25 in the GPU run.

## MMG remeshing

MMG runs inside DynEarthSol on the CPU, so the Python code is the same with and without it. These four runs use
DynEarthSol's `core-complex-mmg.cfg` for 100,000 years, with 25 to 28 remeshes. Only the program is different:

![with and without MMG](figures/mmg_compare.png)

| Average (rms) surface height difference | |
|---|---|
| CPU and GPU, both without MMG | 10 m |
| CPU and GPU, both with MMG | 17 m |
| With and without MMG, both on the CPU | 69 m |

So the choice of remesher changes the result much more than the choice of CPU or GPU. With MMG the fault is
narrower, because MMG makes small triangles where the plastic strain is high.

The GPU difference is not larger than chance. I ran almost identical models (`surface_diffusivity` changed by a few
parts in a million) with MMG. The total plastic strain was 65.9 to 67.6 km2 in six CPU runs and 66.5 to 67.1 km2 in
five GPU runs.

The strict check, started from a mesh that MMG had already remeshed:

| Model | Triangles breaking | Stress | Plastic strain | Temperature |
|---|---|---|---|---|
| core-complex-mmg, step 300,500 | 272 | 3e-12 | 4e-11 | not used |
| stage2-margin, step 500,500 | 1,428 | 4e-8 | 4e-9 | 2e-9 |

`check.py` normally turns remeshing off. To start after real remeshes, turn it on again, and choose `--at` so that the
compared steps contain no mesh check: `--at 500500 --set mesh.quality_check_step_interval=1000`.

![speed with and without MMG](figures/mmg_speed.png)

The finer runs are shorter (20,000 years at 250 m, 5,000 years at 125 m). Remeshing itself took 2% of the time or less.

### stage2-margin with MMG

The unchanged model (five rock types, creep, erosion, water), run to 2 million years with 68 to 69 remeshes:

![stage2-margin](figures/stage2_compare.png)

| | CPU, 6 threads | GPU |
|---|---|---|
| Time | 29 min 31 s | 10 min 42 s (2.8 times faster) |
| Steps | 6.86 million | 6.52 million |
| Milliseconds per step | 0.26 | 0.10 |
| Surface height difference from this CPU run | | 83 m |

An earlier CPU run of the same model with an older DynEarthSol differs by 94 m from this CPU run. The relief is 7.4 km.
The number of steps also changes by chance: to 250,000 years it was 441,000 to 490,000 in five CPU runs and
441,000 to 491,000 in five GPU runs.

Speed on finer meshes (only `mesh.resolution` changed):

![stage2-margin speed](figures/stage2_speed.png)

These are short runs from the start of the model: 150,000 steps at 2000 m, 50,000 at 1000 m and 10,000 at 500 m.
The CPU is the fastest of the thread counts I tried (4, 6 and 10 at 2000 m, 6 and 10 on the finer meshes).

### GPU runs do not repeat exactly

The same GPU run started twice does not give exactly the same numbers, because the GPU adds numbers in a changing order.
The difference is like that between two CPU runs with different rounding.

## Wall speeds that change with time

`bc.vbc_period_x0_time_in_yr` and `bc.vbc_period_x0_ratio` (and the same for `x1`) work as in DynEarthSol. The wall speed is
`vbc_val_x0` times a number from this table. Between two times it changes in a straight line, and a time given twice is a jump.
The wall speeds of both codes are equal to 13 digits in the strict check, through slow changes, a jump and a reversal.

inversion-2d, unchanged: the walls pull for 50,000 years, reverse within 2,000 years, and then push:

![inversion-2d](figures/inversion_compare.png)

The last picture shows 18 CPU runs and 11 GPU runs of almost identical models (`surface_diffusivity` changed by a few parts in
a million, and one CPU run with different rounding). At 100,000 years the height at 38 km is 238 m on average on the CPU and
235 m on the GPU. One run differs from another by about 34 m (CPU) and 44 m (GPU), as standard deviation. The number of remeshes
is also a matter of chance: 23 to 690 on the CPU and 27 to 250 on the GPU.

![inversion-2d speed](figures/inversion_speed.png)

The whole model at 1000 m took 4 min 13 s on the CPU (6 threads) and 8 min 8 s on the GPU, because it has only about 1,000 triangles.
The speeds in the picture are from short runs (300,000, 60,000, 20,000 and 6,000 steps).

## Threads

**The GPU has no thread number to set.** Each loop starts one GPU thread for each node or triangle, and the GPU shares
them out over its cores by itself. A finer mesh gives it more threads.

The threads work in groups. `qd.loop_config(block_dim=64)` before a loop changes the size of a group. I tried it on
stage2-margin with 28,548 triangles, and the default is the best choice:

| Threads in a group | default | 16 | 64 | 128 | 256 | 1024 |
|---|---|---|---|---|---|---|
| Milliseconds per step | 0.16 | 0.21 | 0.16 | 0.16 | 0.16 | 0.18 |

**The CPU part of a GPU run** (remeshing, output) uses 6 threads. Change it with `OMP_NUM_THREADS=4` before the command. It
matters little: the same 50,000 steps took 13.6 s with 1 thread, 11.7 s with 2, and 11.0 to 11.3 s with 4 to 10.

## Speed

![speed](figures/speed.png)

Apple M6, rifting-2d with `refine_poly.py` 4, 8, 16 and 24. The CPU is DynEarthSol in 64-bit with
the fastest of 4, 6, 8, 10 and 12 threads. The GPU time is the whole run per step, with copying and
compiling. 1.47 million triangles used 4.6 GB in the Python program.

A long run needs less time per step, because it compiles only once: the fine model in the picture above
(44,000 triangles, 4.0 million steps, 15 remeshes, 198,576 years in frame 4) took 14.6 minutes in all, with 0.20 ms per step.

On a small mesh (3,000 triangles) the gain is small: the 300,000-year run took 88 s instead of 118 s.

**A very small mesh is slower on the GPU.** `core-complex.cfg` has only 719 triangles at the start. With a finer
`mesh.resolution` the GPU wins (short runs of 5,000 to 20,000 steps, best of 6, 8 and 10 CPU threads):

| core-complex, `resolution` | Triangles | CPU, ms per step | GPU, ms per step | |
|---|---|---|---|---|
| 1000 (as it is, whole run) | 719 to 971 | 0.05 | 0.09 | GPU about 2 times slower |
| 250 | 10,799 | 0.24 | 0.16 | 1.5 times faster |
| 125 | 42,665 | 0.91 | 0.36 | 2.5 times faster |
| 62.5 | 170,588 | 4.1 | 1.4 | 2.8 times faster |

## How to convert another C++ loop

See which functions are converted:

```bash
python3 list_loops.py ../DynEarthSol
```

Each file in `port/` has the name of its C++ file, and each function the name of its C++ function,
with the line number. Take `update_coordinate` from `fields.cxx`:

```cpp
#pragma omp parallel for
#pragma acc parallel loop
for (int i = 0; i < var.nnode; ++i)
    for (int j = 0; j < NDIMS; ++j)
        coord[i][j] += (*var.vel)[i][j] * var.dt;
```

```python
@qd.func
def update_coordinate(self, nn):
    for n in range(nn):                              # the outermost loop runs in parallel
        self.coord_l[n] += self.vel[n] * self.dt[None]
```

`step()` in `port/dynearthsol.py` is the `@qd.kernel`. It calls these functions in the order of the
C++ main loop.

**Steps:**

1. If the loop needs data that is not sent yet, add a line to `fill()` in `gpu_bridge.hpp`, and an
   array in `port/variables.py`.
2. Write the function in the file with the same name as the C++ file.
3. Call it in `step()`, in the same place as in the C++.
4. Remove the option from `unsupported()` in `gpu_bridge.hpp`, and run `gpu/build_mac.sh` again.
5. Run `check.py` on a model that uses it. Then run it with `--arch metal --real f32`.

**Rules:**

| C++ | Python |
|---|---|
| Outermost `for` with `acc` or `omp` | Outermost `for` in the function. Loops inside it run one after the other |
| Several `acc` loops in one function | Several outermost loops in one function. They run in order |
| Sum over the triangles around a node (`var.support`) | `for k in range(self.sup_idx[n], self.sup_idx[n + 1])` |
| `reduction(min:x)` | `qd.atomic_min(self.x[None], value)` |
| `if (param.some_option)` | `if qd.static(self.p_some_option)`: decided once, when the kernel is made |
| `double` | 32-bit on the GPU, see below |

**32-bit needs care in three places:**

- **Adding a small step to a large number.** Coordinates, temperature, stress, strain and plastic
  strain are stored as a reference `name_h` and a change `name_l`. Only ever add to `name_l`.
- **Subtracting two almost equal numbers.** The growth of a triangle in one step is about 1e-8, and
  `volume / volume_old - 1` gives nothing useful. `growth()` computes it from the velocities.
- **Very large or very small numbers.** 32-bit ends at 3e38. The creep law goes beyond that, so
  `visc()` uses logarithms.

## Files

| File | What it is |
|---|---|
| `run.py` | Runs a model |
| `check.py` | Strict check against DynEarthSol |
| `refine_poly.py` | Makes a finer `.poly` |
| `list_loops.py` | Lists the parallel loops and what is converted |
| Example runs (`example_*/`) | Kept outside the repository, with their results, in `des_work_area/des_gpu/` |
| `build_mac.sh`, `../gpu_bridge.hpp` | Build DynEarthSol with the link to Python |
| `port/` | The time step in Python |

## Things to know

- Tested with DynEarthSol commit `19602e5` and Quadrants 1.5.0. To bring in a newer DynEarthSol, merge
  `upstream/master` into `apple_gpu`, build, and run `check.py` again.
- Restarting from a checkpoint works (tested once on rifting-2d).
- MMG is tested with `remeshing_option = 11`. Option 13, which also restores the side walls, is not tested.
- If a plastic return finds no solution, the run stops, as DynEarthSol does.
