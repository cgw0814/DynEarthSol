# Run DynEarthSol 2D models on the Apple GPU

You use your normal `.cfg` file. DynEarthSol (C++, on the CPU) keeps doing the mesh, rocks,
remeshing and output files. The time steps in between run on the GPU, in Python with
[Quadrants](https://github.com/Genesis-Embodied-AI/quadrants).

| Part | Where it runs | Code |
|---|---|---|
| Read the model, make the mesh, place the rocks | CPU | DynEarthSol, unchanged |
| Isostasy adjustment and time steps | **GPU** | `port/*.py` |
| The last step before an output or mesh check | CPU | DynEarthSol, unchanged |
| Mesh check, remeshing with MMG, markers, `.vtkhdf` files | CPU | DynEarthSol, unchanged |

![How it works](figures/workflow.png)

This version follows DynEarthSol `27cc5260` (GeoFLAC master). All results below are from that version.

## Requirements

| What | Why | Tested with |
|---|---|---|
| A Mac with Apple silicon (M1 or newer) | the GPU (Metal) | Apple M6, 12 GPU cores, 32 GB |
| macOS | | 27.0.1 |
| Xcode Command Line Tools: `xcode-select --install` | the C++ compiler | Apple clang 21.0.0 |
| [Homebrew](https://brew.sh): `brew install cmake hdf5 libomp` | cmake builds MMG; HDF5 writes the `.vtkhdf` files; libomp is OpenMP for the CPU part | cmake 4.2.3, hdf5 2.2.0, libomp 23.1.6 |
| git, with the submodules (MMG is one) | | git 2.50.1 |
| Python 3.12, 3.13 or 3.14 (Quadrants needs one of these), best in a conda environment | runs the GPU code | conda 25.9.1, Python 3.13.18 |
| Quadrants 1.5.0 and NumPy (`build_mac.sh` installs both) | the GPU kernels | quadrants 1.5.0, numpy 2.5.4 |
| Optional: h5py and matplotlib | reading results and making plots | h5py 3.16.0, matplotlib 3.11.2 |
| Optional: ParaView | looking at the results | |

**MMG and HDF5 are required.** DynEarthSol no longer builds without them: it remeshes only with MMG
and writes its results only as `.vtkhdf` (HDF5) files. `build_mac.sh` checks for cmake, HDF5 and
OpenMP before it starts, tells you what to install if one is missing, builds MMG from the `mmg`
submodule, and after the build checks that `dynearthsol2d` has all three.

**Quadrants** is the Python package that turns the time step functions into GPU programs (Metal on a Mac):

- GitHub: <https://github.com/Genesis-Embodied-AI/quadrants>
- Documentation: <https://genesis-embodied-ai.github.io/quadrants/index.html>
- PyPI: <https://pypi.org/project/quadrants/>

## 1. Install (once)

This folder (`gpu/`) is part of the `apple_gpu` branch of DynEarthSol
([cgw0814/DynEarthSol](https://github.com/cgw0814/DynEarthSol), forked from GeoFLAC). The C++ side
of the link is `gpu_bridge.hpp`, three lines in `dynearthsol.cxx` and one line in `output.hpp`.

```bash
brew install cmake hdf5 libomp
conda create -n des python=3.13
conda activate des
git clone -b apple_gpu --recurse-submodules git@github.com:cgw0814/DynEarthSol.git ~/des_gpu_build
~/des_gpu_build/gpu/build_mac.sh
```

`build_mac.sh` installs Quadrants and NumPy into the active Python, and builds one program,
`~/des_gpu_build/dynearthsol2d`, with MMG, HDF5 and OpenMP. The same program runs a model on the CPU
alone (`dynearthsol2d model.cfg`) or with the GPU (`run.py`, below). (The `build.sh` in the top
folder is DynEarthSol's own Docker build, not this one.)

## 2. Run a model

```bash
conda activate des
python ~/des_gpu_build/gpu/run.py model.cfg --des ~/des_gpu_build/dynearthsol2d
```

Use the `.cfg` file as it is. The output files appear in the current folder, as with DynEarthSol.
Change an option without editing the file with `--set section.key=value`.

If a model uses something the GPU version does not have, the run stops at the start and lists it.

**Looking at the results in ParaView.** Open the `.vtkhdf` frames directly. To get the whole run as
one time series (with the time in years) and the calculated fields (velocity, stress invariants ...),
run DynEarthSol's `2vtk.py` in the output folder after the run, and open the `.series` file it writes:

```bash
python ~/des_gpu_build/2vtk.py -hdf result        # result: the modelname in the .cfg
```

`-hdf` writes copies of the frames with the extra fields and lists them in `result.vtkhdf.series`;
the frames themselves stay as DynEarthSol wrote them.

## 3. When is the GPU faster?

**It depends mostly on the size of the mesh.** On the CPU, the time of a step grows with the
number of triangles. On the GPU it hardly grows until the GPU is full, because every triangle gets
its own GPU thread. So small meshes are faster on the CPU and large ones on the GPU.

![New GPU code against the original DynEarthSol](figures/new_gpu_vs_des.png)

Each model ran with DynEarthSol alone on the CPU (6 OpenMP threads; DynEarthSol 27cc5260, for
subduction and rifting-2d other than the example f138ce45) and with the GPU (the current code), with only `mesh.resolution` changed (the `.cfg` files are in
`gpu-test-example/`). Each panel above shows how long each run took to reach each model time; the
bottom panel the speed-up. GPU runs take a slightly different number of steps (section 4), so the
table compares the time per step.

rifting-2d takes its triangle sizes from `rifting-2d.poly`, not from `mesh.resolution`, so each of its
resolutions has its own `.poly`, made with `refine_poly.py`, and `mesh.resolution` changed
by the same factor. At 1.5 km a fault scarp became almost vertical, as rifting-2d has no erosion,
and the GPU run stopped at 210 kyr of 2 Myr when the free surface folded over itself (DynEarthSol:
"tangled mesh"). The CPU run, whose scarps grew to about half that steepness, reached 2 Myr (26.8 h,
64.8 million steps, 54,626 triangles on average), so the model can run at 1.5 km; the GPU run met
the folding by chance, as 32-bit runs drift (section 4). Its row compares both runs between their
outputs at 10 and 210 kyr, without start-up:

| Model | Resolution | Triangles (mean) | Whole run CPU / GPU | ms per step CPU / GPU | GPU faster? |
|---|---|---|---|---|---|
| core-complex | 1000 m | 909 | 111 s / 4 min | 0.042 / 0.094 | no, CPU 2.3× |
| core-complex | 500 m | 3,132 | 8 min / 9 min | 0.088 / 0.099 | no, CPU 1.1× |
| core-complex | 250 m | 12,366 | 49 min / 23 min | 0.271 / 0.118 | **yes, 2.3×** |
| core-complex | 125 m | 48,922 | 7.6 h / 2.0 h | 1.045 / 0.242 | **yes, 4.3×** |
| rifting-2d | 12 km | 1,014 | 278 s / 8 min | 0.046 / 0.078 | no, CPU 1.7× |
| rifting-2d | 6 km (the example) | 3,811 | 30 min / 19 min | 0.128 / 0.085 | **yes, 1.5×** |
| rifting-2d | 3 km | 14,160 | 3.4 h / 51 min | 0.400 / 0.110 | **yes, 3.6×** |
| rifting-2d | 1.5 km, first 210 kyr (see above) | 44,535 | 1.9 h / 20 min | 1.235 / 0.219 | **yes, 5.6×** |
| sedimentary_basin | 2 km | 1,465 | 22 min / 30 min | 0.067 / 0.106 | no, CPU 1.6× |
| sedimentary_basin | 1 km (the example) | 4,055 | 2.6 h / 2.1 h | 0.145 / 0.116 | **yes, 1.2×** |
| sedimentary_basin | 500 m | 17,541 | 26.6 h / 7.7 h | 0.530 / 0.174 | **yes, 3.1×** |
| subduction | 6 km (the example) | 3,722 | 14 min / 10 min | 0.143 / 0.103 | **yes, 1.4×** |
| subduction | 3 km | 5,905 | 40 min / 20 min | 0.222 / 0.110 | **yes, 2.0×** |
| subduction | 1.5 km | 9,292 | 2.0 h / 43 min | 0.356 / 0.126 | **yes, 2.8×** |

**Rules of thumb**

| Your model | Use |
|---|---|
| Fewer than about 3,000 triangles | the CPU: 1.6 to 2.3× faster |
| 3,000 to 5,000 triangles | either: from CPU 1.1× to GPU 1.5×, depending on the model |
| 5,000 to 10,000 triangles | the GPU: 2 to 3× faster (subduction) |
| 10,000 to 20,000 triangles | the GPU: 2.3 to 3.6× faster |
| Phase changes (`phase_change_option` 3) | the GPU from about 3,500 triangles: its time per step hardly grows with the mesh (section 4, subduction) |
| About 45,000 to 50,000 triangles and more | the GPU: 4.3 to 5.6× faster, and more beyond |
| `surface_process_option` 0, 1 or 102 | the same choice; the GPU's lead is 10–25% smaller with 102 than with 0 (below) |

**Surface processes.** Each `surface_process_option` was run for 300,000 steps from the same states
(checkpoints of the runs above), on the CPU and the GPU:

| State | Triangles | GPU faster, option 0 / 1 / 102 |
|---|---|---|
| sedimentary_basin 2 km, 5 Myr | 1,488 | CPU 1.4× / 1.6× / 1.7× |
| sedimentary_basin 1 km, 5 Myr | 4,531 | GPU 1.6× / 1.4× / 1.3× |
| core-complex 250 m | 13,650 | GPU 2.6× / 2.4× / 1.9× |
| sedimentary_basin 500 m, 5 Myr | 18,813 | GPU 3.8× / 3.4× / 3.2× |
| sedimentary_basin 500 m, 10 Myr | 25,315 | GPU 3.9× / 3.7× / 3.5× |
| core-complex 125 m | 54,384 | GPU 4.5× / 4.4× / 3.9× |

On the GPU, option 1 adds about 0.01 ms per step and option 102 another 0.01 to 0.04 ms; on the
CPU both add almost nothing, so the GPU's lead shrinks a little but the choice stays the same.

![surface_process_option](figures/surface_option_speed.png)

- **How many triangles?** Halving `resolution` gives about 4 times as many triangles. DynEarthSol
  writes the number of triangles in the 7th column of `model.info`, so a short CPU run tells you.
  The mesh also grows during a run where it is refined (sedimentary_basin at 500 m: 12,000 triangles
  at the start, 23,000 to 25,000 at the end).
- **Every mesh check, output and remeshing costs the GPU a round trip:** the whole state goes to
  DynEarthSol and back. Here that was 6–19% of a GPU run (`run.py` prints it at the end, as
  `s to copy data`). Checking the mesh less often (a larger `quality_check_step_interval`, if your
  model allows it) and fewer output frames mean fewer round trips.
- **`surface_process_option = 102` fills its basins with a group of GPU threads.** The basin filling
  (`terrigenous_deposition`) finds a basin, fills it for a tenth of the step and looks again, up to
  10 times from each side, so DynEarthSol runs it one node after the other, on the CPU even in its
  OpenACC version. On one GPU thread that took most of a step once the basins were large. Here one
  group of up to 1,024 GPU threads, one per surface node, does each round together
  (`BC.terrigenous_deposition_block`), and finds the same basins. sedimentary_basin at 500 m:

  | | Whole run | ms per step | Total plastic strain at 10 Myr |
  |---|---|---|---|
  | DynEarthSol on the CPU | 26.6 h | 0.530 | 715.8 km² |
  | GPU, basin filling on one GPU thread | 23.3 h | 0.527 | 730.8 km² (+2.1%) |
  | GPU, basin filling on a group of GPU threads | **7.7 h** | **0.174** | 728.6 km² (+1.8%) |

  The gain grows with the basins: from about 2 Myr, when they start to fill, and most after 7 Myr
  (top right). Surfaces with more than 1,024 nodes fall back to one GPU thread. At 2 km and 1 km
  the basins are small, and the new filling brought those runs from 52 min to 30 min and from 3.7 h
  to 2.1 h.

  ![Basin filling on one GPU thread or a group of them](figures/basin_fill_gpu_old_vs_new.png)
- **Very short runs gain little,** because the GPU code is compiled when the run starts.
- The GPU has no thread number to set (see Threads below).

## 4. Is it correct?

### Strict check

`check.py` runs DynEarthSol and the Python code from the same state and compares every field, in
three stages:

| Stage | Option | What it shows |
|---|---|---|
| 1 | `--arch cpu --real f64` (the default) | the Python code gives the same numbers as the C++: the port is right |
| 2 | `--arch cpu --real f32` | the error of 32-bit numbers alone, without the GPU's compiler |
| 3 | `--arch metal --real f32` | the GPU as it runs; about the same error as stage 2 |

```bash
python ~/des_gpu_build/gpu/check.py model.cfg --des ~/des_gpu_build/dynearthsol2d --at 1000
python ~/des_gpu_build/gpu/check.py model.cfg --des ~/des_gpu_build/dynearthsol2d --at 1000 --arch cpu --real f32
python ~/des_gpu_build/gpu/check.py model.cfg --des ~/des_gpu_build/dynearthsol2d --at 1000 --arch metal --real f32
```

Each starts with a precision self-test: 1 mm added 10,000 times to a coordinate of 400 km must be
kept, as the split storage of the 32-bit numbers (below) needs. Run it on every new Mac, macOS or
Quadrants. On Metal it also says `this compiler regroups additions`: Apple's shader compiler
rearranges sums of floats whatever Quadrants asks, so a 32-bit result on the GPU can differ from
one on the CPU in the last digits. Stages 2 and 3 show how much that matters.

Results of this check with DynEarthSol 7d60a893, 100 steps from step 1000 (the largest error of
all fields; `dvol` is separate, because DynEarthSol computes it only to about 1e-7 itself):

| Model | What it tests | Triangles | Largest error | dvol |
|---|---|---|---|---|
| rifting-2d | 2 rocks, plastic, averaged fields on | 2,975 | 3.5e-9 | 2.5e-8 |
| core-complex | erosion | 721 | 2.0e-10 | 3.2e-8 |
| sedimentary_basin | 5 rocks, surface process 102 | 3,008 | 8.3e-10 | 1.4e-8 |
| sedimentary_basin, `--set bc.has_water_loading=yes` | the water load on sediment deposited in a top element | 3,008 | 1.1e-9 | 1.1e-8 |
| subduction-res3000 | 10 rocks, phase changes on the GPU | 3,058 | 1.2e-9 | 1.2e-8 |
| test_static_terrig | 4 rocks, isostasy, erosion | 1,849 | 1.3e-9 | 2.4e-8 |
| test-geotherm | creep with activation volume | 891 | 4.1e-9 | 1.3e-7 |
| test-geotherm `--isostasy` | the isostasy adjustment | 891 | 2.5e-8 | 1.3e-7 |
| rifting-2d, from step 1050 | averaging windows that start on the GPU (49 steps) | 2,975 | 4.5e-9 | 1.3e-8 |

In the first round of the isostasy adjustment the stress changes by only a few 1e-9 Pa, so there one
rounding step in the last digit of a top element's stress shows as an error of 0.85; after 10
rounds it is 3e-7.

All are far below the 4e-4 that a 0.1% mistake in one equation gives. In 32-bit, after 100 steps:

| Model | Stage 2: CPU, 32-bit | Stage 3: GPU, 32-bit |
|---|---|---|
| test-geotherm | 1.5e-4 | 1.5e-4 |
| rifting-2d | 4.9e-3 | 4.1e-3 |

The same size on the CPU and the GPU: the rounding of 32-bit numbers, not a mistake.

### Whole runs of the examples

The three DynEarthSol examples below ran to their end, with their `.cfg` files unchanged (copies are
in `gpu-test-example/`), once on the CPU (DynEarthSol 27cc5260 alone, 6 OpenMP threads) and once
with the GPU (the current code).

The GPU works in 32-bit. Where rocks break (plastic yielding), a tiny difference can make a fault start
a step earlier somewhere, and from then on the two runs drift apart. So whole runs on the GPU and the
CPU are not identical, and the question is whether the difference is larger than chance:

- **Each repeats itself exactly.** The CPU gives the same steps and numbers in every run, and so does
  the GPU: it adds the forces at each node in a fixed order. core-complex twice on the GPU took the same
  2,587,653 steps and gave the same numbers in every array of its 34 output frames.
- **Rounding alone moves a run as far.** A CPU program compiled to round only the last digit
  differently drifts away from the CPU run. That program is DynEarthSol compiled with
  `-ffp-contract=off` (no fused multiply-add), which only changes how the last digit is rounded:

  | | core-complex | rifting-2d |
  |---|---|---|
  | Surface height, rms difference at the end: GPU − CPU | 39 m | 185 m |
  | Surface height, rms difference at the end: CPU rounding only − CPU | 32 m | 307 m |
  | Total plastic strain: GPU vs CPU | +1.9% | +0.1% |
  | Total plastic strain: CPU rounding only vs CPU | −0.3% | +2.1% |
  | Steps: CPU / CPU rounding only / GPU | 2.66 / 3.39 / 2.55 million | 14.0 / 13.6 / 13.4 million |

  The GPU differs from the CPU as much as rounding alone does: a little more in core-complex, less
  in rifting-2d. One run of each is too few to say more. sedimentary_basin will be added.

| Example | Runs to | Triangles | CPU | GPU | Surface relief | Surface difference GPU − CPU (rms) at the end | Total plastic strain CPU / GPU |
|---|---|---|---|---|---|---|---|
| core-complex | 49.5 kyr | 909 | 113 s | 243 s | 2,556 m | 39 m | 36.4 / 37.1 km² (+1.9%) |
| rifting-2d | 2 Myr | 3,811 | 30 min | 19 min | 12,927 m | 185 m | 2,539 / 2,541 km² (+0.1%) |
| sedimentary_basin | 10 Myr | 4,055 | 2.6 h | 2.1 h | 561 m | 127 m | 706 / 700 km² (−0.7%) |

In each figure: the plastic strain at the end (top; for sedimentary_basin the upper 40 km, with the
sediment in pink), the surface at three times (middle; thick pale line CPU, thin line GPU), and how
the surface height and the total plastic strain differ over time (bottom). The GPU and CPU runs
agree at the start, drift apart once faults form, and then keep the same shape: the same faults,
basins and mountains, shifted a little. The total plastic strain differs by 2% or less.

![core-complex](figures/core_complex.png)

![rifting-2d](figures/rifting_2d.png)

![sedimentary_basin](figures/sedimentary_basin.png)

**The surface of sedimentary_basin.** The basin itself (between 0 and 60 km) is filled to the same
level on both; the differences are at the two mountain fronts, where faults decide how fast the
mountains rise and wear down:

![sedimentary_basin surface relief](figures/sedimentary_basin_relief.png)

### Phase changes: subduction

`examples/subduction.cfg` turns the rocks of the markers into other rocks every 10 steps
(`mat.phase_change_option = 3`): oceanic crust into eclogite deep in the slab, mantle above the slab
into serpentinite where water from the slab reaches it, and serpentinite back into mantle where it is
too hot. The GPU does this itself, one GPU thread per marker (`port/phasechanges.py`), with the
markers, the rules and the serpentinization grid that DynEarthSol sends with the state, and returns
the new rocks with it. Other phase-change settings (another `phase_change_option`,
`phase_change_pressure_option` other than 0, or `serpentinization_wet_crust_margin` set) go through
DynEarthSol instead: every 10th step the GPU sends the positions, temperatures and stresses,
DynEarthSol changes the rocks, and the changed triangles come back. That is right but slow.

**The same rocks as DynEarthSol.** Over 3,000 steps from the same state, not one marker gets a
different rock than in DynEarthSol alone, both with 64-bit numbers on the CPU and with 32-bit
numbers on the GPU.

**Speed.** The example (6 km) and the same model at 3 km and 1.5 km (`gpu-test-example/subduction-resolution/`;
the serpentinization grid cell is `mesh.resolution` × `mesh.vt_size`, so it gets finer too), 5 Myr each:

| Resolution | Triangles (mean) | DynEarthSol on the CPU | GPU, phase changes on the GPU | GPU, phase changes through DynEarthSol | ms per step |
|---|---|---|---|---|---|
| 6 km (the example) | 3,722 | 14 min | **10 min** | 27 min | 0.143 / **0.103** / 0.278 |
| 3 km | 5,905 | 40 min | **20 min** | 52 min | 0.222 / **0.110** / 0.292 |
| 1.5 km | 9,292 | 2.0 h | **43 min** | 1.8 h | 0.356 / **0.126** / 0.309 |

Through DynEarthSol, each phase-change step costs a round trip and the GPU is slower than the CPU
below about 8,000 triangles. On the GPU, the phase changes cost about 0.01 ms per step, and the GPU
is faster at all three resolutions.

![subduction: speed](figures/subduction_speed.png)

**The whole runs.** As in the other examples, the 32-bit GPU run drifts away from the CPU run once
faults form, and ends with the same slab, the same wedge of serpentinite above it and eclogite at
its tip. Markers of the two rocks that the phase changes make, at 5 Myr:

| Resolution | Serpentinite: CPU / GPU / GPU through DynEarthSol | Eclogite: CPU / GPU / GPU through DynEarthSol |
|---|---|---|
| 6 km | 3,256 / 3,067 (−5.8%) / 3,275 (+0.6%) | 372 / 419 (+13%) / 429 (+15%) |
| 3 km | 5,605 / 5,773 (+3.0%) / 5,697 (+1.6%) | 399 / 329 (−18%) / 380 (−5%) |
| 1.5 km | 6,763 / 7,084 (+4.7%) / 6,806 (+0.6%) | 540 / 780 (+44%) / 703 (+30%) |

The two GPU runs differ from each other about as much as from the CPU, although both make the same
phase changes as DynEarthSol at each step: the differences come from the drift, not from the phase
changes. Eclogite, a few hundred markers that form late in the run (bottom panels), varies the most.

In each figure: the rocks at 5 Myr (top), the surface at three times (middle; thick pale line CPU,
thin line GPU), and the markers that phase changes made over time (bottom).

![subduction, 6 km](figures/subduction_res6000.png)

![subduction, 3 km](figures/subduction_res3000.png)

![subduction, 1.5 km](figures/subduction_res1500.png)

## 5. What is supported

| | Supported | Not yet |
|---|---|---|
| Rheology | elastic, Maxwell, elasto-plastic, elasto-visco-plastic; creep with activation volume | viscous only, rate-and-state friction, plane strain |
| Rocks | any number, strain weakening, dilation; phase changes (`phase_change_option` 3 on the GPU, other settings through DynEarthSol, slower; section 4) | hydration |
| Temperature | diffusion, radiogenic heat, thermal expansion | shear heating, heat sources, temperature boundaries other than the surface temperature (`bc.tbc_*`) |
| Side walls | `vbc_x0`, `vbc_x1` = 1 or 3, speeds that change with time (`vbc_period_*`) | speeds that change with depth, `bottom_shear_zone_thickness`, code 6, conditions given as letters (`vbc_x0 = vf` ...) |
| Bottom and top | free, fixed, Winkler foundation, water load | elastic foundation, stress boundaries, oblique boundaries |
| Surface | erosion and sedimentation by diffusion (`surface_process_option` = 0 or 1, with different rates on land and under the sea), and 102 (diffusion + basin filling from both sides + hemipelagic deposition) | `surface_process_option` = 11, 101 |
| Output | all fields, also the averaged fields (`is_outputting_averaged_fields`, the default) | |
| Other | remeshing with MMG, isostasy adjustment | 3D, pore pressure, pseudo-transient, global velocity scaling, monitor points, `fixed_dt`, high-pass damping, prescribed slip, material anisotropy, material volume fractions (`mesh.conservative_material_remap`), `bc.consistent_pressure_load` |

## 6. Following DynEarthSol

The Python code in `port/` is a copy of DynEarthSol's time step. When DynEarthSol changes, the copy
must change with it. `DES_VERSION` names the DynEarthSol commit that `port/` follows, and
`des_changes.py` lists what changed since then:

```bash
cd ~/des_gpu_build
git fetch upstream                     # upstream: https://github.com/GeoFLAC/DynEarthSol
python gpu/des_changes.py              # commits and C++ functions changed since DES_VERSION
git rebase upstream/master             # on the apple_gpu branch
gpu/build_mac.sh
```

For each changed function marked `port/...`, change the Python copy the same way, run `check.py`
on a model that uses it, and write the new commit into `DES_VERSION`. A function marked `-` has no
Python copy (remeshing, output, other options); look whether the change matters for what the GPU runs.

The Python code follows DynEarthSol as it is. If DynEarthSol itself has a mistake, it is fixed in
DynEarthSol first, and then here.

## 7. How to convert another C++ loop

See which functions are converted:

```bash
python3 ~/des_gpu_build/gpu/list_loops.py ~/des_gpu_build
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
| A loop inside an `if` | Put the `if` inside the loop: a loop inside an `if` runs one item at a time |
| Sum over the triangles around a node (`var.support`) | `for k in range(self.sup_idx[n], self.sup_idx[n + 1])` |
| `force[n] -= ...` from each facet or triangle of a node | store it per facet or triangle, then let each node add them in a fixed order (`BC.add_pressure`): `+=` on a float field from several threads is atomic and adds in a different order each run |
| `reduction(min:x)` | `qd.atomic_min(self.x[None], value)` |
| A loop DynEarthSol runs one item after another (after `#pragma acc wait`, with no `acc` loop) | if each item is independent, an outermost loop anyway; if each depends on the last, one group of threads that share the work of each round: `qd.loop_config(block_dim=...)`, `qd.simt.block` (see `BC.terrigenous_deposition_block`). Handing it to the CPU makes the GPU wait every step |
| `if (param.some_option)` | `if qd.static(self.p_some_option)`: decided once, when the kernel is made |
| `double` | 32-bit on the GPU, see below |

**32-bit needs care in three places:**

- **Adding a small step to a large number.** Coordinates, temperature, stress, strain and plastic
  strain are stored as a reference `name_h` and a change `name_l`. Only ever add to `name_l`.
- **Subtracting two almost equal numbers.** The growth of a triangle in one step is about 1e-8, and
  `volume / volume_old - 1` gives nothing useful. `growth()` computes it from the velocities.
- **Very large or very small numbers.** 32-bit ends at 3e38. The creep law goes beyond that, so
  `visc()` uses logarithms.

## Threads

**The GPU has no thread number to set.** Each loop starts one GPU thread for each node or triangle,
and the GPU shares them out over its cores by itself. A finer mesh gives it more threads.

**The CPU part of a GPU run** (remeshing, output) uses `OMP_NUM_THREADS` threads, like DynEarthSol. It
matters little, because that part is a few percent of the run.

## Files

| File | What it is |
|---|---|
| `run.py` | Runs a model |
| `check.py` | Strict check against DynEarthSol |
| `build_mac.sh`, `../gpu_bridge.hpp` | Build DynEarthSol with the link to Python |
| `port/` | The time step in Python |
| `DES_VERSION`, `des_changes.py` | Which DynEarthSol `port/` follows, and what changed since |
| `refine_poly.py` | Makes a finer `.poly` (for `meshing_option = 90`) |
| `list_loops.py` | Lists the parallel loops and what is converted |
| `gpu-test-example/` | The `.cfg` files of the tests above, core-complex at four resolutions, rifting-2d at three more (with their `.poly`), sedimentary_basin and subduction at two more |
| `figures/` | The figures of this page |

## Things to know

- Tested with DynEarthSol `7d60a893` (the commit in `DES_VERSION`) and Quadrants 1.5.0. The CPU runs
  that sections 3 and 4 compare against used DynEarthSol `27cc5260`, and `f138ce45` for subduction
  and the rifting-2d resolutions other than the example.
- A GPU run started twice gives exactly the same steps and numbers; it differs from a CPU run,
  because 32-bit rounding makes runs drift apart once rocks break (see section 4).
- `remeshing_option` 1 is tested (the examples use it); the other options are not.
- Restarting from a checkpoint worked in a test with an older DynEarthSol, and is not tested with this one.
- If a plastic return finds no solution, the run stops, as DynEarthSol does.
