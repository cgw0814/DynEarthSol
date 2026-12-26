# Bending-moment faults: a DynEarthSol model of Livio et al. (2019)

Livio, Kettermann, Reicherter and Urai (2019, *Geomorphology* 326, 152–166) laid a mix of sand and
hemihydrate powder on a flexible plate, bent the plate into an anticline, and watched normal faults grow in the
stretched outer side of the layer. After each step they filled the surface to the top again, which made growth
strata. This folder has the 2D model of two of their experiments: 10B, a layer of 10 cm, and 11B, a layer of 5 cm.

![Five stages of the model of 10B](figures/10B-evolution.png)

Left: the strata, painted like the sandbox, with the faults that slipped more than 1 m. Right: plastic strain, which
shows where the rock has broken. `figures/10B.gif` and `figures/11B.gif` show every stage.

## How the sandbox becomes the model

| Sandbox | Model |
|---|---|
| Lengths | 1000 times larger: 1 mm is 1 m. Cohesion scales the same way, 4.8 Pa becomes 4.8 kPa |
| A flexible plate that jacks bend | `bc.bending_*`: the bottom boundary moves exactly like a bending plate |
| The surface levelled after each step | `control.surface_process_option = 103`: the surface filled to the top at 7 times |
| Sand and powder | Mohr-Coulomb plasticity whose strength drops as a fault slips |
| Duration | 1 model year for the whole fold. The strength does not depend on the rate, so the time is only a clock |

![The bending base plate](figures/setup.png)

The plate and the filling are new in `bc.cxx`: `bending_plate()` gives the shape of the plate at a time,
`apply_bending_base()` moves the bottom nodes and the side walls with it, and `bending_fill()` adds the growth
strata: at given times (option 103) or in every step (104). They work in 2D and 3D on the CPU, not under MPI or on
the Apple GPU.

## Run it

Start in the main folder of DynEarthSol. The commands work one after another:

```bash
conda activate des
```

```bash
cd bmf-livio2019 && mkdir -p runs/10B && cp bmf-10B.cfg runs/10B/
```

```bash
(cd runs/10B && OMP_NUM_THREADS=5 ../../../dynearthsol2d bmf-10B.cfg)
```

This takes about 35 minutes on an Apple M6; `bmf-11B.cfg` runs in the same way and takes about 13. For a quick look,
run a coarser copy of the model, which takes about 25 minutes with one thread:

```bash
python variant.py bmf-10B.cfg runs/quick/m.cfg mesh.resolution=2.5 "mat.pls1=[0.15]"
```

```bash
(cd runs/quick && OMP_NUM_THREADS=1 ../../../dynearthsol2d m.cfg)
```

Then measure the run as the paper does, which prints the model beside the sandbox, and draw it:

```bash
python measure.py runs/10B/bmf-10B.cfg
```

```bash
python plot.py compare figures/10B-compare.png runs/10B/bmf-10B.cfg
```

## Results against the paper

![The sandbox and the model of 10B](figures/10B-beside.png)

![The sandbox and the model of 11B](figures/11B-beside.png)

The photos show the folds bent by 36° (10B) and 39° (11B). The models pass these bends at 0.83 and 0.88 yr, and are
compared at that time.

| | 10B, model (m) | sandbox (mm) | 11B, model (m) | sandbox (mm) |
|---|---|---|---|---|
| Largest slips | 21.4, 14.3, 12.6, 9.2 | 13.3, 10.9, 7.2, 5.8 | 8.0, 6.8, 5.2, 5.0 | 6.2, 6.2, 4.3, 1.4 |
| Bend of the fold when the main faults cut the surface | 6.4° | 9.3° | 12.5° | 13.2° |
| … the level 40 (10B) or 22 (11B) below it | 8.5° | 13.8° | 19.3° | 16.5° |
| Growth strata in the left valley, at the crest, in the right valley | 14, 14, 29 | 25, 9, 15 | 9, 2, 10 | 12, 5, 7 |
| Stretch on steps steeper than 30° in the top of the layer | 30 % | 53 % | 24 % | 23 % |
| … steeper than 40° | 15 % | 44 % | 0 % | 23 % |
| Mean dip of the faults | 54° | 66° | 57° | not given |
| Graben area / area that the bend predicts | 1.12 | 1.02 | 1.24 | not given |

![The model of 10B against the paper](figures/10B-compare.png)

`figures/11B-compare.png` has the same comparison for 11B.

What fits:

- In both models normal faults start near the surface, grow downward and meet in two Vs above the hinge zones. The
  growth strata thicken toward them, layer by layer.
- In 11B the faults cut the layers at about the bend of the sandbox, and the three largest slip 10–30 % farther. The
  crest stays high between two valleys.
- In 10B the growth strata are about as thick as in the sandbox. The large valley is on the right, in the sandbox on the
  left; the model is symmetric, so the side is chance.

What does not fit:

- **The faults of 10B slip about 50 % too far** and cut the surface too early.
- **The faults are about 10° too gentle.** In the sandbox they begin as open cracks that dip about 80°, and the model has
  no such cracks. In the thick layer the gentle faults reach under the crest, which sinks.
- **The faults are less sharp.** A fault of the model is about three elements wide, 4.5 m, so its steps are less steep. A
  finer mesh makes them sharper.
- **The graben area of 10B is 10 % too large.** The line that keeps its length lies in the middle of the plate, 8 m below
  the layer; the prediction puts it at the bottom of the layer.

One run is one sample: the same rock on a mesh of 2.5 m gives 10B a largest slip of 14 m instead of 21 m. Compare several
faults, or several runs, before you read much into one number.

## The key is the weakening

A fault grows where the rock has become weaker than the rock beside it. The paper gives the strength of the sand and
powder, but not how much of it a fault loses, nor how fast.

**How fast.** These three runs of 11B differ only in the slip that makes a fault weak:

![11B with three speeds of weakening](figures/weakening-speed.png)

| Weak after a slip of | Largest slips (m) | Bend when the main faults cut the surface |
|---|---|---|
| 0.6 m | 8.5, 6.9, 5.0, 4.9 | 9.2° |
| 1.25 m | 5.4, 4.8, 4.5, 4.2 | 15.1° |
| 2.4 m | 3.9, 2.6, 1.7, 1.7 | 27.7° |
| Sandbox | 6.2, 6.2, 4.3, 1.4 (mm) | 13.2° |

**What is lost.** The faults of these three runs lose cohesion and friction, down to 30.5°, which quartz sand keeps after
slip in ring-shear tests ([doi:10.5880/fidgeo.2025.024](https://doi.org/10.5880/fidgeo.2025.024)). The faults of this
model lose only cohesion, over 1.25 m, as in `examples/core-complex`, and keep the friction angle of the paper. That is one
assumption less, and it fits 11B best.

**How much.** These runs of 10B, on a mesh of 2.5 m, lose different amounts of strength:

![10B with four strengths](figures/weakening-amount.png)

| | Cohesion (kPa) | Friction | Weak after | Largest slips (m) | Stretch on steps steeper than 30° |
|---|---|---|---|---|---|
| **This model** | 120 to 4.8 | 37° | 1.25 m | 14.1, 11.7, 10.1 | 57 % |
| The paper's values | 48 to 4.8 | 37° to 30° | 0.42 m | 14.1, 11.0, 10.1 | 16 %, the layers bend instead of breaking |
| Like `examples/core-complex` | 229 to 21 | 30° | 4.2 m | 19.8, 16.2, 10.8 | 54 %, on three faults |
| Like `examples/sedimentary_basin` | 48 to 4.8 | 37° to 5° | 4.2 m | 17.6, 9.6, 7.8 | 34 %, most of it on one fault |
| Sandbox | 4.8 to 48 (Pa) | 37° | not given | 13.3, 10.9, 7.2 (mm) | 53 % |

- With the paper's values the rock between the faults becomes as weak as the faults, so the stretch spreads out.
- The amount lost decides how the stretch is shared: the more strength a fault loses, the fewer faults take it.
- The cohesion of `core-complex` is taken in proportion to the weight of the layer, about five times the largest value
  of the paper. This model lies between the two.
- The tensile strength has to drop as well. Here it drops with the cohesion. With a fixed limit of 60 kPa the faults
  start below the surface and cut it at a bend of 16° instead of 11° (10B, weak after 2.4 m).

## Filling the surface in every step

Option 103 fills the surface at seven given times, as the authors did. Option 104 fills it in every step, so the surface
never sinks. `runs/11B-104` is 11B with this one change:

![The sandbox, the model with option 103 and the model with option 104](figures/11B-104-beside.png)

| 11B at the bend of the photo | Option 103 | Option 104 | Sandbox (mm) |
|---|---|---|---|
| Deepest place of the surface below the level, whole run | 3.9 m | 0 m | not given |
| Largest slips (m) | 8.0, 6.8, 5.2, 5.0 | 9.2, 5.8, 5.7, 5.0 | 6.2, 6.2, 4.3, 1.4 |
| Bend of the fold when the main faults cut the surface | 12.5° | 13.7° | 13.2° |
| Stretch on steps steeper than 30° | 24 % | 28 % | 23 % |
| Growth strata in the left valley, at the crest, in the right valley (m) | 9, 2, 10 | 10, 3, 9 | 12, 5, 7 |

- The faults stay almost the same. Each of the six that slip more than 2 m with option 104 has a partner with option 103
  that dips the same way, at most 4 m away. The slips differ less than those of two similar runs.
- This suggests that the times of the fillings, which the paper does not give for 11B, matter little for the faults.
- The surface does change: with option 104 no fault makes a step in it.

The authors filled the surface at selected times, so option 103 stays the model of the experiment. Option 104 suits a
basin that is always full. This makes the model file:

```bash
python variant.py bmf-11B.cfg runs/11B-104/bmf-11B.cfg control.surface_process_option=104
```

## What is assumed

| Value | Choice | Why |
|---|---|---|
| Strength of a mature fault | cohesion 4.8 kPa, friction 37° | the paper's values for normally consolidated sand and powder |
| Strength of the intact layer | cohesion 120 kPa, friction 37° | the friction is the paper's; the cohesion is tuned to how clear the faults are, and is 2.5 times the largest value of the paper |
| Slip that takes a fault from one to the other | 1.25 m | tuned to both experiments: a slower loss fits 10B better, but then the faults of 11B come too late |
| Tension | no limit, so the intact layer holds more tension than sand can | a fixed limit does not drop as a crack opens |
| Contact with the plate | the layer cannot slide on it | not given in the paper |
| Elastic moduli | K = 200 MPa, G = 100 MPa | stiff enough that elastic strain stays small |
| Shape of the plate | 130 m flexible, 60 % of the bend in the two 25 m hinge zones | fitted to the photo of the final 10B |
| Times of the growth layers | the 7 interlimb angles of Fig. 5 | the paper does not list the times |

11B uses the values of 10B. The numbers of the paper in `paper.py` were read from its figures.

## Files

| File | Content |
|---|---|
| `bmf-10B.cfg`, `bmf-11B.cfg` | the two models, with a comment on each choice |
| `variant.py` | copies a model with some settings changed |
| `measure.py` | measures a run as the paper does, writes `measure.json` beside it |
| `plot.py` | all figures and the animation |
| `check_base.py` | compares the bottom and the walls of a run with the exact plate |
| `check_faults.py` | puts known faults into a layer and prints what `faults.py` finds: slips come out 4–12 % too small, up to 25 % where faults are close together or cross, and a fault cut by a later one counts as two |
| `boundary-conditions.md` | the boundary conditions of every side, with the figure of the model setup |
| `parameters.md` | every parameter: its value, what it means and where it comes from |
| `parameter-history.md` | how the parameters changed, step by step, until the final 11B model |
| `parameter-effects.md` | what each parameter does: pictures of models that differ in that parameter only |
| `all-tests-parameters.md`, `.csv` | the parameters of every test run; the `.csv` has the results too |
| `test-notes.md` | what the tests showed, how sure the numbers are, what is open |
| `code-changes.patch` | the C++ changes that the models need, for a DynEarthSol without them; not in git, where they are commits |
| `all-tests.md` | every trial run: its settings and its results beside the sandbox |
| `talk/` | slides on how the model was built: present `slides.html`, hand out `slides.pdf`, learn from `lesson.pdf`, which explains each slide; `make pdf` makes all three, which are not in git |
| `bmf.py`, `faults.py`, `paper.py` | used by the others: read a run, find its faults, the paper's numbers |
