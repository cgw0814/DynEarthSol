# All parameters of the model

The values are those of `bmf-10B.cfg` and `bmf-11B.cfg`. **The two models differ in one value only, the thickness of the
layer.** 1 m in the model is 1 mm in the sandbox, and 1 kPa is 1 Pa.

In the last column, *paper* is a value of Livio et al. (2019) at the scale of the model, *fitted* was adjusted to the shape
of the plate in a photo, **tuned** was adjusted until the faults look like those of the sandbox, and *chosen* is our own choice.

## The run: `[sim]`

| Parameter | Value | Meaning | Where it comes from |
|---|---|---|---|
| `modelname` | bmf | first part of the names of the output files | chosen |
| `max_time_in_yr` | 1.0 | length of the run in model years; 1 yr is the whole fold | chosen: the strength does not depend on the rate |
| `max_steps` | 2000000000 | upper limit of time steps, so high that it is never reached | chosen |
| `output_time_interval_in_yr` | 0.02 | a stage is saved this often: 51 stages | chosen |
| `has_output_during_remeshing` | no | save extra stages before and after each new mesh | chosen |
| `is_outputting_averaged_fields` | no | also save fields averaged over many steps | chosen |

## Size and mesh: `[mesh]`

| Parameter | Value | Meaning | Where it comes from |
|---|---|---|---|
| `xlength` | 600 | length of the model (m) | sandbox 100 cm; the rigid limbs are shortened |
| `ylength` | 100 | width (m); used in 3D only | chosen |
| `zlength` | **10B: 100, 11B: 50** | thickness of the layer (m) | paper: 10 cm and 5 cm |
| `meshing_option` | 2 | a box with a fine zone inside | chosen |
| `resolution` | 1.5 | size of the elements in the fine zone (m) | chosen |
| `refined_zonex` | [0.27, 0.73] | fine zone along x, as parts of the length: 162 to 438 m | chosen |
| `refined_zoney` | [0, 1] | the same along y; 3D only | chosen |
| `refined_zonez` | [0, 1] | the same in depth: the whole layer | chosen |
| `largest_size` | 10 | largest element against a normal one; edges up to 4.7 m | chosen |
| `smallest_size` | 0.2 | an element smaller than this part of a normal one asks for a new mesh | chosen: keeps the scarps from making tiny elements |
| `mmg_hausd_factor` | 0.1 | how far a new mesh may move the surface, in units of `resolution`: 0.15 m | chosen, as above |
| `mmg_metric_refine_coeff` | 0 | extra refinement where plastic strain is large; 0 is off | chosen |
| `remeshing_option` | 0 | 0: a new mesh leaves all sides where they are | the base is not flat |
| `quality_check_step_interval` | 500 | the mesh is checked after this many steps | chosen |

## Markers: `[markers]`

| Parameter | Value | Meaning | Where it comes from |
|---|---|---|---|
| `init_marker_option` | 1 | markers, which carry the rock type, are placed at random | chosen |
| `markers_per_element` | 6 | markers in each element at the start | chosen |

## Forces and growth strata: `[control]`

| Parameter | Value | Meaning | Where it comes from |
|---|---|---|---|
| `gravity` | 9.81 | gravity (m/s²) | Earth |
| `inertial_scaling` | 1e4 | makes the rock artificially heavy in the time step only, so that the steps can be longer | chosen |
| `has_thermal_diffusion` | no | heat conduction | off: the strength does not depend on temperature |
| `surface_process_option` | 103 | the surface is filled to the top with growth strata, at the times below; 104 fills it in every step | paper; new options |
| `num_bending_fills` | 7 | number of fillings | paper, Fig. 5 |
| `bending_fill_time_in_yr` | [0.316, 0.427, 0.593, 0.698, 0.795, 0.923, 0.99] | start of each filling (yr) | paper: the interlimb angles of Fig. 5, for 10B |
| `bending_fill_duration_in_yr` | 0.01 | how long a filling takes (yr) | chosen |

## Boundary conditions: `[bc]`

| Parameter | Value | Meaning | Where it comes from |
|---|---|---|---|
| `vbc_x0` | 3 | left wall: both velocity components are given | needed by the bending plate |
| `vbc_x1` | 3 | right wall: the same | needed by the bending plate |
| `vbc_z0` | 3 | base: the same | needed by the bending plate |
| `vbc_z1` | 0 | surface: free | paper |
| `vbc_val_x0` | 0 | value on the left wall; the plate's velocity replaces it | needed by the bending plate |
| `vbc_val_x1` | 0 | value on the right wall; the same | needed by the bending plate |
| `bending_rate` | 22 | tilt of each limb (degrees per yr) | paper: final interlimb angle of 136° |
| `bending_xcenter` | 300 | place of the crest (m) | middle of the model |
| `bending_width` | 130 | length of the flexible part of the plate (m) | fitted to the photo of 10B |
| `bending_edge_width` | 25 | length of the hinge zone at each end of it (m) | fitted to the photo of 10B |
| `bending_edge_share` | 0.6 | part of the bend that the two hinge zones take together | fitted to the photo of 10B |
| `bending_neutral_depth` | 8 | depth below the base of the line that keeps its length (m) | paper: the middle of the base plate |
| `has_winkler_foundation` | no | support of the base by a fluid | off: the plate carries the layer |
| `has_water_loading` | no | water on the surface | off: the sandbox is dry |
| `surface_temperature` | 273 | temperature at the surface (K) | no effect |
| `mantle_temperature` | 273 | temperature at the base (K) | no effect |

## Start: `[ic]`

| Parameter | Value | Meaning | Where it comes from |
|---|---|---|---|
| `weakzone_option` | 0 | a weak zone at the start; 0: none, the faults choose their own places | chosen |
| `mattype_option` | 1 | the rock types lie in layers | paper |
| `num_mattype_layers` | 10 | number of layers | like the sandbox |
| `layer_mattypes` | [0,1,0,1,0,1,0,1,0,1] | colour of each layer from the top: 0 grey, 1 green | like the sandbox |
| `mattype_layer_depths` | [0.17,0.20,0.37,0.40,0.57,0.60,0.77,0.80,0.97] | depths between the layers, as parts of the thickness | like the sandbox |

## Rock: `[mat]`

| Parameter | Value | Meaning | Where it comes from |
|---|---|---|---|
| `rheology_type` | elasto-plastic | the rock bends elastically until it breaks, then it slips | chosen |
| `num_materials` | 3 | 0 grey, 1 green, 2 growth strata; all have the same strength | chosen |
| `mattype_sediment` | 2 | the rock type of the growth strata | chosen |
| `rho0` | [1404] | density (kg/m³) | paper |
| `alpha` | [0] | thermal expansion (1/K) | off |
| `bulk_modulus` | [2e8] | stiffness against squeezing (Pa) | chosen: not in the paper |
| `shear_modulus` | [1e8] | stiffness against shearing (Pa) | chosen: not in the paper |
| `cohesion0` | [120000] | cohesion of the intact rock (Pa) | **tuned**: 2.5 times the largest value of the paper |
| `cohesion1` | [4800] | cohesion of a mature fault (Pa) | paper: normally consolidated sample |
| `friction_angle0` | [37] | friction angle of the intact rock (°) | paper |
| `friction_angle1` | [37] | friction angle of a mature fault (°) | the same: friction is not lost |
| `dilation_angle0` | [0] | opening of the intact rock as it slips (°) | chosen: none |
| `dilation_angle1` | [0] | opening of a mature fault as it slips (°) | chosen: none |
| `pls0` | [0] | plastic strain at which the weakening starts | chosen: at once |
| `pls1` | [0.25] | plastic strain at which it ends; here a slip of 1.25 m | **tuned** |
| `max_tension` | 1e9 | upper limit of the tensile strength (Pa), so high that it is off | chosen: the strength is then cohesion / tan(friction angle) |

## Defaults that also matter

The model files do not set these, so the program uses its own values.

| Parameter | Value | Meaning |
|---|---|---|
| `control.is_quasi_static` | 1 | slow deformation: waves are damped, `inertial_scaling` is used |
| `control.damping_option` | 1 | how the waves are damped |
| `control.damping_factor` | 0.8 | how strongly they are damped |
| `control.fixed_dt` | 0 | 0: the program chooses the time step; about 11 s of model time at the start of 10B |
| `mesh.min_quality` | 0.4 | an element with a lower quality asks for a new mesh |
| `mesh.max_boundary_distortion` | 0.25 | a side that is distorted more than this, in units of `resolution`, asks for a new mesh |
| `markers.random_seed` | 1 | the same number gives the same start again |
| `markers.min_num_markers_in_element` | 3 | an element with fewer markers gets a new one |
| `mat.is_plane_strain` | 0 | 0: the strength is checked with the stresses in the section only |
| `mat.phase_change_option` | 0 | 0: rocks do not change into others |

## Size of the finished runs

| | 10B | 11B |
|---|---|---|
| Nodes and elements at the start | 9707 and 18975 | 4942 and 9476 |
| Time steps | 4.9 million | 3.5 million |
| New meshes | 40 | 11 |
| Computing time | 36 minutes with 5 threads | 29 minutes with 2 threads |
