# Liu dunite cyclic comparison

The MOOSE run at [8f317115](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50720503499) reproduces the OL-11 central unloading travel and loop width in the same simulation. OL-6 retains a measurable overprediction of wet loop width. The comparison uses the previously selected interval of 80–140 MPa effective axial stress. The observations are digitized external piston displacements from Figure 3d of [Liu, Wolterbeek and Spiers (2024)](https://doi.org/10.1016/j.ijrmms.2024.105886).

| Specimen | Observable | Figure-derived reference (µm) | MOOSE (µm) | Absolute relative error |
|---|---|---:|---:|---:|
| OL-11 | Reduction in unloading travel from dry to wet | 8.767 | 8.520 | 2.81% |
| OL-11 | Wet unloading travel | 78.245 | 78.491 | 0.32% |
| OL-11 | Median wet loop width | 21.311 | 22.136 | 3.87% |
| OL-6 | Reduction in unloading travel from dry to wet | 9.520 | 11.590 | 21.74% |
| OL-6 | Wet unloading travel | 84.910 | 82.840 | 2.44% |
| OL-6 | Median wet loop width | 41.851 | 46.099 | 10.15% |

Here “travel” is the unloading displacement difference between 80 and 140 MPa. Dry-to-wet change uses the retained dry reference of 87.011 µm for OL-11 and 94.430 µm for OL-6. Wet loop width is unloading minus loading displacement at a common stress. The percentage divides the absolute discrepancy by the experimental reference for that row. Travel and its dry-to-wet reduction share the same wet observable.

![Published displacement readings and MOOSE wet loading and unloading predictions](wet_cyclic_branches.svg)

Each specimen uses one displacement offset from the unloading limb near 100 MPa to align both branches. Width and travel are independent of this offset. The central mean absolute errors for loading and unloading are 1.05 and 0.39 µm for OL-11, and 5.43 and 0.86 µm for OL-6. OL-11 has 73 paired digitized rows and OL-6 has 38 paired pressure levels. The two experimental series have different plot origins.

## Calibration and physical scope

The dry calibration assigns each specimen a relaxation time from its loop width. Interpreting the finite-rate dry return slope as equilibrium stiffness left a dry travel deficit. A reversible axial compliance in series closes that deficit in the dry scalar calibration. OL-9's measured wet travel fixes the retained fraction at 0.784. This extra compliance changes the two branches equally at the same pressure. Their separation in OL-11 follows from the original model of delay. The mineral moduli and compressible-constituent formulation are unchanged.

OL-14 and OL-6 both used CO₂-saturated brine, 150 °C, 25 MPa applied axial stress and 10 MPa pore pressure during the reaction stage. OL-14 had a flow–static–flow history. OL-6 had continuous flow. OL-14's dry and reacted traces constrain an additional pressure-dependent separation, transferred in equivalent stress units after subtracting the apparatus contribution. OL-6's own dry loop, modeled post-reaction compliance and previously assayed carbonate amount enter the prediction. Its wet curve is used for scoring. The two contact switching intervals and the locations of the elastic and sliding deformation in series are modeling assumptions. The data do not uniquely locate the dissipative process inside the specimen or apparatus.

OL-15 is a lower-load brine check conditioned on its observed wet return slope. Its central median wet width is 36.21 µm against a calculated 26.72 µm. A common brine rule does not capture all specimen variability. OL-7's overlapping branches did not provide a comparably resolved four-branch check in this exercise. OL-14 and OL-9 are supplemental cyclic calibration specimens. The proposal's primary water case is OL-11, with OL-5 supplying brine constraints where available and OL-6 and OL-7 reserved for testing. This work addresses Task 2.1's stiffness comparison. The reactive-flow shortening, permeability and separate Zhu wall-motion comparison have their own evidence.

## Bounds on interpretation

- The OL-11 central travel discrepancy is approximately 0.25 µm, smaller than one displacement-axis pixel in the native figure (approximately 0.82 µm). The displayed percentage is the calculation against the nominal trace. The authors state that data are available on request.
- Portions of OL-14's dry return overlay its wet trace. Varying colour tolerance, reading-window radius and the position within the merged band yields OL-6 predicted widths from 40.95 to 51.02 µm, with the same solver response evaluated by its verified series translation. This range describes specified digitization choices, not a statistical confidence interval. The original OL-6 target digitization itself spans about 41.41–42.21 µm under its mask checks. The table uses the nominal reading.
- For OL-6 the additional wet width mean absolute errors are 4.23 µm at 65–78 MPa and 4.58 µm at 143–158 MPa. For OL-11 at 143–190 MPa the loading error is 3.74 µm and the unloading error is 0.89 µm. Loading agreement there worsens against the retained full-cycle reference. The central stiffness result does not establish a uniformly improved OL-11 loading path.
- OL-6 and OL-11 wet values were excluded from coefficient estimation but their discrepancies were already known during model development. This is a retrospective benchmark. A single model run supplies all reported metrics for each specimen.

## Scripts and data

| File | Role |
|---|---|
| [liu_brine_figure.py](../../scripts/liu_brine_figure.py) | Reads the native Figure 3d raster, distinguishes dry and wet limbs, and quantifies sensitivity when curves overlap. |
| [liu_series_compliance.py](../../scripts/liu_series_compliance.py) | Computes the scalar dry travel deficits and OL-9's transferable wet fraction. |
| [liu_brine_pressure.py](../../scripts/liu_brine_pressure.py) | Fits OL-14's pressure-dependent residual and transfers it in equivalent stress units. It also evaluates OL-14's unused pressure bands and OL-15. |
| [run_liu_brine.py](../../scripts/run_liu_brine.py) | Applies the series displacements to the stress-controlled MOOSE decks and checks force, pore pressure, solid mass, and motion at every time step. |
| [score_liu_brine.py](../../scripts/score_liu_brine.py) | Scores the solver CSVs against experimental observations on the fixed grid, including the additional pressure intervals. |
| [summarize_liu_curves.py](../../scripts/summarize_liu_curves.py) | Generates the paired curves, central observation and prediction tables, and digitization sensitivity cases. |

[Observed branches](observed_branches.csv) · [MOOSE branches](predicted_branches.csv) · [Full-window checks](scores.json) · [Solver checks](solver_checks.json) · [Reading sensitivity](reading_sensitivity.json) · [Final transfer coefficients](../../data/liu-brine-cycle-transfer/pressure.json)

For replay, extract the page 8 native Figure 3 JPEG with pdfimages. The extraction script verifies its SHA-256. Download the [original cyclic artifact](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50579391140) into prior/ and the [new MOOSE artifact](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50720503499) into new/. From the repository root run the following commands with NumPy, SciPy, Pillow and Matplotlib installed.

```sh
python scripts/liu_brine_figure.py figure3.jpg brine.json
python scripts/liu_brine_pressure.py figure3.jpg brine.json prior pressure.json
python scripts/score_liu_brine.py figure3.jpg docs/liu-brine-transfer/ol11_wet_observations.csv prior new scores.json
python scripts/summarize_liu_curves.py figure3.jpg docs/liu-brine-transfer/ol11_wet_observations.csv prior new pressure.json output
```

The [solver workflow](../../.github/workflows/liu-brine-cycle-transfer.yml) pins the MOOSE runtime image and recovers the original decks or regenerates them. The final job checked 610 OL-6 time steps and 1,257 OL-11 time steps. Pre-cycle displacement and solid mass matched the archived runs at output precision. The unrelated developer-container build on this commit failed when its separate workflow passed an uppercase repository name to Docker.
