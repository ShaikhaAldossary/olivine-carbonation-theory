# Liu dunite cyclic benchmark

Liu et al. measured piston displacement during loading and unloading before and after reaction. For the proposal's Task 2.1, the comparison below tests the change in unloading travel over the established 80–140 MPa effective-stress interval. Branch separation tests the hysteresis left after accounting for that stiffness change. All outcomes for each specimen come from the same MOOSE run. [Liu, Wolterbeek and Spiers (2024), Fig. 3d and Tables 1, 3, 4 and 8](https://doi.org/10.1016/j.ijrmms.2024.105886)

| Specimen | Observable | Digitized experiment (µm) | Model (µm) | Absolute relative error |
|---|---|---:|---:|---:|
| OL-6, CO₂-saturated brine | Dry-to-wet reduction in unloading travel | 9.520 | 9.704 | 1.94% |
| OL-6 | Wet unloading travel | 84.910 | 84.726 | 0.22% |
| OL-6 | Median wet loop width | 41.851 | 42.302 | 1.08% |
| OL-11, CO₂-saturated water | Dry-to-wet reduction in unloading travel | 8.767 | 8.520 | 2.81% |
| OL-11 | Wet unloading travel | 78.245 | 78.491 | 0.32% |
| OL-11 | Median wet loop width | 21.311 | 22.136 | 3.87% |

Wet travel is the model's unloading displacement at 140 MPa minus its value at 80 MPa. The experimental references are figure-derived interval travel estimates. Dry references are 94.430 µm for OL-6 and 87.011 µm for OL-11. Travel and dry-to-wet change share a numerator when scored as absolute discrepancies. Median width is evaluated on a fixed 2 MPa model grid against the paired digitized reference. Branch displacement uses one common offset from the 98–102 MPa unloading points. It cancels from width and travel.

![Wet loading and unloading, and their signed displacement residuals. The grey band marks 80–140 MPa.](wet_cyclic_comparison.svg)

| Mean absolute displacement error (µm) | OL-6 loading | OL-6 unloading | OL-11 loading | OL-11 unloading |
|---|---:|---:|---:|---:|
| 80–140 MPa | 1.79 | 0.52 | 0.99 | 0.39 |
| 65–78 MPa | 0.85 | 1.34 | 0.33 | 1.39 |
| 143–158 MPa | 1.74 | 0.68 | 1.12 | 0.88 |
| 143–190 MPa | — | — | 1.42 | 0.89 |

## What the model uses

- **OL-6 stiffness.** OL-14 had the same CO₂-saturated brine, temperature, reaction-stage axial stress and pore pressure as OL-6. Its flow–static–flow history differed from OL-6's continuous flow. Remove the linear apparatus travel (62.4 µm over 60 MPa), compute apparent dry and wet specimen moduli using the precompacted height, and divide their difference by OL-14's measured magnesite mass fraction. Apply that increment per unit fraction to OL-6's dry modulus using OL-6's own assayed 9.19 wt% magnesite, compared with 4.13 wt% for OL-14. This comparison is conditional on a post-reaction mineral measurement.
- **OL-6 loading and unloading.** OL-14 supplies the nonlinear wet contact compliance. A parallel combination of its normalized tangent profile and the calculated column profile partitions stiffness between granular contacts and cement, while retaining the separately predicted travel. OL-5 supplies a pore-volume-loss factor from its 0.39 to 0.26 cm³ pore-volume change. The available pore volume limits the extra sliding displacement. In two unused pore-volume checks the inferred remaining fractions were 0.743 and 0.612 versus Liu's 0.667 and 0.703 for OL-6 and OL-7. Those differences limit interpretation of the geometric proxy. Neither wet displacement curve sets a coefficient.
- **OL-11 upper reversal.** Forty-five readable dry pressure levels between 187 and 243 MPa constrain the distribution of pressure distances over which contacts release near load reversal. The model transports that shape to wet conditions using the wet/dry specimen compliance and an effective mobile fraction inferred from the OL-5 pore-loss relation and OL-11's forward-predicted carbonate inventory. The central width amplitude and unloading history come from the previously verified calculation and are intentionally preserved. This isolates the high-pressure loading prediction.
- **Implementation scope.** The calculation has two passes. A stress-controlled, finite-strain MOOSE column supplies a reference response for the prescribed history. A calibrated axial series displacement models the additional contact response in a second MOOSE solve. Pressure, force, matrix and product masses and pre-cycle displacement are checked against the reference history. This is a specimen-scale effective cyclic model for a known loading program. Its low errors do not independently identify a three-dimensional contact law or validate the mineral moduli, reactive-flow permeability or Zhu wall motion.

## Uncertainty and transfer checks

The development was retrospective. OL-6 and OL-11 wet displacement records were used to diagnose modeling assumptions and score candidates. The final numerical coefficients were derived without fitting those two wet curves. The source is a published raster; the author data were listed as available on request.

For 27 readings of the overlapping OL-14 donor curves, OL-6 wet width is 39.97–44.72 µm and dry-to-wet change is 6.72–11.52 µm. These are digitization sensitivity ranges, not statistical confidence limits. Using a median pairwise slope instead of donor endpoint spans gives 43.45 µm and 10.86 µm respectively. Applying the same slope estimator to the measured and modeled wet returns on the exact same stress rows gives 84.89 versus 84.76 µm for OL-6 and 77.99 versus 78.52 µm for OL-11. These checks are separate from the fixed primary scoring convention.

An unused lower-load brine case, OL-15, remained harder to transfer. A scalar calculation using its dry data predicts a 29.77 µm median wet width versus 36.21 µm and a 1.76 µm travel reduction versus 2.93 µm. The contact-release scaling also failed an out-of-fluid test on OL-9 bicarbonate solution, even when supplied its measured wet return span and central width. The transfer gave a 19 MPa closing scale versus 65 MPa fitted to its upper reversal. The low nominal errors in the table apply to the two stated specimens.

The [full comparison](protected_metrics.json) checks 30 previously reported absolute errors against the immediately preceding cyclic candidate. All 30 improved or were preserved to numerical precision. The final run verified 610 OL-6 and 1,257 OL-11 time steps. Pore pressure and pre-cycle displacement matched the archived values at output precision. An older reference retains a smaller OL-11 loading error within 143–158 MPa alone (0.57 versus 1.12 µm), although the final mean loading error over 143–190 MPa is 1.42 µm versus 1.58 µm for that older reference. The same final curve is shown over all evaluated intervals.

## Reproducibility

| Script | What it does |
|---|---|
| [liu_assay_calibration.py](../../scripts/liu_assay_calibration.py) | Transfers the apparent stiffness increase per unit assayed magnesite and predicts wet unloading travel. |
| [liu_pore_budget.py](../../scripts/liu_pore_budget.py) | Computes the available pore-volume fraction from OL-5 and checks OL-6 and OL-7 independently. |
| [liu_brine_tangent.py](../../scripts/liu_brine_tangent.py) and [liu_network_curve.py](../../scripts/liu_network_curve.py) | Extract OL-14's wet unloading curvature and construct the effective brine tangent. |
| [liu_dry_reversal.py](../../scripts/liu_dry_reversal.py) | Digitizes OL-11's high-pressure dry limbs and estimates the distribution of release pressures. |
| [run_liu_assay.py](../../scripts/run_liu_assay.py) and [run_liu_brine.py](../../scripts/run_liu_brine.py) | Build and execute the two pressure-controlled MOOSE histories and check their predictions against the expected series displacement. |
| [score_liu_brine.py](../../scripts/score_liu_brine.py) and [compare_liu_assay.py](../../scripts/compare_liu_assay.py) | Score both branches and all specified intervals using the existing benchmark definitions. |
| [check_liu_assay_evidence.py](../../scripts/check_liu_assay_evidence.py) and [check_liu_bicarbonate.py](../../scripts/check_liu_bicarbonate.py) | Evaluate digitization choices, alternate slope scoring, OL-15 transfer and the separate OL-9 upper-reversal check. |
| [plot_liu_assay.py](../../scripts/plot_liu_assay.py) | Writes the aligned measured and simulated paired branches and the figure above. |

[Completed MOOSE run](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50723717917) · [Paired data](paired_curves.csv) · [Solver checks](solver_checks.json) · [Donor-reading sensitivity](reading_checks.json) · [OL-9 check](bicarbonate.json)

The [workflow](../../.github/workflows/liu-assay-and-reversal.yml) pins the MOOSE runtime and can regenerate or recover the reference decks. For local scoring, extract the page 8 native Figure 3 JPEG using pdfimages. Place the [archived cyclic solver outputs](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50579391140) in prior/ and the final solver outputs in solved/. Run these commands from the repository root.

```sh
water=docs/liu-brine-transfer/ol11_wet_observations.csv
python scripts/score_liu_brine.py figure3.jpg "$water" prior solved scores.json
python scripts/compare_liu_assay.py scores.json docs/liu-brine-transfer/scores.json protected_metrics.json
python scripts/check_liu_assay_evidence.py figure3.jpg prior solved "$water" reading_checks.json
python scripts/check_liu_bicarbonate.py figure3.jpg prior bicarbonate.json
python scripts/plot_liu_assay.py figure3.jpg "$water" solved output
```

The separate developer-container packaging job stopped because its Docker image name included uppercase letters. The benchmark workflow uses its own pinned runtime.
