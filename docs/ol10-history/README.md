# OL-10 dry-cycle calibration and wet-cycle prediction

Liu et al. (2024) cycled confined dunite before and after acidified sodium bisulfate flow. The outcome tested here is external piston displacement on each limb and the displacement separating the limbs at the same effective axial stress. The dry and wet cycles are different conditions of the same specimen. [Liu et al., Figure 3d and Tables 1, 2 and 8](https://doi.org/10.1016/j.ijrmms.2024.105886)

The dry-calibrated model produced hysteresis. It underpredicted the reacted loop width by 20.2% and 29.2% in the two scoring bands and predicted narrowing where the published loop widened.

![Dry-cycle fit and independent wet widths](ol10-history.svg)

| Stage and effective stress | Digitized width | MOOSE width | Absolute relative error |
|---|---:|---:|---:|
| Dry, 100–110 MPa | 44.47 µm | 51.38 µm | 15.54% |
| Dry, 125–135 MPa | 44.26 µm | 45.31 µm | 2.36% |
| Wet, 100–110 MPa | 62.30 µm | 49.69 µm | 20.23% |
| Wet, 125–135 MPa | 56.97 µm | 40.31 µm | 29.24% |

On the same raster rows, the median wet-minus-dry width change was +18.03 and +13.11 µm experimentally. MOOSE predicted −1.69 and −5.00 µm. The wet peak effective stress reaches 240 MPa instead of 250 MPa in the dry cycle, so the stress-controlled element mobilizes less closure before reversal. Allowing available pore-column height to change the closure capacity gives −0.38 and −3.94 µm. Both predictions miss the direction of the observed change. The prior figure audit found increases of 17.21–18.85 and 13.11–14.55 µm across nine digitization settings.

Over 80–140 MPa, wet loading gave 85.18 µm versus 89.87 µm observed (5.21% error). Wet unloading gave 64.44 µm versus 78.64 µm (18.06% error). The loop-width test covers a different observable from either branch slope. In the 15–235 MPa solver output the displacement RMSE on 62 reserved dry rows was 3.80 µm. The before/after difference includes wetting and test history as well as chemical change. A reaction-dependent or apparatus mechanism would require independent data to identify.

[Successful MOOSE run](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50561745936) · [Recorded scores](history_scores.json) · [Dry predictions](dry_prediction.csv) · [Wet predictions](wet_prediction.csv) · [Pore-volume sensitivity](wet_pore_capacity_prediction.csv)

## Model and separation of calibration from evaluation

A one-dimensional, rate-independent contact element sits in series with the compressible mineral column. At each converged step the element carries its previous closure forward, subject to a lower and an upper displacement bound at the current effective stress. As stress increases, contact closure advances along the lower bound. As stress falls, closure is retained until the upper bound requires reopening. This generalized play operator admits a loop during cycling and continuous reversal. The elastic column still carries the applied load. An external frame compliance of 1.04 µm/MPa is added when comparing with the transducer. The contact element represents the aggregate response of the specimen and fixture. The data do not identify the slip of individual grains.

The two bounds are monotone beta cumulative distribution functions of normalized **effective** stress over the 3.4–250 MPa dry cycle. They have a common saturation displacement and ordered shape parameters. Effective stresses outside this range use the nearest endpoint. All shape parameters, the maximum closure, the dry displacement datum and the elastic contact factor were estimated solely from the two dry dashed limbs. In the primary wet replay the closure bounds retain their dry magnitudes in metres. The wet calculation uses the measured mass (3.463 g), end-of-reaction height (5.025 mm), porosity (26.4%), pore pressure (10 MPa) and total load sequence. The effective peak is consequently 240 MPa. No wet displacement or fitted wet offset enters any solver input.

One conditional sensitivity allows the maximum contact closure to scale with pore volume per unit cross-sectional area. The dry fitted fraction of pore-column height is frozen. The product of measured wet height and porosity gives a scale factor of 1.026216. This hypothesis tests whether the relatively small measured pore-volume change alone could explain the wider wet loop. It supplies no independent measurement of the amount of sliding, hydration damage or microcrack compliance.

## Dry digitization and identifiability

The dry-only script checks the native Figure 3 JPEG before reading the olive-coloured dashed traces. Four complete pressure bands (25–35, 100–110, 125–135 and 195–205 MPa) were reserved from fitting. The left-hand dry trace supplied data over approximately 15–245 MPa. Overlap limited the right-hand fits to about 100–245 MPa. A common absolute dry displacement datum was constrained using the low-stress left trace. The native raster provided 250 training rows and 62 reserved rows. The independent dry equilibrium calculation gave RMSE values of 3.05 and 3.80 µm on these two sets. The MOOSE scores below use its 15–235 MPa output grid. The bands withheld from fitting come from the same figure and specimen.

The dry elastic contact factor reached the upper search bound (0.85), the plotting datum reached the lower bound (−40 µm), and one bound-shape difference approached zero. The fitted parameters provide one effective representation; the data do not establish unique material constants. The pre-reaction shape was chosen with the earlier published wet comparison already known. This is a retrospective transfer test with a dry-only numerical calibration. Time-dependent creep during the experimental hold and the absolute response below the resolved dry stress range remain untested.

## Reproduction

| File | Role |
|---|---|
| [dry_fit.py](../../scripts/dry_fit.py) | Reads dry JPEG pixels, reserves pressure bands, fits the column and the two closure bounds, and writes the frozen input tables. |
| [dry calibration inputs](../../data/ol10-history) | Provides the coefficients, tabulated closure bounds, dry row assignments and digitized experimental comparison data. |
| [OL10ContactClosureBC.C](../../moose_app/src/bcs/OL10ContactClosureBC.C) | Updates the MOOSE support displacement from effective stress and the previous converged closure. |
| [run_ol10_history.py](../../scripts/run_ol10_history.py) | Reuses the confined MOOSE column, runs the dry and wet load sequences and checks force, pressure, mass and the updated support displacement. |
| [score_ol10_history.py](../../scripts/score_ol10_history.py) | Evaluates both limbs at observed raster stresses, measures cycle width and computes experimental differences without a wet fit. |
| [plot_ol10_history.py](../../scripts/plot_ol10_history.py) | Recreates the figure from the solver CSVs and recorded scores. |
| [workflow](../../.github/workflows/ol10-history.yml) | Builds the application in the pinned MOOSE runtime and saves the input decks, solver logs, CSVs and scores. |

With Poppler, NumPy, SciPy and Pillow, the dry calibration can be regenerated in an empty directory from the Utrecht PDF with its cover page. The MOOSE calculation uses the committed calibration tables.

```bash
pdfimages -f 8 -l 8 -j "$LIU_PDF" fig
python "$REPO/scripts/dry_fit.py" fig-000.jpg
```
