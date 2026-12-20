# Liu OL-11 experimental benchmark · finite contact settlement

**Result.** At 150 °C, 25 MPa axial stress and 10 MPa mean pore pressure, the combined MOOSE column and contact law predicts **7.87 µm** of piston shortening during reactive flow. Liu's published 0.15% applied to the 4.900 mm pre-flow height gives **7.35 µm**. The difference is +0.52 µm, or **7.1%**. The experiment supports the magnitude of bulk axial shortening for this specimen. The simulated stiffness change and remaining permeability disagree substantially. Chapter 2 Task 2.1 remains a partial validation.

## Experimental comparisons

| OL-11 observable | Published or derived from Liu | Prediction | Absolute relative error |
|---|---:|---:|---:|
| Step VI shortening | 7.35 µm | 7.87 µm | 7.1% |
| Step VI axial strain | 0.150% | 0.161% | 7.1% |
| Reacted unloading travel, 140 to 80 MPa effective stress | 78.24 µm | 86.66 µm | 10.8% |
| Reduction in that travel relative to dry unloading | 8.77 µm | 0.35 µm | 96.0% |
| Final apparent permeability | 2.00 × 10⁻²⁰ m² | 6.37 × 10⁻²¹ m² | 68.2% |
| Magnesite inventory, inferred from dry mass and XRD | 0.534 g | 0.368 g | 31.2% |

The dry and wet unloading spans include the apparatus. Subtracting them exposes the reaction-associated change that a small percentage error in total travel can conceal. The permeability is a factor of 3.14 below the measurement, equivalent to a signed error of −0.497 log₁₀ decades. Magnesite mass uses the authors' assay of material from half the disc applied to the final dry mass.

![OL-11 reactive strain and apparent permeability](ol11_finite_contact.svg)

The mean absolute strain difference is **0.0168 percentage points** across 209 readable Figure 4 columns. It is 0.0185 points in the first 20 h (7 columns, all between 6.1 and 10.0 h) and 0.0168 points thereafter. Overlap hides much of the early OL-11 curve. The model reaches 95% of its contact settlement after 47 h and is nearly flat thereafter. The readable experimental points still vary later in the run. The 319 visible permeability columns have a mean absolute log₁₀ error of 0.810 decades. These scores weight each visible column equally. Figure 4 strain is relative to the start of DI-water flow. The figure here subtracts the 0.02% Step V increment for comparison with Step VI. Table 2 reports Step VI strain to 0.01 percentage point, corresponding to about 0.49 µm per displayed increment. The authors give 0.1 µm nominal LVDT accuracy. Neither quantity gives a specimen repeatability interval.

## What was transferred

The original column retains compressible olivine-proxy and magnesite constituents, initially zero solid magnesite, and the same carbon-delivery and pore-clogging laws. Model input includes initial permeability, the recorded final pressure difference, an assumed linear pressure ramp in between, and the experiment duration. Liu reports stepwise pressure changes but does not tabulate the times used for OL-11. The code compares both ends of the mesh and checks pressure, traction, reaction mass and flow at every output time.

The contact-settlement relation is $s(t)=s_\infty[1-\exp(-t/\tau)]$ during carbonating exposure at the prescribed constant effective stress. OL-8's bicarbonate-fluid history independently gives $\tau=15.55$ h. Color-mask, bin-width and starting-window changes give 13.92–16.10 h. The OL-8 fit allows a free vertical offset and amplitude because the initial pressure change affected its trace. Neither transfers to OL-11. OL-5's brine test fixes the amplitude using its measured Step VI shortening, its assayed carbonate, its calculated reversible deformation and its dry unloading compliance. The asymptotic OL-5 contact displacement is 7.520 µm. Transfer scales that value by the ratio of dry specimen unloading travels after subtracting apparatus motion, and by the ratio of effective axial loads. The assumed specimen settlement stops evolving during later unloading. This first-order description represents a finite population of contacts that can settle. Microscopy and the timing of compaction motivate the hypothesis but do not identify a unique contact kinetic law.

No parameter was calibrated with OL-11 wet shortening, wet unloading or its final mineral inventory or permeability. The protocol and OL-8 time calibration were committed before this calculation. The investigation is retrospective because OL-11 results were already known. OL-5 and OL-11 have the same **reported** 0.15% endpoint. Transferring the OL-5 strain unchanged would therefore give 7.35 µm exactly at the reported precision. The endpoint alone cannot discriminate models.

The predicted piston travel comprises **7.962 µm** of prescribed series contact motion plus **−0.088 µm** of internal column shortening, i.e. slight expansion. The agreement depends on the empirical settlement component. It does not establish that the finite-strain constitutive material alone predicts compaction or its spatial distribution. Across the tested apparatus compliance, donor digitization and contact-time alternatives, predicted piston travel ranges from 7.69–8.02 µm. This is a scenario range.

## Transfer checks and remaining mechanics

OL-6 and OL-7 were excluded from contact calibration. For these checks the column used each specimen's assay to estimate reversible elastic displacement. They test the contact transfer conditional on mineral inventory. OL-6 gives **10.25 µm** against **17.06 µm**, approximately 40% low despite matching OL-5's nominal load and brine. At 1 MPa, OL-7 gives **0.40 µm** against a reported **0.00%** increment. A percentage error relative to zero is undefined. Its measured dry slope was extracted from the outer blue vacuum unloading branch of Figure 3d. The results establish substantial specimen-to-specimen uncertainty in scaling contact capacity from dry compliance.

**Independent evidence about load history.** Liu Figure 3c records both displacement and applied stress on OL-9. During the one-hour 250 MPa total-load hold, the difference between medians from the 5–10% and 90–95% time windows is **32.6 µm**. Modest changes to digitizing thresholds and windows give 29.7–34.1 µm. The same procedure on its initial vacuum hold gives 11.9 µm. At 10 MPa pore pressure, the first wet ramp and subsequent wet reload require respectively **159 and 83 µm** per 60 MPa effective-stress increment, from slopes over the 80–140 MPa interval. The constant pressure and common frame contribution make this same-specimen, same-direction comparison informative. It describes the combined specimen and apparatus. It cannot distinguish creep, grain rearrangement, contact cementation, seating or other history effects by itself.

In the OL-11 calculation the two successive 250 MPa output states have the same displacement: model hold travel is 0.00 µm. A frozen settlement offset also cancels when computing an unloading span. The OL-9 observations identify load-history dependence as a missing capability in the current replay. OL-9 uses a different fluid and flow history. Its measured hold displacement is not an OL-11 target or a correction to apply to the OL-11 results. A follow-up within Task 2.1 can constrain a stress-dependent compaction law on the OL-9 hold and loading sequence, then test the OL-6 wet cycle before scoring OL-11. Keep the stiffness and permeability evaluation separate.

## Reproduction and sources

- [Experimental study](https://doi.org/10.1016/j.ijrmms.2024.105886), especially Eq. 6, Figures 3–4 and Tables 1–3 and 8.
- [Transfer protocol](protocol.md) and [OL-8 digitizing and time-fit script](../../scripts/liu_contact_clock.py). [OL-8 input data](../../data/liu-contact-transfer/ol8_clock_trace.csv) contains the visible points. [OL-7 dry-span script](../../scripts/liu_ol7_dry_span.py) reads the independent vacuum curve.
- [MOOSE experiment driver](../../scripts/liu_finite_contact.py) builds the contact history from the donors, runs the confined column and checks the chemical and mechanical outputs. [Scoring script](../../scripts/score_liu_finite_contact.py) uses OL-11 wet observations only for evaluation. [Plot script](../../scripts/plot_liu_finite_contact.py) displays the history.
- [OL-9 hold and ramp measurements](../../scripts/liu_hold_displacement.py) read the paired stress and displacement curves directly from the native Figure 3 JPEG. [Extracted hold and ramp values](ol9_hold.json).
- [GitHub Actions run and generated input decks, logs and histories](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50575880745), [run configuration](../../.github/workflows/liu-finite-contact.yml), [solver results](finite_contact.json), and [endpoint and trace scores](contact_scores.json). The plot script takes the run's finite_contact.csv and the repository's docs/ol11-flow/figure4_scoring.csv.
