# Liu Task 2.1 · Predicting branch separation from a dry cycle

**Result.** A dry-calibrated axial relaxation time predicts a median OL-11 wet loop width of **22.14 µm**, compared with **21.31 µm** digitized from Liu Figure 3d. At the nominal laboratory loading rate, the predicted unloading travel across 80–140 MPa is **76.48 µm** against 78.24 µm. These are two measurements of the same run. Reactive-flow shortening remains 7.87 µm against 7.35 µm. Additional carbon supply in a separate reduced transport test improved magnesite mass in some cases while worsening the permeability prediction.

![OL-11 reacted loading, unloading and branch separation](ol11_cycle.svg)

## Mechanical evidence

| Specimen | Observed width, µm | MOOSE width, µm | Width error | Observed unloading span, µm | MOOSE span, µm |
|---|---:|---:|---:|---:|---:|
| OL-9 | 43.30 | 27.65 | 36.1% | 77.67 | 70.31 |
| OL-6 | 41.85 | 28.96 | 30.8% | 84.91 | 79.79 |
| OL-11 | 21.31 | 22.14 | 3.9% | 78.24 | 76.48 |

The width is the median unloading minus loading displacement at the same effective stress over 80–140 MPa. The unloading span is piston travel from 140 to 80 MPa. A linear frame contribution of 1.04 µm/MPa is included in the spans and cancels in the widths. OL-11's dry-to-reacted reduction in travel is 10.53 µm against 8.77 µm, a 20.1% error. Its total reacted span error is 2.3%. The earlier [equilibrium contact-stiffening test](../liu-hold-history/README.md) remains a separate stiffness comparison. Its slope score cannot be combined with this run's width.

Both limbs were also evaluated against all 73 readable paired OL-11 rows, using one constant displacement shift near 100 MPa on unloading. Mean absolute loading and unloading discrepancies are 1.09 and 0.68 µm. On exactly the same measured stress rows, the simulated median width is 22.15 µm. The middle half of the digitized widths spans 20.90–21.72 µm, which describes variation across stress levels. Width requires no displacement shift. Its mean absolute pointwise discrepancy is 0.85 µm. The zero-viscosity control gives 0.00 µm median separation. Median width and pointwise error measure different aspects of the loop.

## What was calibrated

OL-9 dry and wet data were extracted by pairing the blue total-stress and black piston-displacement traces at common time columns in Figure 3a,c, then interpolating the two limbs to common effective stresses. OL-6 and OL-11 dry inputs are the dash-dot vacuum curves in Figure 3d. The recovered dry widths were 41.52, 46.00 and 34.05 µm for OL-9, OL-6 and OL-11, respectively. The small color-mask and guide-window variations in the [input file](../../data/liu-cyclic-transfer/cycle_inputs.json) describe extraction sensitivity. They do not measure experimental repeatability.

For the primary transfer, each specimen's dry mid-cycle width fixes a relaxation time using its dry frame-corrected unloading compliance, a first-order linear delay, and a nominal 25 MPa/min ramp. The smaller positive root is used when more than one time could generate the same dry width. The wet viscosity is the time multiplied by the equilibrium confined modulus from the existing wet-column simulation. This changes the axial first Piola stress by an amount proportional to the rate of axial stretch after the high-load hold. It introduces positive viscous dissipation and preserves the previously calibrated reactive-flow and hold behavior. The relaxation time inferred for OL-11 is 1.85 min. OL-9 still sets the existing equilibrium contact gain in the primary simulation. OL-6's elastic state uses its measured mineral inventory, whereas OL-11's uses the prior forward inventory. No OL-11 wet measurement was used to choose the lag, modulus or stabilization time. This investigation is retrospective.

The solver now resolves a first unload from 250 to 13.7 MPa total axial stress, a 10-minute low-load stabilization and one reload and unload at 10 MPa pore pressure. The preceding hold is already represented by the calibrated creep law. The new term is active only subsequently. The duration of the low-load stabilization is an assumption from the representative OL-9 record. The available data do not establish a viscosity under general loading, distinguish rate-dependent dissipation from grain-contact friction, or validate the whole loop outside the scored interval.

## Interpretation for Chapter 2

The model captures OL-11's separation between loading and unloading in the central stress interval. The same law underpredicts the measured width on OL-6 by 30.8% and on OL-9 by 36.1%. The lower-load hold on OL-9 provides an independent check. Driving the primary law with OL-9's recorded pressure gives 13.71 µm of displacement recovery against 5.93 µm measured. The time-dependent response can therefore account for much of the OL-11 loop, but the donor evidence limits a physical interpretation based on recoverable delay alone. Permanent rearrangement or sliding of grain contacts remains a candidate. The low-load pressure history was recorded for OL-9. OL-11 was scored using the published nominal loading programme and an assumed 10-minute stabilization.

[Investigation of the recorded stress, recovery and hydraulic discrepancy](investigation.md) · [OL-11 simulated branches](OL11_branches.csv) · [MOOSE output summary](cycle_results.json)

## Scope and reproducibility

Chapter 2 Task 2.1 calls for separate scores for irreversible shortening, unloading stiffness, hysteresis and apparent permeability. Preserve the successful shortening and report the finite-rate loop and its slope together. The primary MOOSE flow still gives 6.37 × 10⁻²¹ m² and 0.368 g. The reduced diffusion study is a diagnosis and supplies no validated replacement for those predictions.

- [Liu et al. (2024)](https://doi.org/10.1016/j.ijrmms.2024.105886), Figures 3–4 and Tables 1–3 and 8. [Transfer protocol](protocol.md).
- [Digitizing and dry inputs](../../scripts/liu_cycle_inputs.py), [dry relaxation-time calculation](../../scripts/liu_lag_time.py), [joint fit](../../scripts/liu_joint_lag.py).
- [Axial viscous material](../../moose_app/src/materials/ADConfinedCycleLag.C) and [MOOSE experiment driver](../../scripts/liu_cycle_transfer.py). [Completed GitHub Actions run, decks and raw histories](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50579391140).
- [Evaluation script](../../scripts/score_liu_cycle_transfer.py), [scores](cycle_scores.json), [independent cycle check](../../scripts/verify_liu_cycle.py) and [check results](independent_cycle_check.json). [Plot script](../../scripts/plot_liu_cycle_transfer.py).
- [Diffusive-carbon and connected-pore calculation](../../scripts/liu_diffusion_partition.py) and [transport results](transport_partition.json).
