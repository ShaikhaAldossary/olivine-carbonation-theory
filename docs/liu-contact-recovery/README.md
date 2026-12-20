# OL-6 and OL-11 contact-recovery test

The candidate model improves the OL-11 change in unloading travel and the OL-6 wet loop width, but it overpredicts OL-11's wet loop width. Keep it as a diagnostic alongside the existing Chapter 2 benchmark. Every new MOOSE number below comes from the same contact law, donor calibration and set of loading assumptions. The calibration protocol was committed before scoring the targets. This is a retrospective analysis of previously studied specimens.

| Measurement over 80–140 MPa effective stress | Liu | MOOSE | Absolute percentage error |
|---|---:|---:|---:|
| OL-11 dry-to-wet decrease in unloading travel | 8.77 µm | 9.06 µm | 3.39% |
| OL-6 median wet loop width | 41.85 µm | 45.69 µm | 9.16% |
| OL-11 median wet loop width | 21.31 µm | 34.49 µm | 61.84% |
| OL-11 wet unloading travel | 78.24 µm | 77.95 µm | 0.38% |
| OL-6 dry-to-wet decrease in unloading travel | 9.52 µm | 12.18 µm | 27.89% |
| OL-6 wet unloading travel | 84.91 µm | 82.25 µm | 3.13% |

The earlier cyclic calculation gave errors of 20.13% for the OL-11 travel change, 30.79% for the OL-6 width, and 3.87% for the OL-11 width. The primary equilibrium calculation gave 4.87% for the OL-11 change and 19.92% for the OL-6 change. Its branches coincide. For the OL-11 change the error magnitude falls from 0.43 to 0.30 µm relative to that primary calculation. These errors depend on the digitized or derived reference measurements. The nominal width estimator uses a uniform 2 MPa simulation grid and the published-curve median. On the exact readable experimental stress rows the new width errors are 9.13% (OL-6, 38 points) and 61.81% (OL-11, 73 points).

## What the measured recovery constrains

The published Figure 3a,c pressure and piston histories for OL-9 resolve a small continued displacement during the lower hold. A delay parameter set from loop width alone can overpredict that recovery. The new calculation fits OL-9's dry and wet low-hold traces and their central unloading spans. It assigns the remaining separation to a population of internal contacts which change configuration across distinct pressure thresholds. The population switches smoothly, consistent with the measured curves. The paper does not resolve individual contact motion.

For a prescribed effective stress p in MPa, a filtered stress q approaches p with time constant τ. In the linear calibration the specimen travel is C p + B(q−p) + A s, with compliance C, delayed fraction B/C, contact stroke A and switched fraction s. The apparatus contributes 1.04 µm/MPa separately. The switch-up thresholds span the top quarter of the excursion and switch-down thresholds its bottom quarter. The post-hold stress and displacement are continuous at activation. The wet donor fit gives a 3.17-minute delay and a delayed fraction of 0.49, with about 0.62 µm low-hold root-mean-square error after allowing a common origin. The dry fit gives 1.68 minutes and 0.49. These are effective cycle parameters. The lower hold was used in calibration. Independent OL-9 shoulder intervals give wet width mean absolute errors of about 6.0–6.7 µm.

On a target specimen the pre-reaction span and width set its dry equilibrium compliance and dry residual stroke. The donor transfers the added equilibrium stiffness, the wet delay and the wet/dry ratio of residual stroke expressed in stress units. The measured OL-6 and OL-11 wet displacements enter only at scoring. The OL-6 prior column uses its measured carbonate inventory. The OL-11 prior column uses its forward-predicted carbonate inventory. Each target uses nominal 25 MPa/min ramps, 10 MPa pore pressure and an assumed 10-minute lower hold.

MOOSE solves the compressible mineral and high-load contact column with the transferred post-hold tangent. For this stress-controlled one-dimensional test the contact in series sees the imposed traction, so its displacement is computed from the pressure history and applied at the moving end support. That displacement depends only on model state and load. A prescribed experimental piston-displacement history would invalidate this test. The reduced contact boundary requires a separate generalization for arbitrary multidimensional stress paths.

## Why a common rescaling cannot fix both widths

After removing calculated delayed recovery, the stroke implied by OL-6's measured wet gap is 20.54 µm versus 24.36 µm predicted. For OL-11 it is 4.61 µm versus 17.79 µm predicted. With the other coefficients fixed, putting each width within 10% requires a common stroke multiplier between 0.67 and 1.01 for OL-6 and between 0.14 and 0.38 for OL-11. Those intervals do not overlap. This is an inverse diagnostic only. It does not identify a unique microscopic cause or supply target-specific coefficients for the model.

Excluding two or four additional pixel columns at either end of each donor hold gives 42.73–45.69 µm for OL-6 width and 31.91–34.49 µm for OL-11 width across all three windows. The nominal comparison uses the prespecified untrimmed fit. Re-reading paired OL-9 dry and wet unloading slopes with the previously defined mask and interval variants gives an OL-11 travel change of 9.06–10.65 µm. The candidate beats the primary model on this observable in three of nine matched donor readings. OL-6 width stays within 45.12–46.69 µm across those readings. These ranges are deterministic sensitivities.

Liu's Table 3 reports 7.16 wt% magnesite for OL-9, while Table 4 lacks a final whole-specimen mass. The earlier donor stiffness calculation used an olivine-only mineral column. As a separate sensitivity, closing its mass under olivine removal and magnesite addition gives 0.254 g magnesite. Correcting the donor's mineral-only tangent under this restricted mass assumption shifts the predicted widths to 46.13 µm for OL-6 and 34.80 µm for OL-11. It does not remove the loss of transferability. Bulk assays do not measure the fraction of sliding contacts bonded by carbonate.

## Checks and reproduction

The dedicated [GitHub Actions run](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50585037181) builds the project application in the pinned MOOSE image and replays the archived pre-hold histories. Each specimen has a zero-contact-change control and coarse/fine pressure ramps. The largest pointwise difference from an independently coded scalar traction balance was 4e-10 µm. The controls recover the previous equilibrium spans and give zero loop width. All six cases test force and pore pressure, and the pre-hold displacement and matrix mass. The OL-11 checks also revisit the end of reactive flow. No new hydraulic mechanism is used.

- [Protocol](protocol.md) and [Liu et al. (2024)](https://doi.org/10.1016/j.ijrmms.2024.105886), particularly Figure 3 and Tables 2–4.
- [Donor calibration and transfer](../../scripts/liu_contact_memory.py) extracts low-hold motion and estimates the delayed fraction, equilibrium stiffness and residual stroke. [Frozen inputs](../../data/liu-contact-recovery/contact_memory_calibration.json).
- [MOOSE driver](../../scripts/run_liu_contact_memory.py) constructs the prescribed stress history and series-contact displacement, runs the column and scores both wet branches. [Solver results](contact_memory_results.json).
- [Independent traction balance](../../scripts/check_liu_contact_memory.py) checks the numerical solution and sensitivity to donor hold windows. [Verification and scores](contact_memory_check.json).
- [Same-pressure width check](../../scripts/audit_liu_contact_width.py) also isolates the contact stroke and tests the OL-9 inventory assumption. [Audit results](contact_width_audit.json).
- [Donor slope-reading sensitivity](../../scripts/liu_contact_reading_sensitivity.py) propagates paired slope estimates without changing the transfer rule. [Outputs](donor_reading_sensitivity.json).
