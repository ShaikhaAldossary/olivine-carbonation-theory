# OL-11 permeability continuation — 21 December 2026

**Status: diagnostic only; neither accepted benchmark is replaced.** The accepted branch remains `shaikha/liu-assay-and-reversal` at `0106487a4f4b486819ce12831c37983ee79f026d`. The accepted actual solver run is [50723717917](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50723717917), source revision `6ed93cd21f2d3abc1fa257320652fcf6aced91ff`. This continuation works on a separate branch. No approved MOOSE source, parameter, proposal, dataset, or benchmark result is edited.

## Protected baseline and verified stopping point

Recomputed the original fixed scoring convention using the exact archived results and native Figure 3 JPEG (SHA256 `fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226`). All 30 prior protected metrics reproduce, with no regressions. A separate Git blob hash check verified 56 downloaded source and evidence files against the protected commit, with zero mismatches. The reactive step in the accepted OL-11 combined run is 0–218 h, 25 MPa applied load and 10 MPa mean pore pressure, 150 °C; subsequent cyclic loading is frozen reaction. Liu Table 2 gives 0.15% reactive strain measured from reactive inflow, and the baseline produces 0.1606836%. Figure 4 comparison retains the preceding water-stage datum (observed 0.02% added solely for alignment). The mechanical objective remains the proposal Task 2.1; Zhu intact wall motion is the separate Task 2.2, outside this narrow continuation.

| Observable | Experiment | Accepted MOOSE | Error |
|---|---:|---:|---:|
| OL11 reactive shortening (µm) | 7.350 | 7.873496 | 7.1224% |
| OL11 apparent final permeability (m²) | 2e-20 | 6.366960e-21 | 68.1652%, −0.497098 log10 |
| OL11 posttest magnesite estimate (g) | 0.5339834 | 0.367513 | 31.1752% |
| OL11 dry-to-wet travel reduction (µm) | 8.766557 | 8.520051 | 2.8119% |
| OL11 wet return span (µm) | 78.244792 | 78.491298 | 0.3150% |
| OL11 median wet width (µm) | 21.311475 | 22.136035 | 3.8691% |
| OL6 dry-to-wet travel reduction (µm) | 9.520 | 9.704473 | 1.9377% |
| OL6 wet return span (µm) | 84.910 | 84.725527 | 0.2173% |
| OL6 median wet width (µm) | 41.851230 | 42.302214 | 1.0776% |

The assay extrapolates the analyzed half disc to whole-disc mass and is not a measured live mineral history. The approved cyclic law is a retrospective effective model of the known load program, not an independently identified 3-D contact law. The full seven-reaction aqueous application, local activities, imposed pressure-step history, and spatial pore connectivity remain unresolved. OL5 constrains the donor response; OL6 and OL7 are test specimens; no wet-target coefficient refits are accepted.

## Mechanism and calculations

The actual archived deck sets relative_k = exp(-0.033118227017482446 mag), with mag in kg/m³ of reference mixture. Its mag_rate is 0.002253031880585401 * relative_k * active_dp. The same permeability feeds the reaction rate. The independent backward-Euler reconstruction matches all 513 reactive rows (max mag-density residual 2.96e-8 kg/m³ and relative permeability residual 2.18e-8). The frozen-contact scalar mechanics reconstruction matches the 1,257 archived MOOSE displacements to 7.1e-9 µm. These are numerical checks of this restricted reduced model.

Tested a net pore-volume closure, calibrated on OL5 Table 8: b = ln(k0/kf)/(1 - Vpf/Vpi) = 29.608758. The diagnostic combines carbonate volume and silica-equivalent volume minus dissolved host volume, using a silica-equivalent density assumption of 2200 kg/m³; new gamma = 0.02865988978. This is a hypothesis, not an adopted change to Foster's mechanics or a verified hydrate mineralogy.

At the frozen accepted mass, the alternate expression yields 1.99678e-20 m² (0.161% low), but when used in both hydraulic transport and reaction delivery it produces 7.35715e-21 m², 63.214% low, with magnesite 0.417453 g instead of 0.367513 g. New actual MOOSE solve [50959885187](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50959885187) reproduces the independent solution. It used eight elements, the same time rows and the frozen accepted cyclic schedules; the run used tighter deck-default nonlinear tolerances instead of the previous driver's CLI overrides; the checked displacement and flux agree with the scalar result. Compilation and the simulation succeeded; the final workflow reporting step failed because the runner could not write to the container-owned evidence directory. Its uploaded artifact was recovered, checksum verified, and the report and all scores recalculated locally. Max pressure change 0 Pa; force change 0.378 Pa; frozen post-flow magnesite remained unchanged in its own history; phase/host/silica and equal-opposite flux checks passed.

All six nominal OL11 reactive/central cyclic metrics improve, but eight protected out-of-window loading, unloading or width errors increase. OL6 was unchanged byte-for-byte. Therefore reject the candidate. A separate scalar gamma-only sweep (11 reduced ratios, 0.3–0.999) likewise has eight regressions in every case. The sweep is not eleven MOOSE solves. In addition, OL5's net-pore-volume calibration poorly transfers even when conditioned on measured pore loss: OL6 predicted k error −62.6%, OL7 +1403%, OL8 +1054%; OL11 −81.75%. A 36-case rounding/density sensitivity gives coupled OL11 k of 6.45e-21–8.71e-21 m² (not a confidence interval). Bulk pore volume is not sufficient to infer hydraulic connectivity.

The original law's exact terminal k could be achieved by a conditional average pressure difference near 95.2 kPa (linear assumed schedule averages 300 kPa), but with fixed closure that also lowers predicted magnesite by 13.48% to 0.317969 g. On 218 out of 319 readable Figure 4 k points, the original complete-capture law's implied cumulative pressure dose is lower than the model's minimum 40 kPa history, even with the prior ±2-pixel ordinate perturbation. So the pointwise curve mismatch cannot be corrected by only changing the unknown monotonically increasing pressure steps within those assumed endpoints. The pressure bounds and digitization are modeling assumptions, not recordings of actual OL11 steps.

## Inverse mass-neutral feasibility (not an accepted model)

Use the donor-derived gamma and choose an effective constant capture factor solely to keep the accepted *predicted* carbonate mass (not measured k/strain) at the end of reaction. The independent discrete calculation gives capture 0.3682897062 rather than 1.0. It reproduces the frozen-mass permeability and preserves the endpoint mechanical state and cyclic schedules. This identifies the coupling/identifiability issue but does not validate capture, chemistry, or the pore closure. The predicted magnesite remains 31.18% low. The time-dependent strain MAE rises slightly in the scalar trial (0.01684241 to 0.01687984 percentage points), so even this constructed probe does not pass a strict no-regression constraint on the entire shortening history.

OL5's advective-only estimate cannot establish this capture: optimistic brine proxy (640 mol/m³ bicarbonate plus 1236 mol/m³ dissolved CO2 pure-water surrogate), duration 90 h and maximum 1 MPa throughout require effective capture at least 0.727 to reproduce donor endpoints; linear pressure ramp would require 1.398. This is precisely why neither common retention nor complete capture is identifiable without diffusion and fluid data. Conversely the 319 digitized OL11 k observations, log-linear interpolation of gaps, and assumed concentration/pressure scenarios imply broad effective capture requirements (~0.053–0.738 matching assay), so 0.368 is not physically ruled out but is not independently established. Record this as an inverse feasibility example only, with no decision to adopt.

### New actual mass-neutral MOOSE solve

[GitHub Actions run 50960972068](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50960972068), commit `77bba3bab2c1d4456cf60d0b902df1e7a75fb39c`, completed successfully, including its summary and artifact upload. The same eight elements and solver CLI tolerances as the accepted driver were used. Both archived and new runs have exactly 1,257 output rows. The effective capture was selected by solving a backward-Euler inverse problem to retain the old predicted final carbonate inventory, with no use of observed OL11 final permeability in that calculation.

| Metric | Accepted | Inverse diagnostic |
|---|---:|---:|
| Final apparent k, m² | 6.366959976328e-21 | 1.996777177641e-20 |
| Relative k error | 68.1652% | 0.1611% |
| log10 k error | −0.497098 | −0.000700 |
| Shortening, µm | 7.873496032893 | 7.873496032893 |
| Wet span error | 0.3150443% | 0.3150443% |
| Dry-to-wet reduction error | 2.8118879% | 2.8118879% |
| Median wet loop width error | 3.8690857% | 3.8690857% |
| Protected cyclic regressions (30 metrics) | 0 | 0 |
| Figure 4 log-k MAE | 0.8098812 | 0.3218043 |
| Figure 4 cumulative strain MAE (pp) | 0.01684241 | 0.01687984 |
| Predicted magnesite, g | 0.367513184361 | 0.367513184361 |

Max difference between baseline and candidate top displacement is 0.007764 µm across all time rows (reactive interval), much smaller than the paper's nominal 0.1 µm LVDT accuracy; this does not establish a statistical uncertainty interval. The mass-neutral solve reproduces endpoint shortening and all protected cyclic metrics but **slightly worsens the full strain-history metric**, so it is not strictly regression-free across all quantities. Max pressure difference 0 Pa, force difference 0.000267 Pa; phase, stoichiometry, flux and unchanged post-flow mass checks passed. The independent scalar displacement solution matches the actual candidate to 1.04e-11 µm.

An exact mathematical source-preserving identity also exists: choose capture(m) = exp(-(gamma_old-gamma_new)*m), in which case the original and alternative hydraulic source terms are identical at each mineral inventory. On the 513 reactive rows that constructed capture decreases from 1 to 0.318862 and the source ratio differs from unity by at most 1.11e-15. This could preserve the entire numerical mechanical trajectory by construction but is an algebraic reparameterization, not a new validated physical law or proposed accepted result.

**Decision:** do not substitute either new candidate into the approved baseline. The second solve shows the potential size of an improvement when obstruction and delivery are separated, but does not independently establish the required capture or connected-pore exposure; the donor-volume proxy alone fails transfer. The model's 31.18% underprediction of assayed carbonate remains even when the permeability endpoint matches. No independent predictive claim for OL6/OL7 permeability or full aqueous chemistry is made.

## Next scientific evidence

Request the original differential-pressure step times, volumetric throughflow, inlet/effluent dissolved carbon, Mg and Si, and any spatial distribution or quantitative connected-pore observations from Liu et al. (2024). Independently constrain reaction delivery and hydraulic obstruction before re-solving; keep accepted OL11/OL6 mechanical histories and compare strain in percentage points and permeability in log10 separately, consistent with Draft 4. No new fracture, neural-network or reservoir model is introduced.

## Reproduction

Use the immutable baseline checkout in `audit_snapshot/`, next to this `diagnostic/` directory. Retrieve the final and prior original solver artifacts from [50723717917](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50723717917) (SHA256 `9bcb8da569e12aa980e751010305d3ca5da7fabff24e005bf8e7c8003041dcf0`) and [50579391140](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50579391140) (SHA256 `d4635f1d3ac85b69ec396a5608bb255c662edd6d3d8abb0084916c6ffe6e5fcf`). Save them in `audit_snapshot/artifacts/liu-assay-and-reversal.zip` and `liu-cyclic-transfer.zip`, extract to `audit_snapshot/solved` and `audit_snapshot/prior`. Extract original supplied Liu PDF page 8: `pdfimages -f 8 -l 8 -j Liu_2024_Dunite_Carbonation.pdf.pdf audit_snapshot/fig3`. Verify the first native JPEG hash given above. The original material and code are in the frozen repository tree; no raster redigitization method was changed. Use Python 3 with NumPy, SciPy and Pillow. Run from the parent directory:

```sh
python diagnostic/ol11_hydraulic_audit.py
python diagnostic/ol11_scalar_mechanics.py
python diagnostic/gamma_sweep.py
python diagnostic/mass_neutral_probe.py
python diagnostic/flow_history_identifiability.py
```

Retrieve the new isolated workflow artifact (ID 17505163367, SHA256 `ffe97cd391719a40d76c07e1be5cc96ccbecf3a570cbbe3c3f1503b01414f267`) to `diagnostic/ol11-isolated-permeability-diagnostic.zip`, extract to `diagnostic/moose_candidate`, then `python diagnostic/score_new_moose.py`. Retrieve the second workflow artifact (ID 17506374029, SHA256 `b82ea8e605cad15745cea7d2d0c0b0f128325c3b03b52486be802ef47b74be35`) to `diagnostic/ol11-mass-neutral-feasibility.zip`, extract to `diagnostic/mass_neutral_moose`, then `python diagnostic/score_mass_neutral_moose.py`. See the two exact workflow revisions for inputs and pinned runtime. The original workflow runner is Ubuntu 24.04 and the MOOSE runtime is the same digest as the accepted benchmark.

Source: Liu, Wolterbeek, & Spiers (2024), Tables 1–4, 7–8, Figs. 3–4 and Eq. (7), DOI 10.1016/j.ijrmms.2024.105886; Aldossary PhD Proposal Revised Draft 4 Task 2.1, Appendix B; repository sources referenced above.
