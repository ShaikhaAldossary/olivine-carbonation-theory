# Liu Task 2.1 · Transfer of high-load contact stiffening

**OL-11’s reacted unloading travel over 140→80 MPa effective stress is 78.67 µm in MOOSE and 78.24 µm in the experiment.** The predicted reduction from the dry travel is 8.34 µm against 8.77 µm. The new stiffness and creep parameters came from OL-9. The independently held-out OL-6 case was evaluated before OL-11. OL-11’s bulk shortening and permeability were scored separately.

## Benchmark results

| Observable | Liu | Simulation | Error |
|---|---:|---:|---:|
| OL-11 reacted unloading span | 78.24 µm | 78.67 µm | 0.55% |
| OL-11 reduction from its dry 87.01 µm span | 8.77 µm | 8.34 µm | 4.87% |
| OL-6 reacted unloading span | 84.91 µm | 83.01 µm | 2.23% |
| OL-6 reduction from its dry 94.43 µm span | 9.52 µm | 11.42 µm | 19.92% |
| OL-11 reactive axial shortening | 7.35 µm | 7.87 µm | 7.1%, +0.0107 percentage point strain |
| OL-11 terminal apparent permeability | 2.00 × 10⁻²⁰ m² | 6.37 × 10⁻²¹ m² | 68.2% low, −0.497 log₁₀ decades |
| OL-11 final inferred magnesite mass | 0.534 g | 0.368 g | 31.2% low |

Unloading travel is the external piston displacement change over 60 MPa, including the frame. The denominator for the stiffness-change error is the observed reduction in this travel. These two errors answer different questions. The OL-6 calculation uses its measured carbonate inventory to condition the two-phase skeleton. The OL-11 calculation uses its own forward carbonate prediction. Earlier reactive shortening in OL-11 is dominated by the [independently transferred series contact motion](../liu-contact-transfer/README.md).

![OL-9 hold calibration and OL-11 curve-shape comparison](hold_and_return.svg)

## The contact contribution

Draft 4, Objective 2, uses dry loading to constrain frame compliance and asks whether the model predicts the slope on a comparable reacted return. It also requires reporting unexplained hysteresis and irreversible shortening separately. OL-11 remains the CO₂-water case. OL-5 supplies the earlier brine calibration and OL-6 remains a transfer check. OL-11 outcomes were known from prior work, so the comparison is retrospective. Using OL-9's bicarbonate high-load cycle to investigate history dependence is an additional diagnostic within the Liu experiment. Its results apply to this laterally confined protocol.

Liu Fig. 3a,c gives paired stress and displacement signals for OL-9. Reading simultaneous time columns gave **84.21 µm** on the dry Step II return, **80.73 µm** on the first wet Step VII return and **77.67 µm** on the final Step VIII return. Both wet slopes use effective stress equal to the plotted axial load minus 10 MPa. The much larger ≈159 µm travel on the first wet **loading** ramp contains irreversible deformation. Using that loading slope as the initial elastic stiffness would overstate the gain.

The 367 readable OL-9 displacements between 2% and 98% of the one-hour 250 MPa hold were fitted with a free vertical origin and logarithmic creep. The time scale is 0.0248 h (1.49 min), and the full-hour amplitude extrapolated to the two ends is 53.84 µm (fit RMSE 0.73 µm). The earlier direct **32.6 µm** difference compares the interior 5–10% and 90–95% median windows. These measurements cover different portions of a steep early change. Creep is an empirical fit only on the measured hold. Its amplitude transfers by initial height. The resulting OL-11 hold movement of 53.22 µm is **unscored** because a time-resolved OL-11 hold is unavailable here.

Let $D_d$ and $D_w$ denote OL-9’s dry and final wet spans, $H_9$ its height, and $D_f$ the 62.4 µm of frame motion estimated from 1.04 µm/MPa. In consistent SI units the additional confined modulus is $E_c=(60\,\mathrm{MPa})H_9[(D_w-D_f)^{-1}-(D_d-D_f)^{-1}]=5.84$ GPa. The independently calibrated rise during the hold is $h(t)=\log(1+t/\tau)/\log(1+1\,\mathrm{h}/\tau)$, frozen at one afterwards. In the confined MOOSE column the added axial first Piola stress is $h E_c(F_{xx}-F_*)$, with $F_*$ supplied by the calculated stretch when the high-load hold begins. It transmits no incremental stress at activation. The compressible host and newly formed magnesite retain their constitutive equations. The creep displacement enters through a series contact. The stiffness term enters the momentum equation. Neither is used to change pore clogging. This protocol-specific law does not assign the entire donor stiffness difference uniquely to creep. Cementation, reaction and repeated loading are confounded.

## What the evidence resolves

- **Unloading shape.** An independent read of the solid grey OL-11 return in Figure 3d gives 77.99 µm per 60 MPa. After a single displacement-origin alignment near 100 MPa, the mean absolute return-curve discrepancy is 0.43 µm across 80–140 MPa, 1.38 µm on the 65–80 MPa band and 2.62 µm on the 140–190 MPa band. The alignment assesses shape and excludes an absolute origin test. Across common 80–140 MPa rows, median measured separation of loading and unloading is 21.31 µm. The simulated post-hold elastic branches coincide. The result supports the return stiffness. Complete loop behavior remains unresolved.
- **Donor reading and stage matter.** Re-estimating gain with the first wet unloading gives 82.31 µm on OL-11. Independently digitizing the OL-9 dry and wet curves directly in panel 3d gives 83.09 and 80.01 µm and transfers to 82.41 µm. The dry dash-dot curve is intermittent and the wet trace crosses other curves. The alternative readings retain improved stiffness while making the specific sub-percent agreement sensitive to the chosen measurement. Varying assumed frame compliance jointly from 0.94 to 1.14 µm/MPa gives 78.38–78.82 µm for the primary OL-11 calculation. These variations are deterministic sensitivities.
- **What it means for contacts to carry load.** The successful branch contributes a tensile-signed *increment* on unloading from its formation configuration. An independent compression-only spring with zero preload opens and gives 86.66 µm. A spring merely touching at peak load cannot generate the observed stiffness. Assigning the new contacts a share of the existing compressive load, proportional to their share of the tangent modulus, gives an initial 76.5 MPa compressive load share in this equivalent one-dimensional model. Relieving the host by the same amount preserves total stress. The contacts then retain about 44.5 MPa at 140 MPa effective stress and 25.1 MPa at 80 MPa. This admissible decomposition reproduces the primary unloading span in the scalar check. The load share is a modeling assumption. The experiment did not measure internal contact forces. Neither this check nor the unloading slope establishes a unique microscopic mechanism.
- **Numerics.** The fine and coarse MOOSE hold schedules used 32 and 8 subintervals. Their reacted unloading spans agreed within 0.002 µm. A separate scalar traction-balance solution reproduced the MOOSE spans for OL-9, OL-6 and OL-11 to within 0.006 µm. Checks covered the reference stretch, peak traction, fixed pore pressure, frozen masses after flow, displacement at activation and the zero-added-modulus limit.

## Reproduce

- [Prespecified protocol](protocol.md), [Liu et al. paper](https://doi.org/10.1016/j.ijrmms.2024.105886), particularly Figures 3–4 and Tables 1–3 and 8.
- [OL-9 time-series extraction and calibration](../../scripts/liu_ol9_history.py) and [calibration values](../../data/liu-hold-history/ol9_history_calibration.json). [Independent stress-displacement panel reading](../../scripts/liu_history_crosscheck.py) tests the donor’s digitization sensitivity. Both extract from the native page JPEG with a checksum.
- [MOOSE axial contact material](../../moose_app/src/materials/ADConfinedContactHistory.C) and [experiment driver](../../scripts/liu_hold_history.py). The driver builds the controls, executes the OL-9 and OL-6 checks, and replays OL-11 with the original chemical and pressure inputs.
- [Independent equilibrium and preload checks](../../scripts/check_history_equilibrium.py), [OL-11 loop digitization and shape scoring](../../scripts/liu_wet_return_shape.py), and [plot script](../../scripts/plot_liu_hold_history.py).
- [Completed GitHub Actions run](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50577226506) contains the input decks, raw histories and solver logs. [Donor and OL-6 output](donor_history.json), [OL-11 output](ol11_history.json), [equilibrium and sensitivity results](equilibrium_check.json), [direct curve measurements](wet_return_shape.json).
