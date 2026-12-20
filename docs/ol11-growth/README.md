# Liu Task 2.1 — magnesite appearance and growth under confinement

## Finding

A zero-mass magnesite branch can enter the confined, compressible-solid calculation continuously. In the controlled equilibrium test it appears above saturation, loses some mass under increased compression, vanishes on undersaturation and reappears. In the experimental replay, putting all predicted carbonate into the load-bearing skeleton gives 5.16 µm of combined shortening against 7.35 µm observed. The specimen’s unloading response stiffens by much less than Liu measured. Treat OL-11 as a partial benchmark.

## What was tested

Draft 4, Objective 2 and Appendix B, identify a positive-reference-fraction restriction and require testing the constrained-growth condition before proposing a separate crystal-contact law. In Foster’s general finite-deformation formulation, §5.10, Eqs. 279–282, write the compression-positive mean of the **single-prime partial Cauchy stress of the forming phase** as $p_B=-\mathrm{tr}(\sigma'_B)/3$. At common temperature and zero transfer-work offset the molar affinity is $A=RT\ln\Omega-V_Bp_B$. For existing magnesite, reversible equilibrium requires $\Omega_{eq}=\exp(V_B p_B/RT)$. Here $V_B=M_B/\bar\rho_B$ uses the current compressible mineral density. The computation outputs that phase’s stress contribution directly. No crystallization pressure is added again as traction. The 25 MPa total axial stress and the 10 MPa pore pressure enter the mechanical problem through its boundary conditions.

**Extension at zero mass.** The matched logarithmic grain equation contains the allocated bulk modulus divided by reference solid fraction. On the incipient branch, both vanish while their ratio retains a finite, explicitly chosen value. We set this ratio and the phase shear modulus from the same dry-calibrated contact factor and grain constants as the positive branch. This is an additional constitutive assumption, not a result derived from the experimental assay. The branch inherits the common deformation reference. Its partial stress and contribution to the aggregate Biot correction are zero whenever its current fraction is zero. Density is available as an intensive property in this limit. The original positive-reference branch remains available. New material carries load immediately in this limiting case. At exact absence the single-prime partial stress vanishes with phase fraction. The implemented onset threshold is therefore Ω = 1 even when the host is externally loaded. A finite pressure required at a particular nascent crystal surface would require contact or interfacial information. Neither crystal nucleation barriers nor the geometry of contact with an opposing pore wall is determined by this rule.

**Controlled equilibrium test.** An ideal buffered-solvent reference cell at 423.15 K has equal available Mg and carbonate inventories, in neutral pairs. Their normalized ion activity product is $\Omega=(n_{aq}/n_*)^2$, with synthetic scale $n_* = 300$ mol/m³ of reference mixture. Total available pairs are varied as a prescribed external inventory. At each state the solid inventory is nonnegative, the net precipitation affinity is nonpositive and their product vanishes. If solid is present, $n_{aq}=n_*\sqrt{\Omega_{eq}}$; below saturation all available pairs remain dissolved. The solver’s signed auxiliary coordinate can be negative in the inactive state; its positive part alone contributes mineral mass or stress. Mg and carbon each balance between the aqueous and solid inventory. This is an equilibrium specialization for verification. It neither prescribes a precipitation rate nor reconstructs OL-11 solution activities or its full seven-reaction network.

| State | Solid MgCO₃, mol/m³ reference | Ω | Ω at equilibrium |
|---|---:|---:|---:|
| Initially absent, undersaturated | 0.00000 | 0.6400000 | 1.0000000 |
| At saturation | 0.00000 | 1.0000000 | 1.0000000 |
| Precipitated, 25 MPa axial load | 299.90575 | 1.0006284 | 1.0006284 |
| Same inventory, 55 MPa verification load | 299.71044 | 1.0019313 | 1.0019313 |
| Returned to 25 MPa | 299.90575 | 1.0006284 | 1.0006284 |
| Dissolved to zero | 0.00000 | 0.6400000 | 1.0000000 |
| Reappeared | 299.90575 | 1.0006284 | 1.0006284 |

The 55 MPa total load perturbs the verification cell only. The original OL-11 reactive interval uses 25 MPa. The equilibrium tests use one versus four elements and load increments of 0.25 versus 0.125 in pseudo-time. Along the refined sequence the maximum logarithmic complementarity residual is 6.7e-14. The [independent scalar solver](../../scripts/liu_growth_reference.py) solves for mineral mass with a bracketed root, solves the grain and traction equations separately, and integrates over the axial pressure gradient for comparison with the MOOSE flow replay.

## Threshold under Liu loading

Conditioning on Liu’s post-test dry mass, magnesite assay, reported average grain density and a fully load-bearing aggregate yields **1.076 MPa** of magnesite mean partial compression and **Ωeq = 1.00863** at 150 °C, 25 MPa axial load and 10 MPa uniform pore pressure. The tabled magnesite mass is extrapolated from the analyzed half of the disc. This endpoint is a mechanical interpretation at fixed phase inventory. It cannot establish the supersaturation at first precipitation, crystal-scale contact pressure or whether a particular pore wall was loaded. In the separate reactive replay, its own predicted mineral mass gives mean Ωeq = 1.00636 at the end of flow. The paper documents carbonate formation, but provides no time-resolved local Mg/carbonate ion activities to compare with these thresholds. No wet observation sets either the dry contact calibration or the synthetic solution controls.

## Mechanical effect on the conditional OL-11 replay

The replay uses the earlier flow inputs, carbonate supply, host loss, silica-equivalent bookkeeping and OL-5-calibrated series settlement. It projects the computed carbonate inventory onto the initially absent, compressible load-bearing magnesite branch; silica remains mechanically passive. It does **not** assume the synthetic cell’s solution inventory applies to the specimen. The supply law is unchanged, so publication of a growth threshold does not turn this replay into a coupled aqueous-chemistry forecast. Both mesh endpoints are tracked. At the end of reactive flow the reaction is frozen, the pressure gradient is removed, and total load is cycled through 250 MPa at 10 MPa pore pressure. The effective 140→80 MPa unloading segment uses the same apparatus correction of 1.04 µm/MPa as the dry comparison. The loading steps after flow are quasistatic and elastic; real time-dependent compaction during the experimental reloading cannot be inferred from them.

| Observable | Liu | MOOSE | Difference |
|---|---:|---:|---:|
| Reactive shortening, µm | 7.35 | 5.16 | -2.19 µm |
| Reactive axial strain, % | 0.150 | 0.1053 | -0.0447 percentage points |
| Reacted unloading travel, µm | 78.24 | 86.66 | +8.42 µm |
| Wet minus dry unloading travel, µm | −8.77 | -0.35 | +8.42 µm |
| Final apparent permeability, m² | 2.00 × 10⁻²⁰ | 6.37e-21 | -0.497 decades |

The reactive piston displacement comprises 5.247 µm of prescribed contact settlement and -0.088 µm of meshed-column shortening (negative means expansion). Holding the same carbon delivery, the fully load-bearing case reduces predicted combined shortening relative to the earlier 5.84 µm comparison. Identical modeled carbonate delivery and the same hydraulic law explain the unchanged permeability score. The verified appearance rule gives access to a missing mechanical phase, but it does not explain irreversible contact-scale compaction or the full measured change in unloading stiffness.

[Liu et al. (2024), §§2.1–2.2 and 3, Tables 1–3, 7–8, Figures 3d and 4](https://doi.org/10.1016/j.ijrmms.2024.105886)

## Reproduce and inspect

- [Constitutive implementation](../../moose_app/src/materials/ADLogarithmicMinerals.C) and [growth verification](../../scripts/liu_magnesite_appearance.py). The latter also evaluates the assay-conditioned endpoint.
- [OL-11 reactive-flow replay and postreaction unloading](../../scripts/liu_load_bearing_product.py), [original inputs and results](../ol11-flow/README.md), and [prior fixed-state comparison](../ol11-flow-audit/proposal-mechanics.md).
- [Equilibrium results](growth_results.json), [replay results](reactive_active_results.json), and [independent numerical check](reference-check.json).
- [Completed MOOSE run with the generated decks and output histories](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50574451980) and [pinned build and run instructions](../../.github/workflows/liu-growth.yml).

To repeat the independent check, run the reference script with the two result JSON files (growth first) and the original `docs/ol11-flow/ol11-refined.zip`.
