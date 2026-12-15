# Chapter 2 benchmark for the OL-11 carbonation response

The selected benchmark predicts a **9.04 µm reduction in external displacement increment** after reaction, compared with **8.77 µm** estimated from Liu et al., Figure 3d. Both increments refer to the right-hand branch over 80–140 MPa effective axial stress. The absolute difference in the reduction is 0.27 µm, or 3.08% of the observed reaction effect.

| Observable | Experimental estimate | MOOSE | Absolute relative error |
|---|---:|---:|---:|
| After-reaction external displacement increment | 78.24 µm | 77.97 µm | 0.35% |
| Inferred specimen increment | 15.84 µm | 15.57 µm | 1.70% |
| Reduction from the pre-reaction increment of 87.01 µm | 8.77 µm | 9.04 µm | 3.08% |

Errors use unrounded values. The second row assumes a common apparatus displacement of 62.40 µm across the interval. The reduction is an observable from a stress–displacement curve. It does not directly measure a mineral modulus.

## Model and calibration

The confined elastic column uses compressible grains, prescribed pore pressure and measured mineral and geometry inputs. The endpoint contact factor follows the empirical relation `c_after = c_before × (1 + β φ_mag)`. Here `φ_mag` is magnesite volume per unit bulk specimen volume, obtained from final dry mass, measured magnesite weight fraction, assumed magnesite density, bore area and end-of-flow height. This relation specifies endpoint frame properties. It does not describe reaction kinetics.

OL-6 alone sets β = 3.74739. OL-11 supplies its own pre-reaction calibration and measured post-reaction state. Its after-reaction displacement was excluded from coefficient estimation, although the observation was known during model selection. The comparison is a retrospective cross-specimen test. End-of-flow geometry approximates the state after the intervening compaction hold.

## Reproduction

The tested computational revision is `a48566b6071e899b92e345122f01538b8c476c8e`. The workflow records the container digest, builds the application and runs the driver. Use the pinned revision for exact reproduction.

- [Benchmark driver](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/blob/a48566b6071e899b92e345122f01538b8c476c8e/scripts/carbonate_contacts.py) computes magnesite volume, calibrates β, predicts the endpoint response and checks laboratory dry mass.
- [Shared equilibrium and input functions](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/blob/a48566b6071e899b92e345122f01538b8c476c8e/scripts/contact_transfer.py) provide specimen inputs, mass-consistent state initialization and the independent confined equilibrium solution.
- [MOOSE input generator and solver checks](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/blob/a48566b6071e899b92e345122f01538b8c476c8e/scripts/run_ol11_minerals.py) assemble the mineral, force and pressure equations and check phase masses and boundary conditions.
- [Figure 3d digitization](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/blob/a48566b6071e899b92e345122f01538b8c476c8e/scripts/digitize_ol6_transfer.py) identifies visible branch positions in the native figure and evaluates sensitivity to trace selection.
- [Workflow at the tested revision](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/blob/a48566b6071e899b92e345122f01538b8c476c8e/.github/workflows/chapter2-consolidation.yml) gives the exact build and invocation.
- [Completed MOOSE run](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/49456551662) records an OL-11 external increment of 77.97471915125101 µm. The same driver checks force, pressure, mass and agreement with scalar equilibrium.

## Precision and scope

Matching only stress rows visible in both stages gives a specimen error of −4.20%. Across six combinations of digitization and slope estimation, signed specimen error ranged from −10.76% to +14.47%. These are sensitivity checks, not confidence intervals. The nominal residual is smaller than the extraction sensitivity, so further tuning to this figure cannot establish greater predictive accuracy.

The same relation misses the large left-branch change in OL-10 and the direction of a small OL-15 change in a different stress interval. Full-cycle hysteresis, apparatus calibration and the physical origin of the contact change remain unresolved.

Source: Liu, Wolterbeek & Spiers (2024), *Volumetric response and permeability evolution during carbonation of crushed peridotite under controlled stress-pressure-temperature conditions*, Figure 3d and Tables 1, 3 and 8. [DOI](https://doi.org/10.1016/j.ijrmms.2024.105886)
