# OL-11 candidate comparison with OL-6 as a transfer test

**Decision. Keep the existing stiffness benchmark and its separate cyclic comparison.** Among the new MOOSE runs, the model that preserves each specimen's dry relaxation time gives OL-11 a dry-to-wet unloading travel change of 8.48 µm against 8.77 µm. It gives OL-6 a wet loop width of 29.63 µm against 41.85 µm. Both errors improve relative to the retained cyclic run. Its OL-11 wet width is 22.53 µm against 21.31 µm, and the loading branch matches less closely. The new run therefore fails the requested condition for replacing an existing benchmark.

## Comparisons

Absolute percentage differences use the same published-figure targets as the preceding work. Each row represents one model with the same transfer rule applied to both specimens. The primary stiffness benchmark uses the dry-to-reacted decrease in piston travel over 140–80 MPa as the experimental indicator of stiffening. Width is the median difference between loading and unloading at matched effective stress. These have different denominators. The retained cyclic and earlier joint runs refer to their archived grids. The new models and the additional original control use 0.25 MPa increments. See [machine-readable comparisons](rate_comparison.json) for physical displacements, aligned branch errors and refinement.

| Model | OL-11 travel-change error | OL-11 width error | OL-11 wet-travel error | OL-6 width error | OL-6 travel-change error |
|---|---:|---:|---:|---:|---:|
| Primary equilibrium stiffness | 4.87% | 100.00% | 0.55% | 100.00% | 19.92% |
| Retained cyclic | 20.13% | 3.87% | 2.26% | 30.79% | 53.73% |
| Retained cyclic, common fine grid | 19.82% | 4.15% | 2.22% | 30.38% | 52.89% |
| Earlier joint calibration | 36.58% | 75.58% | 4.10% | 19.16% | 19.24% |
| Earlier contact recovery | 3.39% | 61.84% | 0.38% | 9.16% | 27.89% |
| New, fixed viscosity | 2.77% | 40.00% | 0.31% | 60.83% | 30.50% |
| New, fixed relaxation time | 3.29% | 5.73% | 0.37% | 29.20% | 25.45% |

![Measured and predicted wet widths in the two specimens](wet_width_comparison.svg)

For the new fixed-time model, average OL-11 loading and unloading displacement errors on the 73 paired experimental rows are 1.26 and 0.40 µm. The original archived values are 1.09 and 0.68 µm, respectively. A single shift aligns both branches near 100 MPa on unloading. It has no effect on width. No OL-6 or OL-11 wet displacement is used to calibrate the tested transfer rules. The target results were known from previous work, so this is a retrospective comparison.

## What changed in the calculation

The earlier cyclic calculation introduced a relaxation time while retaining stiffness inferred from a finite-rate unloading measurement. Loading rate also affects that observed slope. The new procedure uses each specimen's dry span and width jointly to infer its equilibrium mineral stiffness scale and axial viscosity in the nonlinear confined column. OL-9 supplies its actual pressure history in Figure 3a,c. The other specimens use the nominal pressure path, including 25 MPa/min and a 10-minute low dwell. Dry calibration subdivides that dwell to resolve delayed recovery. The OL-9 unloading calibration applies the published-figure digitizer's median pairwise slope estimator to the simulated travel at the same measured stresses. The OL-6 and OL-11 dry fits use the readable dry-return stresses and the archived dry span targets. The target wet scores retain the earlier 140-to-80 MPa endpoint span and width definitions.

Two hypotheses transfer a dry dashpot to the wet experiment. One preserves the axial viscosity. The other preserves its characteristic time, setting wet viscosity proportional to the wet equilibrium secant modulus. For each hypothesis OL-9's wet return span alone sets one added equilibrium contact modulus, which is transferred in Pa to the other specimens. The dry calibration, compressible mineral mechanics and post-hold stress reference remain common. OL-6 uses its assayed carbonate amount; OL-11 uses the previous forward reaction calculation. Pressure-controlled confined columns do not identify a general three-dimensional dissipative law.

The dedicated [MOOSE run](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50588201077) solved 12 cycles across two specimens, three cases and two time resolutions. Each case checks applied traction and pore pressure. The post-hold changes preserve OL-11's earlier reactive-flow displacement, matrix mass, carbonate and outlet flux. Its underlying reactive shortening remains 7.87 µm against 7.35 µm (7.1% error). Its flow prediction remains about 0.50 log units below measured final permeability. The largest branch discrepancy between MOOSE and the independent scalar constitutive calculation was 3.1e-05 µm. For the fixed-time OL-11 result the change from 1 to 0.25 MPa increments in wet width was 0.051 µm.

## Can a single transfer parameter preserve the other measurements?

A separate reduced calculation uses the current tangent stiffness, keeping the relaxation time fixed at every strain. Its OL-11 travel-change, OL-11 width and OL-6 width errors were 2.83%, 5.60% and 29.26%. This sensitivity also misses the protected OL-11 width.

Another diagnostic spans the fixed-viscosity and fixed-time laws by scaling viscosity by the wet/dry equilibrium modulus ratio raised to an exponent between zero and one. The wet modulus is calibrated again on OL-9 for every exponent. OL-9's independent 5.93 µm lower-hold recovery selects an exponent of 0.338. Its OL-11 and OL-6 width errors are 26.31% and 51.39%. Using OL-6 and OL-11 widths retrospectively, the two archived width-error limits can coexist only around exponents 0.952–0.962 in this one-parameter family (width monotonicity checked on a 21-point grid and endpoints found by root solving). That narrow interval comes from the evaluation data. It supplies no independent basis for choosing a parameter. Its sampled OL-6 width errors of 30.46–30.79% also exceed the original fine-grid control at 30.38%. The conclusion is conditional on the two transfer laws and this interpolation.

## Does drainage supply the missing OL-6 width?

Liu held pressure at 10 MPa at the specimen ends in Steps VII–VIII. The reported terminal permeability was measured in Step VI. As a conditional sensitivity, a homogeneous, two-sided, linearized Kelvin–Biot slab permits temporary pore-pressure gradients inside the specimen. Both stress ramps and pressure holds are integrated by a sine expansion. In compression-positive convention, the axial balance is σ = Eε + η dε/dt + αp, and the fluid balance is (1/M) dp/dt − α dε/dt = (k/μ) d²p/dx², where p is excess over the end pressure. Use the same applied load and initial equilibrated high hold for the drained reference and the coupled calculation. Apply only the difference in their displacements to the nonlinear fixed-time trajectory. This is a sensitivity calculation outside MOOSE.

Use Liu's 2.15 × 10⁻⁴ Pa s reactive-fluid viscosity and Step VI terminal permeabilities of 1.3 × 10⁻²⁰ m² for OL-6 and 2.0 × 10⁻²⁰ m² for OL-11. Compare nine assumed combinations of pressure coupling (0.6–1.0) and fluid bulk modulus (1–3 GPa), with porosity 0.173 and grain modulus 128.2 GPa. These storage parameters and the permeability during the high-stress cycle were not measured here. In the tested cases, diffusion increases the OL-6 median width by only 0.21–0.59 µm, against a deficit of about 12.22 µm. It also increases OL-11's already excessive width by 0.08–0.22 µm. Using the lower forward-predicted OL-11 permeability increases that correction. The calculation does not exclude stronger stress-dependent changes in permeability. OL-9 has no reported terminal permeability for a corresponding donor recalibration.

## Reproduce

- [Published experiment](https://doi.org/10.1016/j.ijrmms.2024.105886), Figure 3 and Table 2. [Transfer protocol](protocol.md) and [additional constitutive checks](constitutive_checks.md).
- [Calibration script](../../scripts/liu_rate_transfer.py) calculates the dry parameters and fits OL-9's wet return. [Frozen parameters](../../data/liu-rate-consistency/rate_calibration.json).
- [MOOSE driver](../../scripts/run_liu_rate_transfer.py) replays the confined cycles. [Solver summaries](rate_moose.json).
- [Scoring and independent traction check](../../scripts/score_liu_rate_transfer.py) produces the comparison table. [Figure script](../../scripts/plot_liu_rate_comparison.py) uses the exact readable experimental stress rows and finer MOOSE grid.
- [Tangent and intermediate transfer calculations](../../scripts/liu_rate_law_checks.py) and [outputs](rate_law_checks.json).
- [Interior pressure calculation](../../scripts/liu_cycle_drainage.py) and [conditional ranges](drainage_sensitivity.json).
