# Diagnostic checks on the Liu cyclic model

[Selected OL-11 benchmark and definitions](README.md)

## Checks on the interpretation

- **Finite-rate calibration.** If part of the observed unloading slope already contains a rate effect, using it as an equilibrium slope can double count that contribution. A second, fully specified check fits the measured dry slope and width together, does the same for OL-9 wet, and transfers its change in equilibrium modulus and wet/dry lag ratio. Its results are below. Agreement on OL-9 in this check includes calibration. Independent transfer to the other specimens tests the stronger assumption.
- **Hold history.** With the primary law, the OL-9 first wet unload and final wet unload differ by 3.42 µm. The digitized difference is 3.06 µm. Midpoint loop width alone cannot establish that the reversal behavior is right.
- **Numerical and timing checks.** The OL-11 width changes by 0.20 µm between the coarse and fine stress increments. Assuming zero or 20 minutes at the lower reversal gives 20.76 and 22.07 µm, respectively. An independent scalar traction balance reproduced MOOSE's specimen length across the primary cycle to within 1.36e-09 µm, with nonnegative calculated dissipation. The zero-viscosity run recovers the original wet unloading response. The small stress-increment checks check the numerical implementation. Independent recovery data constrain the interpretation of the material law.

| Joint calibration check | Predicted width, µm | Predicted unloading span, µm |
|---|---:|---:|
| OL-9 | 43.35 | 77.59 |
| OL-6 | 49.87 | 86.74 |
| OL-11 | 37.42 | 81.45 |

## The actual pressure record and a check on recovery

Liu's procedure specifies a return to 13.7 MPa total axial stress. The OL-9 trace in Figure 3c instead contains a clearly resolved lower plateau at **25.3 MPa total** (approximately 15.3 MPa effective). Its measured loading rate over 60–180 MPa effective is **22.6 MPa/min** and the lower hold lasts about **10.7 min**. The dry Figure 3a trace gives 3.9 MPa total at its lower plateau and 24.9 MPa/min on its loading ramp. This difference matters because a delay model depends on the time spent near each reversal. The OL-11 main score retains the documented programme. Figure 3c records OL-9.

I replayed the measured OL-9 pressure columns in the independently verified one-dimensional balance. With the primary material parameters, the OL-9 prediction gives 27.10 µm wet width. On that same input the joint material calibrated with the actual OL-9 programme gives 42.72 µm against 43.30 µm. A separate observation provides a stronger check on the interpretation. During two interior windows of the lower hold at constant pressure, the measured recovery is **5.93 µm**. These two calculations predict **13.71 and 21.91 µm**, respectively. Fitting the cycle width therefore overstates recoverable delayed movement in this specimen. A combination of time-dependent and rate-independent grain rearrangement is plausible. These traces do not uniquely determine the split.

As a *protocol sensitivity*, running OL-11's primary material with OL-9's measured pressures gives 20.39 µm width and 77.42 µm unloading travel. That pressure history is observed only for OL-9. [Recorded history and independent stress replay](../../scripts/liu_recorded_cycle.py) · [replay results](recorded_history.json) · [OL-9 applied history](OL9_recorded_loading.csv).

### Could several relaxation times explain the discrepancy?

On OL-9's measured post-hold pressure history, I allowed an instantaneous elastic response and any nonnegative combination of 160 linear delayed-elastic modes. Each mode was driven by the same pressure record. The optimization minimizes low-hold recovery while matching mean branch width and unloading slope. This uses mean-window recovery (6.72 µm) so the constraints remain linear. The adjacent 5.93 µm figure uses window medians.

For mode times between 0.01 and 60 min, matching OL-9's observed 42.59 µm mean width and 77.78 µm fitted span requires at least **21.25 µm** of recovery at the nominal apparatus compliance. Allowing times to 600 min can reduce that minimum to 4.62 µm, but the minimizing spectrum would produce **228 µm** during a portion of the preceding high-load hold where Liu recorded **32.24 µm**. If the same recoverable modes were active during that hold and their contribution is capped at the observed travel, the minimum predicted low-hold recovery is **18.35 µm**. Even allowing ±2 µm on the fitted width and span and 2 µm more high-hold displacement gives **15.42 µm**. These are finite-grid conditional bounds for a linear, persistent spectrum. Contact state changes between holds or irreversible movement can violate those assumptions. The discrepancy supports testing contact sliding or permanent grain rearrangement using the hold as an independent check. [Spectrum calculation](../../scripts/liu_recovery_bounds.py) · [Numerical bounds and sensitivities](recovery_bounds.json).

## Why diffusion alone did not resolve permeability

Liu used an effective CO₂ diffusivity of 2 × 10⁻¹⁰ m²/s in the Péclet-number calculation. Its OL-11 terminal value below one motivates a diffusion sensitivity. It gives no measured carbon gradient. The reduced reactor applies this one effective diffusivity to inlet inorganic carbon, including bicarbonate in the brine scenarios. Species-specific diffusivities, activities and effluent histories were unavailable in this calculation. It assumes complete conversion of delivered carbon, a linear pressure ramp between reported controls, and an incoming diffusive flux proportional to diffusivity times inlet concentration divided by specimen height. It tracks the resulting carbonate separately from carbonate supplied by Darcy flow. OL-5 alone sets the gradient fraction and connected-pore clogging coefficient to match its assayed carbonate and terminal permeability. OL-6 and OL-7 are scored before OL-11. A separate ODE integration verifies the mass and permeability solution. No transport parameter from this diagnostic was incorporated into the MOOSE mechanics run.

Using the existing water CO₂ estimate and an optimistic brine proxy of the same dissolved CO₂ plus the measured 0.64 M bicarbonate, the observed OL-11 targets are 0.534 g and 2.00 × 10⁻²⁰ m².

| Location of diffusively supplied mineral | Carbonate, g | Mass error | Terminal permeability, m² | Permeability error |
|---|---:|---:|---:|---:|
| All in sheltered pores | 0.482 | 9.7% | 4.54e-21 | 77.3% |
| All clogs like advectively supplied mineral | 0.395 | 26.1% | 3.40e-21 | 83.0% |

For the sheltered case, independent OL-6/OL-7 checks give +48.2% and -13.2% carbonate errors and -0.58 and +0.37 log₁₀ decades of permeability error. In the tested 21 × 21 grid of brine concentrations and deposition partitions, 419 combinations gave a concentration drop across one specimen length between zero and the inlet concentration. The largest resulting OL-11 permeability was 4.54e-21 m². This is a finite-grid result under the assumed pressure histories and transport law. A common passive bypass also has limited capacity. Even the same-load OL-5 total terminal permeability of 4.5 × 10⁻²¹ m² is less than the OL-11 deficit of 1.55 × 10⁻²⁰ m² from the best grid value. That check concerns a fixed parallel addition at unchanged reactive-path conductance. Spatially varying connectivity or feedback on reaction could behave differently.

