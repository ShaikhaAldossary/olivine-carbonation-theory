# What the OL-11 discrepancy identifies

The original forward run uses one number, the cumulative mass of precipitated magnesite, to determine both hydraulic obstruction and irreversible contact settlement. Liu's measurements give three ways to test that choice independently of the assumed pressure ramp. At the published central values, the original hydraulic law cannot reproduce final permeability and magnesite simultaneously. The dry mass balance indicates missing material exchange, and the specimen shortens substantially before its permeability finishes declining.

## A bound on the best possible match

Hold the OL-5 hydraulic calibration fixed and allow OL-11 to form *any* nonnegative magnesite mass, even one inconsistent with the calculated inflow. For each mass compare the implied permeability to Liu's final value and the mass itself to the post-test mineral estimate. Score both by absolute relative error. Since permeability decreases as mineral mass increases, the smallest possible value of the larger error occurs where the two fractional underpredictions are equal.

| Hydraulic law | Magnesite needed for exact final permeability | Mass giving smallest worst error | Minimum possible larger error |
|---|---:|---:|---:|
| Original exponential | 0.318 g | 0.338 g | 36.7% |
| Added resistance in series | 0.102 g | 0.234 g | 56.3% |

The comparison uses 2.0 × 10⁻²⁰ m² and 0.534 g. The latter extrapolates XRD of half the post-test disc to the full dry mass. These bounds apply to the two particular laws and those central targets. They are algebraic diagnostics, independent of reactive flow timing, retention fraction and numerical solver. They do not quantify uncertainty in extrapolating the XRD assay or separate any mineral evolution after the flow stage.

Could the 0.216 g difference between the original hydraulic estimate and post-test assay have precipitated after the flow ended? Table 8 gives 0.25 mL final pore volume. At the model’s premix concentration of 1,236 mol/m³, complete conversion of one pore volume makes 0.026 g MgCO₃. Bridging 0.216 g would require about 2.07 mL, or 8.3 such pore volumes. A single trapped inventory at the assumed concentration is too small. The subsequent loading was performed at controlled pore pressure. The experiment does not report the external carbon exchange or pore-fluid concentration during those steps, so this is a scale check rather than an absolute upper bound.

A direct check on the hydraulic endpoint uses Table 8 and Eq. 7. For the water stage, using 0.8 bar, 8.1 × 10⁻¹⁰ m³/s and the Table 2/Figure 4 water viscosity of 1.85 × 10⁻⁴ Pa s yields 3.14 × 10⁻¹⁷ m². For the reactive endpoint, 5.6 bar, 3.0 × 10⁻¹² m³/s and 2.15 × 10⁻⁴ Pa s yield 1.93 × 10⁻²⁰ m². These are within 1.2% and 3.6% of the respective rounded targets. Table 8 labels the 0.8 bar value as applying during **water** flow. The detailed reactive pump steps remain unknown. These checks use 4.900 mm height and 19.3 mm diameter.

## A separate constraint from the balance of dry solids

In the original deck the solid reaction is forsterite + 2 CO₂ → 2 magnesite + SiO₂-equivalent. All modeled products stay in the specimen. In that case the change in dry solid mass must equal the CO₂ bound in magnesite, or 0.522 g per gram of MgCO₃. Compare the implied gains using the assayed magnesite against actual initial and final dry weights (Tables 1 and 3).

| Specimen | Weighed gain (g) | Gain implied by original chemistry (g) | Gain using OL-5 net mass ratio (g) |
|---|---:|---:|---:|
| OL-5, calibration | 0.171 | 0.239 | 0.171 |
| OL-6 | 0.143 | 0.210 | 0.150 |
| OL-7 | 0.146 | 0.261 | 0.187 |
| OL-8 | 0.067 | 0.120 | 0.086 |
| OL-11 | 0.183 | 0.279 | 0.200 |

The 0.096 g OL-11 discrepancy is equivalent to a net loss of other material if the whole-disc magnesite estimate and pure-MgCO₃ conversion hold. Additional water fixed in hydration products would increase the required loss. This mass difference does not identify the exported species. The reported XRD comes from one longitudinal half after flow and mechanical testing. The no-export mass balance would require a whole-disc average of 9.37 wt% magnesite versus the 14.27 wt% in the analyzed half. Neither a replicate assay of the other half nor an effluent elemental balance is provided. Solute removal, particle loss and sampling variability cannot be apportioned. Liu's noncarbonating OL-10 control separately lost 0.167 g of dry mass.

A deliberately simple transfer check uses only the OL-5 weighed gain per assayed gram of carbonate (0.374 g/g). Supplying each held-out specimen's *observed* carbonate reduces mean absolute error in dry gain from 0.083 to 0.021 g across OL-6, OL-7, OL-8 and OL-11. It improves all four and is a conditional mass-balance check. The calculation does not predict how much carbonate forms. An informative cancellation in the original OL-11 forward run is that its 0.368 g of predicted carbonate gives 0.192 g implied dry gain, within about 5% of the measured 0.183 g. The apparent agreement results from predicting too little carbonate while retaining too much mass per gram.

## Which deformation MOOSE actually predicts

Liu measures upper-piston motion relative to the compaction vessel. With the lower support fixed, a change in specimen thickness is the change in displacement difference between its two ends. In the MOOSE series approximation, an empirical, unmeshed contact element beneath the column moves the lower mesh boundary. A top-to-fixed-vessel measurement includes both terms. Measuring the length between mesh endpoints isolates deformation computed *inside* the continuum.

| OL-11 original model, reactive interval | Shortening or travel |
|---|---:|
| Computed change in meshed column length | 0.593 µm |
| Imposed lower-boundary settlement representing contacts | 5.247 µm |
| Combined upper-piston travel | 5.840 µm |
| Published reactive shortening from 0.15% × 4.900 mm | 7.350 µm |

The two instrumented MOOSE reruns produced the same simulated change in mesh length to within 1.7 × 10⁻¹² µm across all 513 reactive-stage output times, including the starting state.

Of the combined travel, 89.9% is assigned through the OL-5-calibrated contact law. It can represent physical in-specimen contact settlement as a series approximation, but it supplies no local compaction field to the hydraulic calculation. The constitutive material in this flow deck includes only the matrix as a load-bearing phase. The independently available multi-mineral material does not by itself make the new precipitates load bearing in this run. The comparison therefore tests a composite stiffness and settlement model. It does not validate reaction-product compressibility or local reaction-induced strain.

## Do compaction and clogging progress together?

![Observed shortening and log permeability loss](joint-progress.svg)

The 75–100 h window contains 39 readable Figure 4 columns in both panels. At these shared times the median measured reactive shortening is 92.7% of its tabulated final value. The median log-permeability drop is 63.2% of its total. At that same fraction of its own log-permeability loss, the archived original MOOSE run has reached only 63.0% of its combined final shortening. Normalizing each quantity by its own endpoint removes simple amplitude differences. I repeated the extraction directly from the publisher’s native Figure 4 image, taking the ink color from the OL-11 legend and scanning the full ordinate ranges without a hand-guided trace. Three color tolerances gave 91–93% of shortening and 63–64% of log-permeability loss across 37–39 paired columns. The two-pixel perturbation of each reported ordinate in opposing directions still gives a gap of 21.8 percentage points between the two observed fractions, with the tabulated endpoints held fixed. These are image-reading sensitivities. Adjacent pixels are correlated and do not constitute replicate experiments. The full machine-readable output includes every 25-hour window; the plot shows only windows with at least three shared columns.

There is also a check independent of OL-11. Under the same nominal 15 MPa effective axial stress and CO₂-saturated brine, OL-5 and OL-6 contained approximately 0.457 and 0.401 g of post-test magnesite, yet OL-6 developed 0.29% reactive compaction versus 0.15% for OL-5. Total carbonate alone does not order these specimens by compaction. Their dimensions, microstructure and reaction histories differ. Liu attributes compaction to dissolution at loaded contacts and clogging to deposition within pores, supported by the separate stress dependence of the two measured quantities and by zoned alteration.

## What to change for a predictive benchmark

Use separate quantities for loss of load-bearing contact material, retention of mineral product in connected flow paths, and dissolved material leaving the specimen. Introduce contact loss as internal deformation or an explicit mechanical interface and report mesh shortening, contact motion and piston travel separately. Require the chemical implementation to conserve carbon, Mg and Si across the inlet, outlet, dissolved storage and solids, including hydration. Use the OL-10 control to test dissolution without carbonate and OL-5/OL-6 to check transfer at common stress before scoring OL-11. The observations constrain how the processes must differ, but they cannot supply unique rates or identify which pore throats remained connected.

[Liu, Wolterbeek & Spiers (2024), §§2.1–2.2, 3.2–3.4 and 4.2, Tables 1–3 and 8 and Figure 4](https://doi.org/10.1016/j.ijrmms.2024.105886)

## Reproduction

- [Measurement script](../../scripts/ol11_measure_displacement.py) adds a lower-end displacement output to the archived fixed- and moving-base decks and reruns both. It checks equality of the predicted length change throughout the 218 h history. [GitHub Actions run](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50571245612) · [Boundary measurements](displacement.json)
- [Joint constraint and data checks](../../scripts/ol11_joint_closure.py) reproduce the hydraulic bounds, dry-mass comparisons, Darcy checks and progress windows. Run from the repository root with Python 3. [Numerical output](joint-closure.json)
- [Native-figure color extraction](../../scripts/ol11_legend_check.py) reproduces the hand-guide-independent read from Figure 4. [Digitizing sensitivity](legend-check.json)
- [Plotting script](../../scripts/plot_ol11_joint_closure.py) reads the JSON output from its working directory and recreates the progress figure using Matplotlib.
