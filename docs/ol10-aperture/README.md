# OL-10 wet-cycle widening

The permeability-scaled MOOSE calculation predicts the observed direction of change in both stress bands. It reproduces the upper-band wet width closely and overestimates the lower-band wet width. The unloading displacement increment remains underestimated. These results support a conditional explanation for OL-10 and quantify where it falls short.

![Wet width and paired change at matched stresses](ol10-aperture.svg)

## Comparison with the published loop

Width is unloading minus loading displacement at the same effective axial stress. The targets are digitized from Liu et al., Figure 3d. Widths and changes are in µm. The error column is signed relative to the measured wet width. Each band reports the median over matched rows. Each change uses the median of rowwise wet-minus-dry differences.

| Effective stress (MPa) | Rows | Observed wet | Original MOOSE wet | Aperture MOOSE wet | Wet error | Observed change | Aperture MOOSE change |
|---|---:|---:|---:|---:|---:|---:|---:|
| 100-110 | 10 | 62.30 | 49.69 | 69.48 | +11.53% | +18.03 | +18.10 |
| 125-135 | 6 | 56.97 | 40.31 | 56.36 | -1.06% | +13.11 | +11.06 |

Across all 32 common digitizable rows (97–135 MPa), mean absolute wet-width error falls from 14.47 to 3.82 µm. Mean absolute error in the wet-minus-dry change falls from 19.12 to 1.11 µm. Mean absolute percentage error in wet width falls from 24.21% to 6.20%, weighting each digitizable row equally. These rows come from one published figure for one specimen. In the lower band, the dry prediction is already 6.91 µm too wide. Similar dry and wet biases partly cancel when the paired change is scored.

Over 80–140 MPa, the robust loading displacement increment changes from 85.18 to 93.44 µm versus 89.87 µm observed (+3.98%). The unloading increment is 64.44 µm versus 78.64 µm (-18.06%). Increasing how much contact closure can be retained after a reversal improves the separation of the limbs more than it changes the unloading slope in this interval.

## What made the original simulation narrow?

Liu imposed 250 MPa total axial stress in both cycles. The dry cycle was under vacuum. The wet cycle had 10 MPa pore pressure and reached only 240 MPa effective stress. For unchanged contact bounds the lower peak mobilizes less closure to retain on unloading. The original MOOSE wet-minus-dry changes are -1.69 and -5.00 µm. In a numerical control, raising the wet total peak to 260 MPa in both preloading and cycling restored the dry effective peak. The differences fell below 0.000001 µm in both bands. The actual wet predictions all retain Liu's measured 250 MPa total peak.

## Experimental basis and mechanical hypothesis

OL-10 was the acidified sodium bisulfate control at 150 °C. Liu attributes its evolution to dissolution and hydration. Post-test microscopy in Figure 6e–f shows local microcracks and open pores around olivine grains. The authors interpret this texture and mass loss as consistent with dissolution removing material. Table 8 gives porosity of 25.7% before and 26.4% after flow. A small bulk change can coexist with localized openings. Table 2 gives permeability of 3.0 and 8.2 × 10⁻¹⁷ m² at the water and reactive flow endpoints. The flow measurements were made near 15 MPa effective axial stress. [Liu et al. (2024), Figures 3d and 6, Tables 2 and 8](https://doi.org/10.1016/j.ijrmms.2024.105886)

For ideal slit-like channels at fixed density, orientation, connectivity and spacing, bulk conductance is proportional to aperture cubed. The permeability ratio therefore gives an equivalent hydraulic aperture ratio of (8.2/3.0)^(1/3) = 1.3982. Our added assumption is that the mobilizable *mechanical* contact closure scales by that same factor. The implementation multiplies both dry closure bounds by it before the wet solve. It keeps the dry stress thresholds and shape parameters, the reacted specimen inputs and the frame compliance fixed. The flow law applies to idealized cracks. [Witherspoon et al. (1980)](https://doi.org/10.1029/WR016i006p01016)

The same rule using the flow rates and pressure drops in Table 8 gives a factor of 1.3334. It predicts wet widths of +66.26 and +53.75 µm and positive paired changes of +14.88 and +8.44 µm. This is a check of sensitivity to which hydraulic numbers are used from the same run. The rule, primary input and scoring bands were recorded before the numerical test. The earlier discrepancy was known. Wet displacement entered scoring only.

## Interpretation for Chapter 2

OL-10 supports an observable-specific result: when supplied with the measured permeability change, a dry-calibrated MOOSE model captures widening of the reacted cycle. The data do not identify how much of the permeability increase came from wider apertures, additional conducting paths or changed connectivity. Nor do they measure mechanical closure of those openings during the high-stress cycle. Scaling the entire contact contribution is consequential because the dry contact law represents both specimen and possible fixture effects. Figure 3 includes apparatus distortion. A reversible linear frame correction cancels in a matched-stress width, whereas any fixture hysteresis need not. Wetting, reaction, and loading history changed between the two cycles. The unequal branch errors and these experimental limitations preclude claiming validation of the entire cyclic response or unique causal identification of microcracking.

## Reproduction and files

- [Frozen test protocol](protocol.md) records the physical inputs, controls and scoring plan.
- [Run and scoring script](../../scripts/ol10_aperture.py) supplies the two measured hydraulic ratios, executes the cases and evaluates the wet results only after the simulations finish.
- [MOOSE cycle builder](../../scripts/run_ol10_history.py) writes the input decks, checks force, pressure, mass and support closure, and exports the displacement on each limb.
- [Contact boundary condition](../../moose_app/src/bcs/OL10ContactClosureBC.C) updates contact closure from the previous converged state. [Dry model inputs](../../data/ol10-history) contain the frozen contact parameters and bounds.
- [Digitized observations](../ol10-cycle-audit/loop_data.json), [band and branch scores](aperture_scores.json) and [all-row errors](all_rows.json) provide the numerical comparison.
- [Permanent copy of the five prediction CSVs](predictions.zip) supplies all inputs from MOOSE used to recreate the plot.
- [Plot script](../../scripts/plot_ol10_aperture.py) regenerates the chart and all-row errors. From the extracted run artifact directory, run `python /path/to/repo/scripts/plot_ol10_aperture.py /path/to/repo/docs/ol10-cycle-audit/loop_data.json` with Matplotlib and NumPy.
- [GitHub Actions run 50562732679](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50562732679) records the MOOSE build and five cycle calculations. Its artifact includes input decks, solver output and all case predictions. The [workflow](../../.github/workflows/ol10-aperture.yml) records the runtime image.
