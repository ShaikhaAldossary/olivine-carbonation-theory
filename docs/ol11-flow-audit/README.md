# Why the OL-11 flow and shortening predictions disagree with Liu

[Task 2.1 diagnosis of shortening and unloading stiffness at fixed mineral state](proposal-mechanics.md)

[Follow-up investigation with two-end displacement measurements, reaction mass balance, and a bound on simultaneous agreement](joint-closure.md)

**Decision.** Keep the OL-11 reactive-flow calculation as a conditional comparison. Neither tested clogging law gives joint agreement for permeability, shortening and mineral formation. The initial pressure, viscosity, axial strain reference, Table 2 endpoints, and calibrated forward equations reproduce the earlier scores. Three observations locate the discrepancy in the model assumptions: early clogging is too rapid under the original model, the carbonate-only reaction undercounts olivine consumption, and the measured response to a given mass of carbonate varies among specimens.

## Forward test at the same imposed load and inlet

| End of reactive flow | Liu | Original model | Series resistance |
|---|---:|---:|---:|
| Permeability (m²) | 2.00 × 10⁻²⁰ | 0.637 × 10⁻²⁰ | 1.225 × 10⁻²⁰ |
| Signed log₁₀ permeability error | — | -0.497 | -0.213 |
| Additional compaction strain (%) | 0.150 | 0.1192 | 0.0538 |
| Axial shortening (µm) | 7.35 | 5.84 | 2.64 |
| Magnesite from final XRD and dry mass (g) | 0.534 | 0.368 | 0.167 |

![Observed and predicted OL-11 histories](comparison.png)

The orange model represents a clogged layer along the flow path. Its added hydraulic resistance per unit area grows with the volume of deposited magnesite: H/k = H/k₀ + α Vmag/A. OL-5 alone sets α. The blue model reduces permeability exponentially with magnesite volume divided by the initial pore volume. Both models use the same carbon supply, pressure ramp, starting permeability, series contact settlement and dry stiffness. The reactor consumes carbon from its own calculated flow in both cases. The molecular conversion and load-bearing matrix remain those of the previous run. The layer model represents the resistance of a zone in aggregate; it does not resolve its position, thickness, or evolving chemistry.

The endpoint permeability error improves from 68.2% to 38.8%. The log-permeability mean absolute error along the readable curve is 0.810 and 0.849 decades respectively. The shortening error increases from 20.5% to 64.1%. The altered law restricts flow differently during the early reaction; a higher *final* permeability can coincide with less cumulative carbon delivery and less modeled settlement. The 0.02% water-stage offset is included for the plotted cumulative strain; the table scores reactive-stage shortening alone.

## Independent specimen check of the pore-clogging assumption

For this diagnostic, supply measured final magnesite inventory separately to each law. The calculation tests whether a given mineral volume predicts permeability; it bypasses the carbon-delivery model. Errors below are signed log₁₀(predicted/measured) in decades. The OL-6 and OL-7 hydraulic data were reserved from this OL-5 calibration.

| Specimen | Original law | Series resistance |
|---|---:|---:|
| OL-5 (calibration) | +0.00 | +0.00 |
| OL-6 | +0.62 | -0.33 |
| OL-7 | +0.08 | +0.23 |
| OL-8 | +1.25 | -0.43 |
| OL-11 | -2.17 | -0.72 |

The mean absolute error on OL-6 and OL-7 improves modestly, from 0.351 to 0.280 decades. The change helps OL-6 and hurts OL-7. With OL-11's measured carbonate, both laws predict a permeability smaller than measured. OL-8 is a bicarbonate-fluid comparison. OL-9 lacks a final permeability, OL-14 and OL-15 lack final dry mass, and OL-10 formed no detected carbonate. The comparison includes all carbonating specimens with the required measurements in Tables 1–3. These endpoints alone cannot identify a unique spatial model of pore throats.

## Why adjusting pump timing is insufficient for the original model

The original uniform, complete-capture model has an exact pressure-dose relation: k₀/k(t) − 1 equals a constant times the integral of the pressure drop from reactive inflow to t. The constant contains only the prescribed carbon concentration, viscosity, geometry, initial permeability and OL-5 calibration. Inverting the relation gives the time-averaged pressure difference that would be necessary to reproduce the digitized OL-11 permeability at each time. The original MOOSE endpoint and independent ramp solution agree to within 0.25%.

Across 39 readable columns between 25 and 50 h the median required mean pressure drop is 0.0102 MPa. Even taking a two-pixel downward permeability shift, a two-pixel earlier time and 10% higher viscosity together, the largest required value in that interval is 0.0147 MPa. Liu describes starting reactive flow at roughly 0.04 MPa and then increasing it stepwise. This mismatch persists for any increasing schedule beginning at that nominal starting value under the original chemistry and clogging assumptions. The pressure inferred here is a model diagnostic, not a measurement. The actual sequence of OL-11 pump settings remains unavailable.

A separate carbon balance reconstructs throughflow by integrating the *measured* Figure 4 permeability with Darcy's law and the assumed pressure ramp. Piecewise linear interpolation of the measured k points, anchored by Table 2 at 0 and 218 h, gives 18.13 mL and a complete-capture carbonate equivalent of 1.89 g. Post-test XRD and mass imply 0.534 g. That corresponds to 28% apparent retention on this ramp; the nominal early- and late-step bounds give 5–72%. The estimates depend on inlet concentration, the pressure history, interpolation and conversion between heated and metered fluid volumes. They do not directly measure effluent carbon or establish a retention coefficient. No inferred OL-11 number was put back into either forward run. Under the original exponential law, replacing full capture with one fixed scalar would also leave a shape problem on the linear ramp: the equivalent cumulative factors are 12% at 25–50 h (median) and 32% at the tabulated endpoint.

## Chemical and mechanical audit

Liu's XRD mass fractions are relative to each specimen’s own mass. Using Tables 1 and 3, OL-11 lost about 1.221 g of olivine and gained 0.676 g of serpentine-group minerals between the starting composition and the post-test state. Applying the original reaction's molar ratio to *all the measured magnesite* accounts for only 0.446 g of consumed forsterite. Starting olivine contains iron, and XRD estimates and the mineral-pure proxies carry uncertainty; this comparison identifies a substantial missing pathway, not an exact phase balance. Liu reports no identified free silica in the reacted specimens. The model's silica-equivalent mass bookkeeping cannot substitute for hydrated minerals.

As a separate stoichiometry check, take the net serpentine gain per gram of carbonate from OL-5 (0.648/0.457). Transfer this ratio to the observed 0.534 g of carbonate in OL-11. It gives 0.757 g serpentine gain versus 0.676 g observed. In a pure Mg endmember balance, one magnesite plus r serpentine molecules requires (1+3r)/2 forsterite units. This accounts for about 1.022 g olivine loss versus the original 0.446 g and the observed 1.221 g. This conditional inventory test uses OL-11 carbonate as an observation; it is not a forward strain prediction. A hydration reaction can consume additional olivine without a proportional increase in magnesite. Its contribution to settlement depends on dissolution at load-bearing contacts. The earlier contact coefficient was fitted with carbonate acting as a proxy for all the dissolution; reusing that coefficient unchanged while adding extra olivine loss would risk double counting.

Liu's assumed effective diffusivity and flow data also give an OL-11 Péclet number decreasing from about 68 to 0.25 (Table 8). Diffusive transport can therefore matter late in the run. The model converts advected carbon immediately and has no mobile dissolved-carbon inventory or diffusive term. Péclet number alone supplies neither a concentration gradient nor a net diffusive carbon flux. [Liu, Wolterbeek and Spiers (2024), §§2.1, 3.4 and 4.2, Figures 4–6 and Tables 1–3 and 8](https://doi.org/10.1016/j.ijrmms.2024.105886)

## Implication for Task 2.1

The most informative revision would separately track dissolved carbon entering, leaving and precipitating, and distinguish olivine dissolution and hydration from carbonate precipitation. The hydraulic law must describe where product obstructs connected flow; the mechanical law must respond to dissolution or rearrangement at load-bearing contacts. Constrain any added reaction partition, uptake rate and contact parameters on independent data before scoring OL-11. Use OL-6 and OL-7 as transfer checks and report any unresolved nonidentifiability when pressure or effluent histories are missing.

## Reproduction

- [Test specification](protocol.md), [MOOSE series-resistance driver](../../scripts/ol11_resistance.py), [shared flow and mass equations](../../scripts/ol11_flow.py) and [contact displacement driver](../../scripts/ol11_contact_flow.py).
- [Independent specimen and time-history checks](../../scripts/ol11_transfer_audit.py), [numerical audit](audit.json), [scoring and figure](../../scripts/score_ol11_resistance.py) and [forward scores](forward_scores.json).
- [Refined MOOSE data and input decks](series-refined.zip), [refinement and analytical checks](series_prediction.json) and [original model and archived outputs](../ol11-flow/README.md).
- [Completed GitHub Actions simulation](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50569124997) and [tested computational revision](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/commit/d8dbdece1b73f3f2bb8061b97eeed5f4acd629fb).

The new run checks force, pore pressure, equal and opposite fluxes, carbon capture, stoichiometric solid mass, no-reaction behavior and replayed settlement. Its finest permeability is 0.006% from the independently integrated series-law solution. This checks the numerical solution to the assumed constitutive model. To reproduce the diagnostics, run the audit script with docs/ol11-flow as its argument. For the plot, put the original with_settlement.csv next to a copy of the original figure4_scoring.csv in one temporary directory, unpack the new refined archive in another, and pass the directories in that order to the score script. NumPy and Matplotlib are required for the plot.
