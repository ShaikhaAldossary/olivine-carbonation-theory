# Why the OL-10 elastic comparison misses the measured cycle

Liu et al. cycled a confined dunite disc before and after exposure to an acidified sodium bisulfate solution. The published loading and unloading paths are separated even under vacuum, and the separation increases in the reacted, fluid-saturated test. The OL-10 benchmark represents the specimen as a reversible elastic column. It can estimate the displacement increment along a selected branch. A single initialized elastic specimen has one equilibrium displacement at each prescribed load and pore pressure.

## Comparison with the published procedure

| Feature | Experiment | Original OL-10 calculation | Diagnostic replay |
|---|---|---|---|
| Vacuum stage | Initial compaction and hold at 250 MPa followed by unloading and two cycles from 3.4 to 250 MPa | One ramp and decreasing-load readout, with each experimental limb given its own pre-reaction fit | Dry preload, hold and reversals in the reported order. One pre-reaction right-limb fit used throughout |
| Reacted stage | Compaction at 250 MPa total stress for one hour at 10 MPa uniform pore pressure, unload to 13.7 MPa total, then cycle to 250 MPa and back | Pore pressure ramps with total stress to the peak. Both endpoint readings have the correct 10 MPa pore pressure | Pressure established before preloading and maintained through the wet cycle. Loading and unloading sampled at 90 and 150 MPa total, corresponding to 80 and 140 MPa effective |
| Specimen state | Reaction, hydration and material loss, followed by an additional compaction hold | Single mineral matrix with forsterite elastic properties and unchanged contact factor for each limb. End-of-flow height and porosity used as proxies | Same elastic law, end-of-flow geometry and confined kinematics. Effective solid density adjusted for the laboratory dry mass |
| Clock and apparatus | Finite loading times, hold and external displacement transducer | Quasi-static equilibrium and linear frame compliance | Same equilibrium assumptions. Pseudo-time preserves path order. A repeated peak represents the hold. The replay cannot quantify rate-dependent creep |

The right and left labels in the digitization describe position on the published graph. This avoids assigning an unobserved acquisition time to an individual raster point. The new MOOSE test uses the actual directions of the imposed model loads.

## Verified MOOSE result

The cyclic solve used one contact factor of 0.0921352, determined from the dry right-branch span. The wet reaction-stage measurements were excluded from that fit. The archived CSVs passed force, pore-pressure and reacted-mass checks at the readout stresses. The corrected wet specimen mass was 3.463 g.

| Mechanical state | Loading span, 80–140 MPa | Unloading span, 140–80 MPa | Absolute loop width at 80 and 140 MPa |
|---|---:|---:|---:|
| Vacuum | 80.77869 µm | 80.77869 µm | below 0.000001 µm |
| Wet, after reaction | 80.93044 µm | 80.93044 µm | below 0.000001 µm |

The old right-branch run gave 80.93046 µm after reaction. The constant-pressure cycle and mass correction brought it to 80.93044 µm. The original code used a fitted contact per branch, whereas this controlled replay follows one specimen state through both directions. Only the dry right span was fitted. Dry and wet loop widths arise without any additional fit. At intermediate stresses the reversible equilibrium solution likewise gives a unique displacement.

[Successful cycle replay and solver artifacts](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50321122604) · [Recorded solver numbers](cycle_result.json)

## What the image establishes

The plotted quantity is the horizontal separation of the two limbs at the **same effective axial stress**. A common reversible frame displacement and a common displacement-origin offset cancel within each stage. A direction-dependent apparatus response can still contribute. All four experimental traces must be visible on the same raster row. Rows in which the interior search corridors touch are discarded. This leaves 32 common nominal rows from 97.0 to 135.1 MPa. Estimates below are medians across eligible rows. The change column takes the difference on each row before taking the median.

| Effective stress band | Common rows | Before reaction | After reaction | Paired change in width |
|---|---:|---:|---:|---:|
| 100–110 MPa | 10 | 44.47 µm | 62.30 µm | +18.03 µm |
| 125–135 MPa | 6 | 44.26 µm | 56.97 µm | +13.11 µm |

Across nine colour thresholds and search-width combinations, the lower-band increase ranges from 17.21 to 18.85 µm, and the upper-band increase from 13.11 to 14.55 µm. These tests share the original trace guides and are conditional on the limb assignments. Even shifting each of the four horizontal picks by two pixels adversely changes the paired width estimate by at most 6.56 µm at 1.22 pixels/µm. This is an illustrative digitization perturbation, not an instrument uncertainty. A time-indexed OL-10 trace would permit an independent branch check.

![OL-10 displacement picks and measured cycle widths](ol10-loop.svg)

The slope of the geometric midpoint of the two limbs increases by 0.035 µm/MPa in the nominal matched-row analysis (0.013–0.045 across settings). This is consistent with some overall softening. Meanwhile, the change in width decreases with stress at 0.196 µm/MPa in magnitude (0.162–0.198 across settings). The changing loop shape explains how separate local branch slopes can move in opposite directions while the average response becomes more compliant. A geometric midpoint is not an independently measured elastic modulus.

## Which inputs matter in this model?

Holding the original right-branch calibration fixed, a scalar reduction of the homogeneous MOOSE equations gives the following sequential contributions to the change in external displacement over 80–140 MPa. Substituting the end-of-flow height changes the span by −0.018 µm. Increasing porosity from 25.7% to 26.4% adds +0.171 µm. Raising pore pressure to 10 MPa at fixed effective endpoints changes it by −0.0014 µm. Correcting density contributes 0.000 µm in this single-matrix, zero-gravity equilibrium test. The total is about +0.152 µm. This decomposition is conditional on the elastic law and parameter ordering.

The original fixed-density specimen implied 3.592 g after reaction, 3.7% above Liu's reported 3.463 g. Under the later mass-consistent initialization the density changes while the single reference solid fraction and grain moduli retain their specified values. The measured mass matters to the state reconstruction but cannot generate a loop in this law.

Forcing a separate post-reaction fit to each original branch slope would require the effective contact parameter to rise by 14.3% on the right and fall by 25.6% on the left relative to its respective pre-reaction fit. These are diagnostic inversions. A single shared update to elastic stiffness cannot account for that difference. The nine-setting width comparison is a stronger test because it also detects the missing hysteresis in the dry reference state.

## Physical interpretation and use in Chapter 2

Liu's Tables 1, 3 and 8 and Fig. 6 show evidence for a reacting granular frame. The measured dry mass fell from 3.630 to 3.463 g, the serpentine subgroup increased from 3.59 to 24.71 wt%, and the reacted microstructure included local microcracks and open pores around olivine grains. The authors describe a softer specimen overall. The model holds matrix elastic moduli fixed, conserves phase mass within each mechanical probe and contains no contact-slip, permanent compaction, or creep variable. It supplies no law for the dissolution/hydration history.

The dry loop establishes a history-dependent response somewhere in the specimen–apparatus system before chemical exposure. Changes in grain contacts and crack closure or frictional sliding are plausible contributors. The published comparison also changes vacuum to wet conditions and includes compaction history. The authors report smooth displacement with no clear sign of high wall friction. Attribution of the loop to one mechanism, or of the wet–dry difference entirely to acid dissolution, would require additional evidence.

For a predictive full-cycle model, constrain the baseline hysteresis on the dry cycle and the instrument contribution from independent apparatus data where available. Constrain any chemistry-dependent contact change from independent material data and test the wet cycle as the held-out response. Fitting different post-reaction moduli by branch would reuse the benchmark observations. OL-11 remains evidence about its selected unloading interval; this audit narrows any inference about complete cycles. The Zhu intact-wall comparison tests a different observable.

## Reproduction

[Original OL-10 driver](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/blob/216c2b3472c13ca43060c76c5142bee0c00c4a8d/scripts/run_ol10.py) · [Original deck generator](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/blob/216c2b3472c13ca43060c76c5142bee0c00c4a8d/scripts/run_ol11_minerals.py) · [Liu et al. (2024), Fig. 3d and §4.2.2](https://doi.org/10.1016/j.ijrmms.2024.105886)

- [audit_ol10_cycle.py](../../scripts/audit_ol10_cycle.py) builds the MOOSE cycles and checks total force, pore pressure, reacted mass and agreement of branch spans with scalar equilibrium.
- [trace_audit.py](../../scripts/trace_audit.py) measures widths on common stress rows, varies pixel selection and calculates the elastic input sensitivity.
- [plot_ol10_audit.py](../../scripts/plot_ol10_audit.py) generates the figure from the trace CSVs and JSON.
- [loop_data.json](loop_data.json) records the matched observations and sensitivity estimates.

From a scratch directory, with the repository's scripts directory on the Python path, pass the native Fig. 3 JPEG from the Utrecht PDF to the audit. Python requires NumPy, SciPy, Pillow and Matplotlib. The workflow supplies MOOSE for the cycle replay.

```bash
pdfimages -f 8 -l 8 -j "$LIU_PDF" fig
python "$REPO/scripts/trace_audit.py" fig-000.jpg
python "$REPO/scripts/plot_ol10_audit.py"
```
