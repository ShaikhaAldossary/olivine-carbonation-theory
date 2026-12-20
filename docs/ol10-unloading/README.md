# OL-10 unloading and wet-width audit

## Finding

The single-state contact law retains essentially all of its peak closure until effective pressure has fallen to about 95 MPa. In the exported range 95–235 MPa during wet unloading, it holds the same 137.41 µm of closure. The external piston still moves from frame and mineral elasticity. The dry-calibrated model therefore predicts too little displacement along the wet unloading limb at moderate stresses. A contact population that reopens progressively reduces this error using the same dry parameters and the same measured permeability ratio. The population also has a larger error in high-stress width and in the wet-minus-dry width change.

![Wet loop width and modeled contact reopening](ol10-unloading.svg)

## Results from the MOOSE runs

A width is the difference between unloading and loading displacement at equal effective stress. Percentage errors for width are the mean of the absolute percentage differences at individual observable raster rows. Branch increments are the Theil–Sen slope over the digitized limb times 60 MPa. Signed percentages in parentheses are branch increment errors.

| Quantity | Liu Fig. 3d | Single contact state | Distributed reopening |
|---|---:|---:|---:|
| Loading increment, 80–140 MPa | 89.87 µm | 93.44 µm (+3.98%) | 93.16 µm (+3.67%) |
| Unloading increment, 80–140 MPa | 78.64 µm | 64.44 µm (−18.06%) | 76.36 µm (−2.91%) |
| Width error, original 32 matched dry/wet rows | — | 6.20% | 2.33% |
| Width error, 52 wet-only rows within 80–140 MPa | — | 6.28% (3.89 µm MAE) | 2.47% (1.45 µm MAE) |
| Width error, 69 wet-only rows within 145–225 MPa | — | 13.56% (3.87 µm MAE) | 15.00% (4.46 µm MAE) |
| Mean absolute error in wet-minus-dry widening, original 32 rows | — | 1.11 µm | 5.76 µm |

The original and new low-stress row sets overlap. The two wet-only sets use every row passing the independent image criteria within each specified range. Among the 20 readable rows in 205–225 MPa, the single-state width error reaches 25.37% (4.81 µm MAE). Report the percentage alongside µm because the experimental loop becomes narrower near reversal. The nine combinations of pixel tolerance and search radius give 13.55–13.63% for the single-state high-stress result and 14.97–15.07% for the population. Those ranges measure digitizer-setting sensitivity using the same guides, not statistical uncertainty or independent replication. The paper provides figure data and lists underlying data as available on request.

## What the implementation does

- **Loading history.** The dry cycle reaches 250 MPa effective stress. The wet cycle reaches 240 MPa effective stress under 250 MPa total load and 10 MPa pore pressure. Its effective floor is 3.7 MPa. Both models use these pressures. The published one-hour precompaction hold precedes cycling. The model includes a repeated peak at constant load, but has no creep law or experimentally calibrated time scale.
- **Single contact state.** At each step the MOOSE boundary condition clips the previous closure between two stress-dependent dry-calibrated bounds. The wet bounds are multiplied by (8.2/3.0)^(1/3) using Liu's permeability endpoints. At 140 and 100 MPa on the return path its contact closure is identical. Adding available closure shifts the returning branch without changing its local slope over that plateau.
- **Distributed reopening.** The increments of the lower dry envelope specify how much contact closure is activated at each increasing stress. Increments of the upper dry envelope specify reopening thresholds. For each closing threshold the diagnostic distributes its weight in proportion to the remaining eligible opening weights. No contact reopens above its closing threshold. The pairing uses no wet mechanical observations and has no fitted spread. Because stress is prescribed, the script computes the switching history in advance and supplies the resulting support displacement to MOOSE. The mineral column, load, pore pressure, frame correction and dry envelope parameters are identical. Computed closure decreases by 5.55 µm from 140 to 100 MPa on wet unloading. Different threshold pairings could share the same dry envelopes.
- **Verification.** Checks in the workflow compare force, pore pressure, mass, support motion and column shortening between calculations. Marginal sums recover both tabulated envelope increments. Refining the threshold grid from 0.50 to 0.25 MPa changes computed support movement by at most 0.0265 µm dry and 0.0752 µm wet. The published dry loading cycle starts after unloading to a positive floor, leaving some switches closed in the distributed calculation. The largest dry displacement difference between the two cases is 0.252 µm over the scored solver grid. Independently evaluating the exact beta functions eliminated a dry-floor interpolation discrepancy (tabulated 0.29 and 1.08 µm at 3.4 MPa, exact zero for both). In the original single-state case, its effect on either exported cycle was below 0.000001 µm at every stress from 15 to 235 MPa.

## Why a residual persists

With the dry bounds and the common hydraulic multiplier frozen, let L(P) denote the total closing weight available at pressure P and U(p) the full-cycle closure remaining on unloading at p. After a peak P, any population of these switches can retain at most min[L(P), U(p)]. On reloading it has at least L(p) closed. The single-state model attains these limits across the high-stress evaluation interval. Frame and elastic motion cancel in a matched-stress width. Consequently, changing only the pairing of these same thresholds cannot make the predicted high-stress loop wider. All 69 nominal measured widths there exceed the single-state prediction.

At 80–140 MPa the original unloading increment is 14.20 µm short even though loading is already 3.57 µm high. A common linear elastic or apparatus compliance added to correct the unloading limb would add the same 14.20 µm to loading. It also cancels from width. This explains why a global stiffness adjustment is a poor correction. It does not exclude direction-dependent fixture response.

**Experimental interpretation.** Liu's acidified NaHSO₄ control had local microcracks and open pores around olivine grains. The permeability measurement at roughly 15 MPa effective axial stress supplies one scalar and cannot determine how many openings remain mechanically active at 145–225 MPa. Liu reports 24.71 wt% serpentine subgroup minerals in the reacted OL-10 XRD sample, versus 3.59 wt% in the starting material. This MOOSE benchmark uses a single silicate stiffness proxy. Liu also reports time-dependent compaction during high-load holds. The figure alone cannot partition the residual among changes in contact stiffness or threshold shape with reaction, time dependence, and specimen versus fixture effects. No new elastic constant, pressure-dependent multiplier or creep time was adjusted to this wet loop. [Liu et al. (2024), procedures I–VIII, Figures 3 and 6 and Tables 2–3](https://doi.org/10.1016/j.ijrmms.2024.105886)

**Chapter 2 interpretation.** For the original benchmark, retain the claim of correctly predicting widening in the two matched stress bands conditional on measured post-reaction permeability. The extended width and unloading checks set the scope of that claim. The distributed calculation is a structural sensitivity that explains why mid-stress unloading can improve without a wet fit. Neither calculation supports a single accuracy percentage for the complete cycle. An independent unloading or partial-reversal measurement at a different peak on a comparably prepared specimen would discriminate between threshold pairings; time-resolved OL-10 precompaction measurements could separately constrain a creep component.

## Reproduction

- [Frozen protocol](protocol.md) and [configuration at simulation time](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/commit/cef1b0ea953cf8d7fe1959c5aed12f4f4f930766).
- [MOOSE run and artifacts](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/50564121047), [MOOSE driver](../../scripts/ol10_distributed.py) and [workflow](../../.github/workflows/ol10-unloading.yml).
- [Wet trace extraction](../../scripts/digitize_ol10_wet.py), [extracted raster rows](wet_width_rows.csv.gz), [archived MOOSE predictions](predictions.zip), [scoring](../../scripts/score_ol10_unloading.py), [scores](scores.json), [floor check](../../scripts/check_ol10_floor.py), [floor results](floor.json) and [plot script](../../scripts/plot_ol10_unloading.py).

From an empty directory, unpack predictions.zip and decompress wet_width_rows.csv.gz. Run the commands below with the absolute repository path substituted for REPO. The scoring and plot scripts require NumPy, SciPy and Matplotlib.

```sh
python REPO/scripts/score_ol10_unloading.py wet_width_rows.csv REPO
python REPO/scripts/check_ol10_floor.py REPO
python REPO/scripts/plot_ol10_unloading.py wet_width_rows.csv
```

To repeat the independent wet digitization, extract the original JPEG from page 8 of the Utrecht PDF with `pdfimages -f 8 -l 8 -j PAPER.pdf native`. Run `python REPO/scripts/digitize_ol10_wet.py native-000.jpg` with NumPy and Pillow. The digitizer verifies the native JPEG checksum.
