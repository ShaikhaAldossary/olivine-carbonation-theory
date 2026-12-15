# Does the carbonate-contact model transfer to OL-7?

The model predicted **30.69 µm** of external axial displacement during unloading from 190 to 165 MPa effective stress. The OL-7 trace in Liu et al. gives **29.19 µm**, a difference of **+1.50 µm (5.14%)**. This comparison tests the transfer of the OL-6 contact calibration to a specimen reacted at much lower stress. The external displacement includes substantial apparatus deformation.

## Specimen and model inputs

OL-6 and OL-7 underwent flow-through of CO₂-saturated brine at 150 °C and 10 MPa pore pressure. During reaction, the effective axial stress was 15 MPa for OL-6 and 1 MPa for OL-7. The higher pressures quoted in the displacement comparison refer to the subsequent mechanical unloading cycle. The fixed-state calculation uses measured composition and geometry to predict the elastic unloading response. Reaction progress, permeability changes and hysteresis are outside its scope. [Liu et al. (2024), Fig. 3d and Tables 1–3 and 8](https://doi.org/10.1016/j.ijrmms.2024.105886)

| OL-7 quantity | Value used |
|---|---:|
| Pre-reaction height and porosity | 4.910 mm and 25.7% |
| End-of-reaction height and porosity, used as the reference for unloading | 4.924 mm and 18.4% |
| Final dry mass and magnesite mass fraction | 3.691 g and 13.57% |
| Vessel bore diameter | 19.3 mm |
| Pre-reaction external displacement over 80–140 MPa | 79.81 µm |
| Apparatus compliance assumed for both intervals | 1.04 µm/MPa |

The pre-reaction displacement sets OL-7's initial contact factor (0.09497). The factor after reaction (0.13622) follows from the measured bulk magnesite volume fraction and the coefficient fitted on OL-6 (3.74739). The OL-7 post-reaction displacement is used only for scoring. The calculation treats the non-magnesite fraction as a matrix with forsterite elastic moduli and takes end-of-reaction geometry as a proxy for the mechanical cycle.

## Reading the experiment

Figure 3d plots external axial displacement against effective axial stress. For OL-7, the right-hand dashed blue limb supplies the vacuum baseline. Overlap makes the post-reaction unloading assignment ambiguous over 80–140 MPa. The secondary comparison uses the more clearly traceable right-hand solid blue limb at 165–190 MPa. It tests a different stress interval from the OL-11 benchmark.

The digitizer works on the native embedded JPEG. Axis ticks give 1.220 pixels per µm horizontally and 1.314 pixels per MPa vertically. A local quadratic fit to the median blue pixel in each visible row estimates the endpoints. The pre-reaction fit uses 52 rows and the post-reaction fit uses 41 rows, including up to 3 MPa on either side. The colour thresholds and search corridors appear in the script. The grey traces below are OL-7 pixels that pass the colour filter, and the blue marks show the selected row medians.

![OL-7 trace selections](ol7-trace-selection.svg)

## Comparison and uncertainty

| Displacement at 165–190 MPa | From the plotted experiment | Model | Model minus experiment |
|---|---:|---:|---:|
| External instrument reading | 29.19 µm | 30.69 µm | +1.50 µm (+5.14%) |
| Specimen displacement after nominal apparatus subtraction | 3.19 µm | 4.69 µm | +1.50 µm (+47.0%) |

The assumed frame contribution is 26.00 µm, about 89% of the observed external span. It comes from scaling the paper's approximate 0.26 mm apparatus displacement at 250 MPa. Holding the predicted specimen movement fixed, a local frame compliance of 0.980 µm/MPa would account for the observed total. This is about 5.8% below the nominal slope. The paper's single approximate distortion value cannot resolve whether the frame or the specimen accounts for the residual.

Changing the colour threshold and search width gives 29.09–29.21 µm for the fitted post-reaction span. Reading the median pixels directly at the two nearest raster rows gives 28.28 µm (8.54% external error). Shifting each observed endpoint horizontally by two pixels in opposite directions gives 25.91–32.47 µm. Applying the same perturbation only to the pre-reaction input gives predictions of 29.81–31.58 µm. These are sensitivity calculations conditional on the selected limb. They do not quantify experimental variability or uncertainty in local frame compliance.

The predicted external movement lies within the two-pixel sensitivity range. The plot can support a secondary check on total displacement, but the inferred 3.19 µm specimen movement is of the same order as the digitization sensitivity. OL-11 remains the primary quantitative benchmark.

## Reproduction

| File | Role |
|---|---|
| [digitize_ol7.py](../../scripts/digitize_ol7.py) | Extracts pre- and post-reaction trace spans and tests the effects of threshold and corridor width. Checks the source JPEG digest. |
| [ol7_digitization.json](../../scripts/ol7_digitization.json) | Records the digitized span, endpoints, pixel residual and sensitivity for each limb. |
| [carbonate_contacts.py](../../scripts/carbonate_contacts.py) | Calibrates the carbonate-contact relation on OL-6 and applies it to the pre-reaction OL-7 contact factor. |
| [contact_transfer.py](../../scripts/contact_transfer.py) | Solves homogeneous confined equilibrium and converts specimen movement to external displacement over the specified stress interval. |
| [ol7_transfer.py](../../scripts/ol7_transfer.py) | Sets the OL-7 inputs, calculates errors and sensitivity, and cross-checks the equilibrium result against MOOSE when given the application and input paths. |
| [run_ol11_minerals.py](../../scripts/run_ol11_minerals.py) | Builds the confined MOOSE input deck, runs the solver and reads displacements, reaction forces, pore pressure and phase masses. |
| [GitHub Actions workflow](../../.github/workflows/chapter2-ol7-transfer.yml) | Builds MOOSE in the pinned runtime and saves the generated deck, solver log, CSV and result JSON as a run artifact. |

From the repository root, run the following with Python 3, Pillow, NumPy and Poppler. Use the Utrecht PDF with the repository cover page. The distributed JSON permits a solver rerun without digitizing the figure again.

```bash
pdfimages -f 8 -l 8 -j "$LIU_PDF" /tmp/liu-fig
python3 scripts/digitize_ol7.py /tmp/liu-fig-000.jpg
python3 scripts/ol7_transfer.py
```

The [completed MOOSE run](https://github.com/ShaikhaAldossary/olivine-carbonation-theory/actions/runs/49591644843) returned 30.69375449306 µm. The independently evaluated equilibrium reduction gave 30.69375449308 µm. The workflow checked the applied force and pore pressure at both endpoints. The [recorded results](ol7_results.json) contain the values printed by the solver driver.
