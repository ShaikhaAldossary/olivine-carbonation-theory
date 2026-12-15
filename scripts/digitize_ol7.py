"""Read Liu et al. Fig. 3d at native resolution. Run on the first JPEG from
pdfimages -f 8 -l 8 -j Liu_2024_Dunite_Carbonation.pdf.pdf fig
(using the Utrecht repository PDF with its extra cover page).
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image

# Pixel coordinates relative to the lower-right panel crop. Anchors follow
# visible blue traces and determine search corridors, not measured endpoints.
TRACES = {
    "vacuum_right": [(75, 309), (90, 336), (110, 372), (130, 399), (145, 424)],
    "reacted_right": [(160, 422), (170, 434), (180, 448), (190, 463), (195, 471)],
}
INTERVALS = {"vacuum_right": (80, 140), "reacted_right": (165, 190)}
PX_PER_UM = 1.22
PX_PER_MPA = 1.314


def read_trace(mask, name, half_width):
    anchors = np.asarray(TRACES[name])
    lo, hi = INTERVALS[name]
    rows = []
    for y in range(mask.shape[0]):
        stress = (500.5 - y) / PX_PER_MPA
        if not lo - 3 <= stress <= hi + 3:
            continue
        center = np.interp(stress, anchors[:, 0], anchors[:, 1])
        xs = np.flatnonzero(mask[y])
        xs = xs[np.abs(xs - center) <= half_width]
        if len(xs):
            rows.append((stress, float(np.median(xs))))
    data = np.asarray(rows)
    if any(np.min(np.abs(data[:, 0] - p)) > 3 for p in (lo, hi)):
        raise ValueError("Missing endpoint pixels")
    fit = np.polynomial.Polynomial.fit(data[:, 0], data[:, 1], 2)
    span = (fit(hi) - fit(lo)) / PX_PER_UM
    return dict(span_um=float(span), rows=len(rows), x_low=float(fit(lo)),
                x_high=float(fit(hi)), rms_px=float(np.mean((fit(data[:, 0]) - data[:, 1])**2)**0.5))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jpeg", type=Path)
    args = parser.parse_args()
    digest = hashlib.sha256(args.jpeg.read_bytes()).hexdigest()
    if digest != "fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226":
        raise ValueError("Image differs from the calibrated source")
    rgb = np.asarray(Image.open(args.jpeg).crop((1050, 525, 2155, 1139)), dtype=int)
    contrast = np.minimum(rgb[:, :, 2]-rgb[:, :, 0], rgb[:, :, 2]-rgb[:, :, 1])
    results = {}
    for name in TRACES:
        nominal = read_trace(contrast > 65, name, 5)
        scans = [read_trace(contrast > threshold, name, width)["span_um"]
                 for threshold in (50, 65, 85, 100) for width in (4, 5, 6)]
        nominal["scan_range_um"] = [min(scans), max(scans)]
        results[name] = nominal
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
