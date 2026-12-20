"""Read OL-9's time-aligned load and displacement from Liu Fig. 3a,c.
Run with the Figure 3 JPEG from pdfimages. Only OL-9 supplies calibration."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import theilslopes
from ol11_observations import native


def centers(a, lo, hi, x, threshold, blue):
    pixels = a[lo:hi, x]
    mask = ((pixels[:, 0] < threshold) & (pixels[:, 1] < threshold) & (pixels[:, 2] > 145)
            if blue else pixels.max(axis=1) < threshold)
    y = np.flatnonzero(mask) + lo
    if len(y) >= 1 and np.ptp(y) < 21:
        return np.median(y)
    return None


def span(a, dry, x0, x1, threshold, interval):
    loads, disps = [], []
    for x in range(x0, x1+1):
        p = centers(a, 220 if dry else 787, 430 if dry else 952, x, threshold, True)
        u = centers(a, 95 if dry else 730, 205 if dry else 837, x, threshold, False)
        if p is None or u is None:
            continue
        stress = (503.5-p)/(462/300) if dry else (1059.5-p)/1.6-10
        if interval[0] <= stress <= interval[1]:
            loads.append(stress)
            disps.append(-u*(800/402 if dry else 800/404.5))
    assert len(loads) >= 12 and np.ptp(loads) > 44
    return float(60*theilslopes(disps, loads).slope), len(loads)


def calibration(a, threshold=95, interval=(80, 140)):
    return {name: span(a, dry, x0, x1, threshold, interval)[0]
            for name, dry, x0, x1 in [('dry_II_um', True, 791, 819),
                                      ('wet_VII_um', False, 634, 666),
                                      ('wet_VIII_um', False, 839, 871)]}


def hold(a):
    # 250 MPa plateau, t in hours. Reference its start at x=230 and its end at 612.
    trace = []
    for x in range(231, 612):
        elapsed = (x-230)/382
        y = centers(a, 710, 759, x, 95, False)
        if y is not None and .02 < elapsed < .98:
            trace.append((elapsed, -y*800/404.5))
    t, u = np.array(trace).T
    def profile(tc):
        h = np.log1p(t/tc)/np.log1p(1/tc)
        design = np.column_stack((np.ones_like(h), h))
        offset, amp = np.linalg.lstsq(design, u, rcond=None)[0]
        return amp, np.mean((offset+amp*h-u)**2)
    opt = minimize_scalar(lambda z: profile(np.exp(z))[1], bounds=(-12, 2), method='bounded')
    tc = float(np.exp(opt.x))
    amp, mse = profile(tc)
    with open('ol9_hold_trace.csv', 'w') as f:
        writer = csv.writer(f)
        writer.writerow(['time_h', 'travel_relative_to_first_readable_um'])
        writer.writerows(zip(t, u-u[0]))
    assert amp > 0 and opt.success
    return dict(tau_h=tc, full_hold_amplitude_um=amp, rmse_um=np.sqrt(mse), columns=len(t))


if __name__ == '__main__':
    a = np.asarray(native(sys.argv[1], 'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'))
    nominal = calibration(a)
    variants = [calibration(a, c, (low, 220-low)) for c in (75, 95, 115) for low in (80,82,84)]
    nominal['slope_read_ranges_um'] = {k:[min(v[k] for v in variants),max(v[k] for v in variants)]
                                       for k in variants[0]}
    nominal['hold'] = hold(a)
    Path('ol9_history_calibration.json').write_text(json.dumps(nominal, indent=2)+'\n')
