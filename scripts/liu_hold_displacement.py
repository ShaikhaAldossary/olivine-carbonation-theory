"""Digitize the time-dependent displacement during Liu OL-9's high-load holds.
Supply the native Figure 3 JPEG extracted with pdfimages. All windows stay on
the applied-stress plateau and exclude the ramp and unloading."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import theilslopes
from ol11_observations import native


def measure(a, left, right, band, load_y, px_per_mm, trim, threshold):
    def level(f_start, f_end):
        x0, x1 = [round(left + fraction*(right-left)) for fraction in (f_start, f_end)]
        centers = []
        for x in range(x0, x1+1):
            blue = a[load_y-1:load_y+2, x]
            assert np.any((blue[:, 2] > 140) & (blue[:, 0] < 125) & (blue[:, 1] < 125))
            col = a[band[0]:band[1], x]
            ys = np.flatnonzero(np.max(col, axis=1) < threshold)
            if len(ys) and np.ptp(ys) <= 5:
                centers.append(np.median(ys)+band[0])
        assert len(centers) >= (x1-x0)*.65
        return float(np.median(centers))
    first = level(trim, trim+.05)
    last = level(.95-trim, 1-trim)
    return (first-last)*1000/px_per_mm


def ramp(a, first, last, black_limit, blue_limit, low=80, high=140):
    # Read axial displacement (black) and total load (blue) in each time
    # column independently. Both ramps are wet at a mean pressure of 10 MPa.
    points = []
    for x in range(first, last+1):
        col = a[755:990, x]
        blue = np.flatnonzero((col[:, 0] < blue_limit) & (col[:, 1] < blue_limit)
                              & (col[:, 2] > 145)) + 755
        black = np.flatnonzero(np.max(col, axis=1) < black_limit) + 755
        blue = blue[blue < 955]  # excludes the cyclic-loading label
        if not len(blue) or not len(black) or np.ptp(blue)>18 or np.ptp(black)>16:
            continue
        stress = (1059.5 - np.median(blue))/1.6 - 10
        if low <= stress <= high:
            points.append((stress, (1009-np.median(black))*.8/404.5*1000))
    stress, motion = np.array(points).T
    assert len(stress)>=10 and np.ptp(stress)>47
    return dict(columns=len(stress), effective_stress_range_MPa=[min(stress), max(stress)],
                travel_per_60MPa_um=60*float(theilslopes(motion, stress).slope))


if __name__ == '__main__':
    a = np.asarray(native(sys.argv[1], 'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'))
    results = {}
    for label, settings in [('OL9_StepI_vacuum', (215, 598, (69, 94), 119, (468.5-66.5)/.8)),
                            ('OL9_StepVII_reacted', (230, 612, (710, 754), 660, (1009-604.5)/.8))]:
        values = [measure(a, *settings, trim, threshold) for trim in (.04, .05, .06)
                  for threshold in (65, 85, 105)]
        central = measure(a, *settings, .05, 85)
        results[label] = dict(hold_travel_um=central,
                              digitization_and_window_range_um=[min(values), max(values)])
    for label, first, last in [('StepVII_first_loading', 180, 213), ('StepVIII_reloading', 758, 788)]:
        values = [ramp(a, first, last, b, u)['travel_per_60MPa_um']
                  for b in (75, 95, 115) for u in (95, 115, 135)]
        result = ramp(a, first, last, 95, 115)
        result['mask_sensitivity_um'] = [min(values), max(values)]
        results[label] = result
    Path('ol9_hold.json').write_text(json.dumps(results, indent=2)+'\n')
