"""Read only the OL-8 blue strain trace in Liu Fig. 4. See ol11_observations.py
for the native image checksum and pixel calibration. Output feeds the solver."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from ol11_observations import native


def extract(image, channel_limit):
    pixels = np.asarray(image)
    rows = []
    for x in range(347, 537):
        time = (x - 346.5) / 1.552
        column = pixels[70:210, x]
        blue = ((column[:, 0] < channel_limit) & (column[:, 1] < channel_limit)
                & (column[:, 2] > 125))
        y = np.flatnonzero(blue) + 70
        if len(y) >= 2 and np.ptp(y) <= 22 and max(np.diff(y)) <= 3:
            rows.append((time, (205.5 - np.median(y)) / 207.5))
    return np.array(rows)


def estimate(rows, width, first):
    # Equal time-bin weights. Exclude the fluid-switch pressure transient.
    groups = [rows[(rows[:, 0] >= t) & (rows[:, 0] < t + width)]
              for t in np.arange(first, 120, width)]
    t, strain = np.array([np.median(g, axis=0) for g in groups if len(g) >= 2]).T

    def solve(tau):
        model = np.column_stack((np.ones_like(t), -np.expm1(-t / tau)))
        coef = np.linalg.lstsq(model, strain, rcond=None)[0]
        return coef, np.mean((model @ coef - strain)**2)

    result = minimize_scalar(lambda tau: solve(tau)[1], bounds=(.1, 200), method='bounded')
    coef, mse = solve(result.x)
    assert result.success and coef[1] > 0 and .11 < result.x < 199
    return dict(tau_h=result.x, bins=len(t), offset_pct=coef[0],
                amplitude_pct=coef[1], rmse_percentage_points=np.sqrt(mse))


if __name__ == '__main__':
    image = native(sys.argv[1], '6b05f697da13d3fe58d8fc176ca72105e86e32eebd90ae3e91b178d7cb9a5426')
    rows = extract(image, 65)
    with open('ol8_clock_trace.csv', 'w') as f:
        w = csv.writer(f)
        w.writerow(['time_h', 'figure4_cumulative_strain_pct'])
        w.writerows(rows)
    cases = [estimate(extract(image, limit), width, first)['tau_h']
             for limit in (45, 65, 85) for width in (4, 5, 6) for first in (4, 6, 8)]
    clock = dict(nominal=estimate(rows, 5, 4), visible_columns=len(rows),
                 sensitivity_tau_h=[min(cases), max(cases)])
    Path('ol8_clock.json').write_text(json.dumps(clock, indent=2) + '\n')
