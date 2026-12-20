"""Read the outer dash-dot blue OL-7 vacuum return in Liu Fig. 3d."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import theilslopes
from ol11_observations import native


def read(panel, radius, threshold):
    distance = np.linalg.norm(panel - [0, 0, 230], axis=2)
    data = []
    for y in range(316, 397):
        stress = (500.5 - y) / 1.314
        if not 80 <= stress <= 140:
            continue
        guide = round(np.interp(stress, [80, 90, 100, 110, 120, 130, 140],
                                [317.5, 335.5, 354, 369, 386, 401, 415]))
        xs = np.flatnonzero(distance[y, guide-radius:guide+radius+1] < threshold)
        if len(xs) and np.ptp(xs) <= 5:
            data.append((stress, (guide-radius+np.median(xs)-141) / 1.22))
    x, y = np.array(data).T
    return dict(rows=len(x), pressure_range_MPa=[min(x), max(x)], span_um=60*theilslopes(y, x).slope)


if __name__ == '__main__':
    image = native(sys.argv[1], 'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226')
    panel = np.asarray(image.crop((1050, 525, 2155, 1139)), dtype=float)
    spans = [read(panel, r, s)['span_um'] for r in (3, 4, 5) for s in (80, 100, 120)]
    result = dict(nominal=read(panel, 4, 100), sensitivity_span_um=[min(spans), max(spans)])
    Path('ol7_dry.json').write_text(json.dumps(result, indent=2)+'\n')
