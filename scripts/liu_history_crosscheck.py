"""Independent read of OL-9 return branches in the stress-displacement panel.
The primary calibration uses the time panels, not these guides."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import theilslopes
from ol11_observations import native


def trace(a, guide, radius, level):
    color = np.linalg.norm(a-[255,125,0], axis=2)
    points = []
    for y in range(316,397):
        stress = (500.5-y)/1.314
        if 80<=stress<=140:
            x = round(np.interp(stress,np.arange(80,141,10),guide))
            pix = np.flatnonzero(color[y,x-radius:x+radius+1]<level)
            if len(pix) and np.ptp(pix)<=5 and (len(pix)==1 or max(np.diff(pix))<=2):
                points.append((stress,(x-radius+np.median(pix)-141)/1.22))
    x,y=np.array(points).T
    return dict(span_um=60*float(theilslopes(y,x).slope), rows=len(x),
                sampled_pressure_MPa=[min(x),max(x)])


if __name__ == '__main__':
    image=native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226')
    a=np.asarray(image.crop((1050,525,2155,1139)),dtype=float)
    result={}
    for name,guide in [('dry',[360,377.5,394.5,412,428,444.5,460]),
                       ('reacted',[307,326,344,360,374,388,400.5])]:
        values=[trace(a,guide,r,l)['span_um'] for r in (3,4,5) for l in (65,85,105)]
        result[name]=trace(a,guide,4,85)
        result[name]['extraction_range_um']=[min(values), max(values)]
    Path('ol9_panel_d_check.json').write_text(json.dumps(result,indent=2)+'\n')
