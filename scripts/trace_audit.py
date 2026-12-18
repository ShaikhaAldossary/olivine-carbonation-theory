"""OL-10 loop-width and state audit. Run with the native Figure 3 JPEG.

Uses the original OL-10 digitizer on PYTHONPATH (it also writes its four CSVs).
Use the repository's contact_transfer module for independent equilibrium.
"""
import json
from itertools import product

import numpy as np
from scipy.stats import theilslopes
from digitize_ol10 import extract, guides, levels
from contact_transfer import AREA, SAMPLES, fit, span, state

def width_audit(tolerance, radius):
    traces = {name:dict(extract(name,tolerance,radius,80,140)[0]) for name in guides}
    rows = sorted(set.intersection(*(set(trace) for trace in traces.values())))
    # Reject rows in which the two interior search corridors touch or overlap.
    rows = [p for p in rows if abs(np.interp(p, levels, guides['pre_right']) -
                                   np.interp(p, levels, guides['post_left'])) > 2*radius+1]
    pressure = np.array(rows)
    widths = {stage:np.array([1000*(traces[stage+'_right'][p]-traces[stage+'_left'][p])
                               for p in rows]) for stage in ('pre','post')}
    change = widths['post']-widths['pre']
    # Geometric loop midpoint. This is an observable, not an assumed elastic backbone.
    mids = {stage:np.array([500*(traces[stage+'_right'][p]+traces[stage+'_left'][p])
                              for p in rows]) for stage in ('pre','post')}
    center_slope = float(theilslopes(mids['post']-mids['pre'],pressure).slope)
    windows = {}
    for low, high in ((100,110),(125,135)):
        take = (pressure>=low)&(pressure<=high)
        if take.any():
            windows[str(low)] = dict(n=int(take.sum()),pre_um=float(np.median(widths['pre'][take])),
                                     post_um=float(np.median(widths['post'][take])),
                                     paired_change_um=float(np.median(change[take])))
    return dict(n=len(rows),midpoint_slope_change_um_per_mpa=center_slope,range_mpa=[min(rows),max(rows)],windows=windows,
                change_of_width_slope_um_per_mpa=float(theilslopes(change,pressure).slope),
                rows=rows,pre=widths['pre'].tolist(),post=widths['post'].tolist())

s=SAMPLES['OL10R']
old_mass=1000*AREA*s.final_h*(1-s.final_por)*3320
print('old mass',old_mass,'measured',s.dry_g)
sensitivity={}
for limb,target,obs in [('right',s.before,78.64491184658218),('left',SAMPLES['OL10L'].before,89.86629098360658)]:
    before=state(s,False)
    after=state(s,True)
    c=fit(target,before,1.04)
    changes={}
    prev=target
    for label,st in [('height',(after[0],*before[1:])),
                     ('porosity',(after[0],after[1],*before[2:])),
                     ('pressure',(after[0],after[1],after[2],before[3],0)),
                     ('density',after)]:
        val=span(c,st,1.04)
        changes[label]=val-prev
        prev=val
    needed=fit(obs,after,1.04)
    sensitivity[limb]=dict(contact_before=c,contact_required_if_fitted=needed,
                           required_percent_change=100*(needed/c-1),increments_um=changes)
nominal=width_audit(55,3)
scans=[]
for t,r in product((35,55,75),(2,3,4)):
    a=width_audit(t,r); scans.append(dict(tolerance=t,radius=r,**{k:v for k,v in a.items() if k not in ('rows','pre','post')}))
out=dict(nominal=nominal,scans=scans,mass_old_g=old_mass,sensitivity=sensitivity)
with open('loop_data.json','w') as f:json.dump(out,f,indent=2)
print('nominal', {k:v for k,v in nominal.items() if k not in ('rows','pre','post')})
print('scan',[(d['n'], round(d['change_of_width_slope_um_per_mpa'],3),list(d['windows'])) for d in scans])
print(sensitivity)
