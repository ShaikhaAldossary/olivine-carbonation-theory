"""Score original and distributed MOOSE exports against digitized observations.

Run from the solver artifact directory. Arguments: wet_width_rows.csv, repository root.
"""
import csv
import json
from pathlib import Path
from itertools import product
import sys

import numpy as np
from scipy.stats import theilslopes


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def curve(name):
    rows=read(name+'_prediction.csv')
    curves={}
    for side in ('load','unload'):
        limb=sorted((float(r['stress_mpa']), float(r['external_um']),float(r['closure_um']))
                    for r in rows if r['side']==side)
        grid,displacement,closure=np.asarray(limb).T
        curves[side]=(grid,displacement,closure)
    return curves


def limb(model,side,p,field=1):
    a=model[side]
    if np.min(p)<a[0][0] or np.max(p)>a[0][-1]:
        raise ValueError("Observation outside solver grid")
    return np.interp(p,a[0],a[field])


def compare_width(model,p,w):
    pred=limb(model,'unload',p)-limb(model,'load',p)
    dif=pred-w
    return dict(rows=len(p),mae_um=float(np.mean(abs(dif))),bias_um=float(np.mean(dif)),
                rows_narrower=int(np.count_nonzero(dif<0)),
                mape_pct=float(np.mean(abs(dif/w))*100))


def main():
    extraction=read(sys.argv[1])
    root=Path(sys.argv[2])
    original=json.loads((root/'docs/ol10-cycle-audit/loop_data.json').read_text())['nominal']
    results={}
    for case in ('aperture','aperture_distributed'):
        wet=curve(case)
        dry=curve('dry' if case=='aperture' else 'dry_distributed')
        p=np.array(original['rows'])
        result={'original_32':compare_width(wet,p,original['post'])}
        delta=(limb(wet,'unload',p)-limb(wet,'load',p))-(limb(dry,'unload',p)-limb(dry,'load',p))
        result['paired_change_mae_um']=float(np.mean(abs(delta-(np.array(original['post'])-original['pre']))))
        for lo,hi in ((80,140),(145,225)):
            scores={}
            for tol,r in product((35,55,75),(2,3,4)):
                rows=[row for row in extraction if int(row['tolerance'])==tol and int(row['radius_px'])==r
                      and lo<=float(row['effective_mpa'])<=hi]
                p=np.array([float(row['effective_mpa']) for row in rows])
                w=np.array([float(row['width_um']) for row in rows])
                scores[(tol,r)]=compare_width(wet,p,w)
            result[f'wet_{lo}_{hi}']=dict(nominal=scores[(55,3)],
                mape_range_pct=[min(v['mape_pct'] for v in scores.values()),max(v['mape_pct'] for v in scores.values())],
                mae_range_um=[min(v['mae_um'] for v in scores.values()),max(v['mae_um'] for v in scores.values())])
        for side,filename in [('load','post_left.csv'),('unload','post_right.csv')]:
            rows=read(root/'data/ol10-history'/filename)
            p=np.array([float(r['effective_MPa']) for r in rows])
            observed=60*theilslopes([1000*float(r['displacement_mm']) for r in rows],p).slope
            predicted=60*theilslopes(limb(wet,side,p),p).slope
            result[side]=dict(observed_um=observed,predicted_um=predicted,error_pct=100*(predicted/observed-1))
        nominal=[r for r in extraction if r["tolerance"]=="55" and r["radius_px"]=="3"]
        for lo,hi in [(80,140),(145,225),(205,225)]:
            rows=[r for r in nominal if lo<=float(r['effective_mpa'])<=hi]
            p=np.array([float(r['effective_mpa']) for r in rows])
            w=np.array([float(r['width_um']) for r in rows])
            key=f'wet_{lo}_{hi}'
            if key not in result:result[key]={'nominal':compare_width(wet,p,w)}
            result[key]['observed_width_slope_um_per_mpa']=float(theilslopes(w,p).slope)
            y=limb(wet,'unload',p)-limb(wet,'load',p)
            result[key]['predicted_width_slope_um_per_mpa']=float(theilslopes(y,p).slope)
        state=limb(wet,'unload',[100,140],2)
        result['closure_change_140_to_100_um']=float(state[0]-state[1])
        results[case]=result
    a,b=curve('dry'),curve('dry_distributed')
    results['max_dry_major_loop_difference_um']=max(float(np.max(abs(a[s][1]-b[s][1]))) for s in a)
    print(json.dumps(results,indent=2))


if __name__=='__main__':main()
