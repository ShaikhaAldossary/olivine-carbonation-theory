"""Read Liu Figure 3d from the native figure; prepare OL-14 calibration and OL-15 check.
Run: python liu_brine_figure.py figure3.jpg calibration.json.
Coordinates are native crop pixels. In merged same-colour traces the plotted
band centre is an interval midpoint; sensitivity explicitly moves that centre.
"""
import json
import sys
from pathlib import Path
from statistics import median

import numpy as np
from scipy.stats import theilslopes
from ol11_observations import native
from liu_cycle_inputs import DRY, panel
from liu_lag_time import estimate, width
from liu_joint_lag import arms

SHA = 'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'
P = [60, 70, 80, 95, 110, 125, 140, 155, 165]
# Solid loading, solid return, dashed loading, dashed return; guides identify
# the trace, not the displacement used for scoring. Axes shared with OL-6.
GUIDES = {
    'OL14': ([255,128,255], [
        [298,320,347,378,410,441,469,498,518],
        [380,401,422,452,481,506,529,554,570],
        [323,346,368,401,430,460,487,517,535],
        [380,401,422,455,486,513,538,564,579]]),
    'OL15': ([64,0,76], [
        [250,270,291,319,347,373,397,422,437],
        [308,325,343,367,390,414,435,458,472],
        [234,253,272,299,324,350,373,397,413],
        [266,283,301,326,351,373,397,419,434]]),
}


def read_trace(mask, guides, idx, radius, midpoint_shift):
    pts=[]
    for y in range(283,422):
        p=(500.5-y)/1.314
        pred=[np.interp(p,P,g) for g in guides]
        x=round(pred[idx])
        xs=np.flatnonzero(mask[y,x-radius:x+radius+1])+x-radius
        # When a dry return shares the channel with a wet branch, constrain
        # its centre by the visible envelope; do not count it as resolved.
        near=min(abs(pred[idx]-v) for j,v in enumerate(pred) if j!=idx)
        merged=idx==3 and near<=5
        if not merged:
            for j,other in enumerate(pred):
                if j!=idx:
                    xs=xs[np.abs(xs-pred[idx])<=np.abs(xs-other)]
        if len(xs)==0 or np.ptp(xs)>2*radius or (len(xs)>1 and max(np.diff(xs))>2):
            continue
        v=np.median(xs)
        if merged:
            v=v+midpoint_shift*(max(xs)-min(xs))/2
        pts.append((p,float(v)/1.22,merged))
    return np.array(sorted(pts))


def local(trace,q):
    b=trace[abs(trace[:,0]-q)<=4]
    if len(b)<3:
        raise ValueError('Insufficient coverage at '+str(q))
    slope=theilslopes(b[:,1],b[:,0]).slope
    return float(np.median(b[:,1]+slope*(q-b[:,0])))


def summary(traces,level_pair):
    l,d=traces
    grid=np.arange(level_pair[0],level_pair[1]+1.)
    grid=[q for q in grid if all(min(abs(t[:,0]-q))<=2.5 for t in (l,d))]
    gaps=[np.interp(q,d[:,0],d[:,1])-np.interp(q,l[:,0],l[:,1]) for q in grid]
    assert len(grid)>=(level_pair[1]-level_pair[0])*.65
    return dict(span_um=local(d,140)-local(d,80),width_um=float(np.median(gaps)),
                paired_points=len(grid),merged_return_rows=int(sum(d[(d[:,0]>=level_pair[0])&(d[:,0]<=level_pair[1]),2])))


def evaluate(mask,g,r,shift):
    tr=[read_trace(mask,g,i,r,shift) for i in range(4)]
    wet=summary(tr[:2],(80,140))
    dry=summary(tr[2:],(80,140))
    tau=estimate(dry['span_um'],dry['width_um'])
    def base(lo,hi,denom=60):
        return median(width(p,240,3.7,tau,(wet['span_um']-62.4)/denom) for p in range(lo,hi+1))
    extra=wet['width_um']-base(80,140)
    out=dict(dry=dry,wet=wet,tau_min=tau,wet_lag_width_um=base(80,140),gamma=extra/dry['width_um'],
             gamma_rate_adjusted=(wet['width_um']-base(80,140,arms(tau,True)[0]))/dry['width_um'])
    for lo,hi in [(65,78),(143,158)]:
        out[str(lo)]=[summary(tr[:2],(lo,hi))['width_um'],base(lo,hi)]
    return out


def main():
    a=np.asarray(native(sys.argv[1],SHA),dtype=float)[525:1139,1050:2155]
    res={}
    for name,(color,g) in GUIDES.items():
        dist=np.linalg.norm(a-color,axis=2)
        nom=evaluate(dist<65,g,4,0)
        cases=[evaluate(dist<th,g,r,s)['gamma'] for th in (50,65,80)
               for r in (3,4,5) for s in (-1,0,1)]
        nom['gamma_reading_range']=[min(cases),max(cases)]
        res[name]=nom
    dry6=panel(a,'OL6',DRY['OL6'])['width_um']
    res['OL6_dry_width_um']=dry6
    res['stroke_um']=res['OL14']['gamma']*dry6
    for k in ('80-140','65','143'):
        c=res['OL15']
        obs,base=(c['wet']['width_um'],c['wet_lag_width_um']) if k=='80-140' else c[k]
        res.setdefault('OL15_check',{})[k]=dict(observed_um=obs,baseline_um=base,
                     predicted_um=base+res['OL14']['gamma']*c['dry']['width_um'])
    Path(sys.argv[2]).write_text(json.dumps(res,indent=2)+'\n')

if __name__=='__main__':
    main()
