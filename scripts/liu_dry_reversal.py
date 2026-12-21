"""Read only OL-11 dry loading/return on the high-stress limb of native Liu Fig. 3d."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from ol11_observations import native
from liu_brine_figure import SHA
from liu_cycle_inputs import DRY,panel

STRESSES=[185,190,195,200,205,210,215,220,225,230,235,240,245]
LOADING=[469,476,484,493,501,508,517,525,539,551,558,568,577]
RETURN=[506,513,521,528,535,543,550,558,566,573,579,585,590]

def extract(a,radius,threshold):
    mask=(np.linalg.norm(a-193,axis=2)<threshold)&(np.ptp(a,axis=2)<24)
    curves=[]
    for guide in (LOADING,RETURN):
        pts=[]
        for row in range(180,261):
            p=(500.5-row)/1.314
            if not STRESSES[0]<=p<=STRESSES[-1]:continue
            x=round(np.interp(p,STRESSES,guide))
            hit=np.flatnonzero(mask[row,x-radius:x+radius+1])+x-radius
            if len(hit) and np.ptp(hit)<=6 and (len(hit)==1 or max(np.diff(hit))<=2):
                pts.append((p,np.median(hit)))
        curves.append(np.array(sorted(pts)).T)
    grid=[p for p in range(186,245) if all(min(abs(z[0]-p))<=1.6 and min(z[0])<=p<=max(z[0]) for z in curves)]
    if len(grid)<18: raise ValueError('Dry reversal not resolved')
    gaps=(np.interp(grid,*curves[1])-np.interp(grid,*curves[0]))/1.22
    return np.array(grid),gaps

def calibration(a,radius=4,threshold=42):
    p,gap=extract(a,radius,threshold)
    w=panel(a,'OL11',DRY['OL11'],radius,threshold)['width_um']
    mid=(250+3.4)/2
    def calc(x,p):
        scale,shape=np.exp(x)
        return w*(-np.expm1(-((250-p)/scale)**shape))/(-np.expm1(-((250-mid)/scale)**shape))
    # Equal weight per readable stress level. Robust 1-pixel residual scale.
    fit=least_squares(lambda x:calc(x,p)-gap,np.log([35.,1.]),loss='soft_l1',f_scale=1/1.22,
                      bounds=(np.log([2,.15]),np.log([160.,4.])))
    return dict(scale_MPa=float(np.exp(fit.x[0])),shape=float(np.exp(fit.x[1])),dry_width_um=w,
                points=len(p),pressure_min=int(min(p)),pressure_max=int(max(p)),
                dry_reversal_mae_um=float(np.mean(abs(calc(fit.x,p)-gap))))
if __name__=='__main__':
    a=np.asarray(native(sys.argv[1],SHA),float)[525:1139,1050:2155]
    out=calibration(a)
    out['reading_variants']=[calibration(a,r,t) for r in (3,5) for t in (32,52)]
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n')
