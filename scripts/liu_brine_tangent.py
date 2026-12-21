"""Estimate pressure-dependent specimen closure directly on OL-14 wet unloading.
The linear apparatus is removed before fitting a positive decreasing compliance.
"""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import least_squares
from liu_brine_figure import GUIDES,SHA,read_trace,native

def calibrate(a,threshold=65,radius=4):
    color,g=GUIDES['OL14']
    mask=np.linalg.norm(a-color,axis=2)<threshold
    tr=read_trace(mask,g,1,radius,0)
    p,u=tr[(tr[:,0]>=65)&(tr[:,0]<=158),:2].T
    y=u-1.04*p
    def motion(params):
        offset,cinf,amp,ps=params
        return offset+cinf*(p-110)+amp*ps*(-np.expm1(-(p-110)/ps))
    fit=least_squares(lambda v:motion(v)-y,[np.median(y),.1,.3,70],
                      bounds=([-np.inf,0,0,5],[np.inf,3,3,500]),loss='soft_l1',f_scale=1/1.22)
    _,cinf,amp,ps=fit.x
    return dict(permanent_compliance=cinf,excess_compliance_at_110=amp,closure_MPa=ps,
                points=len(p),donor_fit_mae_um=np.mean(abs(fit.fun)),min_MPa=65.,max_MPa=158.)

if __name__=='__main__':
    a=np.asarray(native(sys.argv[1],SHA),float)[525:1139,1050:2155]
    v=calibrate(a);v['reading_variants']=[calibrate(a,t,r) for t in (50,80) for r in (3,5)]
    Path(sys.argv[2]).write_text(json.dumps(v,indent=2)+'\n')
