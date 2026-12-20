"""On the recorded OL-9 post-hold programme, can any passive mixture of
first-order recoverable modes match slope, loop width and low-hold recovery?
Displacements are external piston travel. All optimization is on OL-9 only."""
import json
import math
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from liu_recorded_cycle import record, sample
from liu_cycle_inputs import time_limb
from ol11_observations import native
from liu_lag_time import advance


def features(p,y,up,down,x):
    grid=np.arange(80.,141.,2)
    u=sample(p,y,up,grid)
    d=sample(p,y,down,grid)
    span=60*np.polyfit(grid,d,1)[0]
    recovery=np.mean(y[(x>=680)&(x<=684)])-np.mean(y[(x>=736)&(x<=740)])
    return np.array([span,np.mean(d-u),recovery])


def main():
    a=np.asarray(native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226')).astype(float)
    t,p,up,down,_,x=record(a,True)
    grid=np.arange(80.,141.,2)
    obs_up=np.interp(grid,*time_limb(a,True,True,95))
    obs_down=np.interp(grid,*time_limb(a,True,False,95))
    def level(start,end):
        centers=[]
        for i in range(start,end+1):
            ys=np.flatnonzero(a[865:889,i].max(axis=1)<95)
            if len(ys): centers.append(-np.median(ys)*800/404.5)
        return np.mean(centers)
    obs=np.array([60*np.polyfit(grid,obs_down,1)[0],np.mean(obs_down-obs_up),level(680,684)-level(736,740)])
    elastic=features(p,p,up,down,x)
    def high_window(start,end):
        vals=[]
        for col in range(start,end+1):
            pixels=np.flatnonzero(a[710:755,col].max(axis=1)<95)
            if len(pixels): vals.append(-np.median(pixels)*800/404.5)
        return np.mean(vals)
    high_measured=high_window(574,593)-high_window(249,268)
    data={'high_window_observed_um':high_measured,'observed_external':dict(zip(['span_um','mean_width_um','mean_window_recovery_um'],obs))}
    for maxtime in (10.,60.,600.):
        tau_values=np.geomspace(.01,maxtime,160)
        # For long modes, include the measured first loading ramp (~10 min)
        # and 60 min hold before starting the subsequent recorded unload.
        collection=[elastic]
        high_features=[0.]
        for tau in tau_values:
            pre=advance(15,15,240,10,tau)
            start=advance(pre,240,240,60,tau)
            def mid_level(cols):
                return np.mean([advance(pre,240.,240.,(k-230)/382*60,tau) for k in cols])
            high_features.append(mid_level(range(574,594))-mid_level(range(249,269)))
            y=[start]
            for i in range(1,len(t)):
                y.append(advance(y[-1],p[i-1],p[i],t[i]-t[i-1],tau))
            collection.append(features(p,np.array(y),up,down,x))
        mat=np.array(collection).T
        cases={}
        for frame in (.94,1.04,1.14):
            target=obs-frame*elastic
            intervals={}
            for tol in (0.,2.):
                base=mat[:2]
                res=linprog(mat[2],A_ub=np.vstack([base,-base]),
                            b_ub=np.r_[target[:2]+tol,-target[:2]+tol],
                            bounds=(0,None),method='highs')
                if not res.success:
                    assert res.status==2
                    intervals[str(tol)]=dict(feasible=False)
                    continue
                upper=np.vstack([base,-base,high_features])
                rhs=np.r_[target[:2]+tol,-target[:2]+tol,high_measured+tol]
                limited=linprog(mat[2],A_ub=upper,b_ub=rhs,bounds=(0,None),method='highs')
                assert limited.success or limited.status==2
                selected=[('instantaneous' if i==0 else f'{tau_values[i-1]:.4g} min',round(float(c),5))
                          for i,c in enumerate(res.x) if c>1e-8]
                intervals[str(tol)]=dict(feasible=True,min_external_recovery_um=res.fun+frame*elastic[2],
                                         total_equilibrium_compliance_um_per_MPa=sum(res.x),components=selected,
                                         inferred_previous_high_hold_um=float(np.dot(high_features,res.x)),
                                         high_hold_constrained_min_um=(limited.fun+frame*elastic[2] if limited.success else None))
            cases[str(frame)]=intervals
        data[str(maxtime)]=cases
    Path('recovery_bounds.json').write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    main()
