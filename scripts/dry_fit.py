"""Fit one generalized play element to dry OL-10 displacements only.
Usage: python dry_fit.py fig-000.jpg
"""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.optimize import least_squares
from scipy.special import betainc

# Native Figure 3d dry dashed limbs. At low stress the inner dry trace and
# solid wet trace intersect. Use only the unambiguous sections.
GUIDES = {
    "load": [(15,118),(20,125),(25,134),(30,147),(35,153),(45,181),(55,202),(65,222),(75,242),(85,258),
             (95,276),(105,293),(115,311),(125,327),(135,343),(145,360),
             (155,379),(165,396),(175,411),(185,427),(195,445),(205,461),
             (215,475),(225,492),(235,511),(245,528)],
    "unload": [(100,340),(105,347),(115,364),(125,380),(135,396),(145,411),
               (155,427),(165,442),(175,455),(185,468),(195,478),(205,490),
               (215,504),(225,514),(235,526),(245,537)]}
FRAME = 1.04
MIN_MPA, MAX_MPA = 3.4, 250.


def dry_data(file):
    if hashlib.sha256(Path(file).read_bytes()).hexdigest() != "fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226":
        raise ValueError("Use the native Utrecht Figure 3 JPEG")
    a = np.asarray(Image.open(file).crop((1050,525,2155,1139)),dtype=float)
    mask = np.linalg.norm(a-[129,130,5],axis=2)<=55
    rows = []
    for side, guide in GUIDES.items():
        p, x = np.array(guide).T
        for y in range(165,488):
            stress = (500.5-y)/1.314
            if not p.min()<=stress<=p.max(): continue
            center = np.interp(stress,p,x)
            xs = np.flatnonzero(mask[y])
            xs = xs[np.abs(xs-center)<=3]
            if xs.size:
                # Reserve entire stress bands for spatially blocked checking.
                use = not (25<=stress<=35 or 100<=stress<=110 or 125<=stress<=135 or 195<=stress<=205)
                rows.append((stress, side, (float(np.median(xs))-141)/1.22,use))
    return rows


def dry_elastic(p, contact):
    j=np.ones_like(p)
    for _ in range(7):
        g=80.5e3*2/3
        k=128.2e3
        v=g*(j**(1/3)-j**(-5/3))+k*np.log(j)/j
        dv=g*(j**(-2/3)+5*j**(-8/3))/3+k*(1-np.log(j))/j**2
        j-=(p/(.743*contact)+v)/dv
    return 5030*(1-j)


def bounds(p, par):
    _,_,amplitude,a,b,da,db=par
    t=np.clip((np.asarray(p)-MIN_MPA)/(MAX_MPA-MIN_MPA),0,1)
    return amplitude*betainc(a+da,b,t),amplitude*betainc(a,b+db,t)


def main():
    data=dry_data(sys.argv[1])
    p=np.array([r[0] for r in data])
    left=np.array([r[1]=='load' for r in data])
    x=np.array([r[2] for r in data])
    train=np.array([r[3] for r in data])
    def residual(par):
        contact=par[0]
        offset=par[1]
        lo,hi=bounds(p,par)
        return FRAME*p + dry_elastic(p,contact) + offset + np.where(left,lo,hi)-x
    # The lowest traceable monotonic loading segment is near 15 MPa and -19 um.
    # Subtracting elastic and frame motion there gives a plotted datum near -36 um.
    # Its bracket keeps the offset from compensating for unresolved reversal behaviour.
    # Convert the bounds to below-zero plot offsets only; slip amplitudes remain positive.
    limits=([.012,-40,1,.15,.15,0,0],[.85,-32,250,8,8,12,12])
    seeds=[[.18,-36,100,1,1,1,2],[.4,-36,100,.5,.7,1,4],[.1,-36,70,.4,1,2,2]]
    fits=[least_squares(lambda par:residual(par)[train],seed,bounds=limits,
                        x_scale="jac",max_nfev=1600) for seed in seeds]
    best=min(fits,key=lambda f:f.cost)
    if not best.success:raise RuntimeError(best.message)
    par=best.x
    metrics={}
    for label,sel in [('training',train),('withheld',~train)]:
        metrics[label]={'rows':int(sel.sum()),'rmse_um':float(np.mean(residual(par)[sel]**2)**.5)}
    table=np.linspace(0,250,1001)
    low,high=bounds(table,par)
    assert np.min(high-low)>-1e-10 and min(np.min(np.diff(b)) for b in (low,high))>=-1e-10
    out=dict(names=['contact','dry_plot_offset_um','amplitude_um','a','b','da','db'],
             parameters=par.tolist(),metrics=metrics,stress_range_mpa=[MIN_MPA,MAX_MPA])
    Path('dry_parameters.json').write_text(json.dumps(out,indent=2)+'\n')
    with open('dry_observations.csv','w') as f:
        w=csv.writer(f);w.writerow(['stress_mpa','side','external_um','training']);w.writerows(data)
    np.savetxt('dry_envelopes.csv',np.c_[table,low*1e-6,high*1e-6],delimiter=',',
               header='effective_mpa,lower_m,upper_m',comments='')
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
