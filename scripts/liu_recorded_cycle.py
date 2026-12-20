"""Recover OL-9's actual load programme and test it in the 1D constitutive reduction.
Use the native Fig. 3 JPEG, cycle_inputs.json, ol9_history_calibration.json.
Compare the measured OL-9 lower hold as independent data."""
import csv
import json
import math
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.stats import theilslopes
from ol11_observations import native
from liu_lag_time import advance, estimate
from liu_joint_lag import fit_pair
from check_history_equilibrium import mineral_stress
from contact_transfer import AREA, fit


def record(a,wet):
    if wet:
        anchors=[610,612,676,744,810,816,882,904]
        Y=[659.5,659.5,1019,1019,659.5,659.5,1019,1019]
        origin,scale,pore,pxh=1059.5,1.60,10.,382.
    else:
        anchors=[596,598,661,702,766,771,833,839]
        Y=[118.,118.,497.5,497.5,118.,118.,497.5,497.5]
        origin,scale,pore,pxh=503.5,462/300,0.,383.
    xs=np.arange(anchors[0],anchors[-1]+1); raw=[]
    for x in xs:
        guide=round(np.interp(x,anchors,Y));lo=guide-14
        col=a[lo:guide+15,x]; blue=np.flatnonzero((col[:,0]<115)&(col[:,1]<115)&(col[:,2]>145))
        if len(blue):
            groups=np.split(blue,np.flatnonzero(np.diff(blue)>1)+1)
            g=min(groups,key=lambda g:abs(np.median(g)+lo-guide))
            raw.append((x,(origin-np.median(g)-lo)/scale-pore))
    p=np.interp(xs,*np.array(raw).T)
    up=(xs>=anchors[3])&(xs<=anchors[4]);down=(xs>=anchors[5])&(xs<=anchors[6])
    t=(xs-xs[0])*60/pxh
    lower=(xs>=anchors[2]+4)&(xs<=anchors[3]-4)
    upper=(xs>=anchors[4]+1)&(xs<=anchors[5]-1)
    middle=up&(p>=60)&(p<=180)
    summary=dict(total_lower_MPa=float(np.median(p[lower])+pore),total_upper_MPa=float(np.median(p[upper])+pore),
                 lower_dwell_min=(anchors[3]-anchors[2])*60/pxh,
                 measured_up_MPa_per_min=float(theilslopes(p[middle],t[middle]).slope),
                 blue_columns=len(raw),total_columns=len(xs))
    return t,p,up,down,summary,xs


def sample(p,y,mask,levels):
    order=np.argsort(p[mask]);return np.interp(levels,p[mask][order],y[mask][order])


def measures(p,y,up,down):
    grid=np.arange(80.,141.,2); curve=sample(p,y,down,grid)
    return float(curve[-1]-curve[0]),float(np.median(curve-sample(p,y,up,grid)))


def fit_signal(rec,span,width):
    t,p,up,down,*_=rec
    def evaluate(tau):
        y=[p[0]]
        for i in range(1,len(t)):
            y.append(advance(y[-1],p[i-1],p[i],t[i]-t[i-1],tau))
        travel,gap=measures(p,np.array(y),up,down)
        comp=(span-62.4)/travel
        return comp,gap*comp-width
    tau=brentq(lambda z:evaluate(z)[1],.01,5.)
    return tau,evaluate(tau)[0]


def replay(rec,spec,tau,gain,scale,viscosity):
    t,p,up,down,_,xs=rec
    h,por,m0,m,span=spec
    rho=m0*.001/(AREA*h*(1-por))
    c=fit(span,(h,por,0.,rho,0.),1.04)
    host=(m0-m*(2*.084313+.060083-2*.044010)/(2*.084313))*.001/(AREA*h*rho)
    mag=m*.001/(AREA*h*3000)
    def base(j):
        return mineral_stress(j,1e7,host,c,128.2e9,80.5e9)+mineral_stress(j,1e7,mag,c,114.7e9,69.9e9)-1e7
    lock=brentq(lambda j:base(j)+250e6,.9,1.02)
    strain=[lock]
    for i in range(1,len(t)):
        dt=(t[i]-t[i-1])/60
        last=strain[-1]
        def balance(j):
            return scale*(base(j)+250e6)-250e6+gain*(j-lock)+viscosity*(j-last)/dt+(p[i]+10)*1e6
        strain.append(brentq(balance,.9,1.03))
    travel=(1-np.array(strain))*h*1e6+1.04*p
    length,width=measures(p,travel,up,down)
    hold=lambda lo,hi:np.median(travel[(xs>=lo)&(xs<=hi)])
    return dict(tau_min=tau,wet_span_um=length,wet_width_um=width,
                low_hold_recovery_um=float(hold(680,684)-hold(736,740)))


if __name__=='__main__':
    a=np.asarray(native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'))
    inp,cal=[json.loads(Path(v).read_text()) for v in sys.argv[2:4]]
    dry,wet=record(a,False),record(a,True)
    td,cd=fit_signal(dry,cal['dry_II_um'],inp['OL9']['dry'])
    tw,cw=fit_signal(wet,cal['wet_VIII_um'],inp['OL9']['wet'])
    gain=.004957e12*(1/cw-1/cd)
    h5=.004957
    # Low-load hold: compare displacement-window medians on the same time interval.
    def median_y(x0,x1):
        values=[]
        for x in range(x0,x1+1):
            q=np.flatnonzero(a[865:889,x].max(axis=1)<95)
            if len(q):values.append(np.median(q))
        return float(np.median(values))
    obs_hold=(median_y(736,740)-median_y(680,684))*800/404.5
    out=dict(dry_load_record=dry[4],wet_load_record=wet[4],observed_OL9_recovery_um=obs_hold,
             recorded_donor=dict(dry_tau_min=td,wet_tau_min=tw,equilibrium_gain_GPa=gain/1e9))
    for name,h,phi,m0,m,ds,w0,ws in [('OL9',h5,.272,3.507,0.,cal['dry_II_um'],inp['OL9']['dry'],77.5890720199),
                    ('OL6',.005883,.261,4.225,4.368*.0919,94.43,inp['OL6']['width_um'],83.01363982342),
                    ('OL11',.0049,.252,3.559,.36751318436127,87.0113493064,inp['OL11']['width_um'],78.67176783692)]:
        spec=(h,phi,m0,m,ds)
        tau=estimate(ds,w0)
        out[name+'_unchanged_parameters']=replay(wet,spec,tau,5.836565817807515e9,1.,
                                                 h*60e12/(ws-62.4)*tau/60)
        d,c=(td,cd) if name=='OL9' else fit_pair(ds,w0,False)
        eq=h*1e12/c
        t=d*tw/td
        out[name+'_recorded_joint']=replay(wet,spec,t,gain,eq/(h*60e12/(ds-62.4)),(eq+gain)*t/60)
    Path('recorded_history.json').write_text(json.dumps(out,indent=2)+'\n')
    with open('OL9_recorded_loading.csv','w') as f:
        w=csv.writer(f);w.writerow(['time_since_first_unload_min','effective_axial_MPa']);w.writerows(zip(wet[0],wet[1]))
