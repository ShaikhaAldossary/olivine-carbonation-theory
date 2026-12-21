"""Recalculate donor-reading sensitivity, scalar OL-15 check, and common slope-estimator checks.
Usage: python check_liu_assay_evidence.py figure3.jpg prior/ solved/ ol11_wet_observations.csv output.json
"""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import theilslopes
from liu_brine_figure import GUIDES,SHA,native,read_trace,evaluate
from liu_brine_pressure import calculation
from liu_assay_calibration import solve as assay
from liu_pore_budget import pore_budget
from liu_joint_lag import arms
from liu_lag_time import width,estimate
from liu_series_compliance import calculate
from liu_cycle_inputs import band,DRY,WET6
from score_liu_brine import branches,rows


def main():
    fig,prior,new,water,out=map(Path,sys.argv[1:])
    a=np.asarray(native(fig,SHA),float)[525:1139,1050:2155]
    alpha=calculate(prior)['wet_fraction_from_OL9']
    ratio=pore_budget()['remaining']
    p6,l6,d6=branches('OL6',prior,True)
    base6=d6-l6
    c14,g14=GUIDES['OL14'];d14=np.linalg.norm(a-c14,axis=2)
    c15,g15=GUIDES['OL15'];d15=np.linalg.norm(a-c15,axis=2)
    pars15=evaluate(d15<65,g15,4,0)
    p,w15,_,wd15=calculation(d15<65,g15,4,0,pars15,alpha)[1]
    series15=alpha*(pars15['dry']['span_um']-62.4)*(1-arms(pars15['tau_min'],False)[0]/60)
    def one(mask,r,s,theil=False):
        pars=evaluate(mask,g14,r,s)
        if theil:
            for kw,i in [('dry',3),('wet',1)]:
                q,u,_=read_trace(mask,g14,i,r,s).T
                k=(q>=80)&(q<=140)
                pars[kw]['span_um']=float(60*theilslopes(u[k],q[k]).slope)
            pars['tau_min']=estimate(pars['dry']['span_um'],pars['dry']['width_um'])
        fg,_=calculation(mask,g14,r,s,pars,alpha)
        prm=assay(pars,pars15,94.43)['samples']
        def extra(n,grid,wd):
            v=prm[n]
            return wd*v['brine_multiplier']*(ratio[n]/ratio['OL14'])*np.maximum(0.,
                fg['coefficient_at_reference']+fg['slope_per_MPa']*(grid-fg['reference_MPa']))
        wet6=prm['OL6']['wet_span_um']
        from liu_cycle_inputs import panel
        dry6=panel(a,'OL6',DRY['OL6'])['width_um']
        wid6=float(np.median(base6+extra('OL6',p6,dry6)))
        wet15=prm['OL15']['wet_span_um']
        tau=pars15['tau_min']
        delayed=(wet15-62.4-series15)/arms(tau,True)[0]
        med=(p>=80)&(p<=140)
        bw=np.array([width(v,240.,3.7,tau,delayed) for v in p])
        pred15=float(np.median((bw+extra('OL15',p,wd15))[med]))
        return dict(OL6_width_um=wid6,OL6_wet_span_um=wet6,OL6_change_um=94.43-wet6,
                    OL15_scalar_width_um=pred15,OL15_observed_width_um=float(np.median(w15[med])),
                    OL15_predicted_span_um=wet15,OL15_observed_span_um=pars15['wet']['span_um'],
                    OL15_predicted_change_um=prm['OL15']['travel_change_um'],
                    OL15_observed_change_um=pars15['dry']['span_um']-pars15['wet']['span_um'])
    nom=one(d14<65,4,0)
    variants=[dict(radius=r,threshold=t,merged_trace_position=s,**one(d14<t,r,s))
              for r in (3,4,5) for t in (50,65,80) for s in (-1,0,1)]
    alt=one(d14<65,4,0,True)
    check={}
    for name in ['OL6','OL11']:
        if name=='OL6':
            q,z=band(a,[255,0,0],WET6[1],4,75); z=(z-141)/1.22
        else:
            m=[r for r in rows(water) if 80<=float(r['effective_MPa'])<=140 and r['observed_return_um']]
            q,z=np.array([[float(r['effective_MPa']),float(r['observed_return_um'])] for r in m]).T
        grid,_,down=branches(name,new,False)
        obs=60*theilslopes(z,q).slope;pred=60*theilslopes(np.interp(q,grid,down),q).slope
        check[name]=dict(pressure_rows=len(q),observed_um=obs,simulated_um=pred,abs_error_pct=100*abs(pred/obs-1))
    out.write_text(json.dumps(dict(nominal=nom,independent_donor_readings=variants,
                       alternate_donor_span_estimator=alt,like_for_like_wet_return_slopes=check),indent=2)+'\n')
if __name__=='__main__':main()
