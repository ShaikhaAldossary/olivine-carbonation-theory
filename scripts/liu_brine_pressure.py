"""Fit OL-14's pressure-dependent excess width and test OL-15 and donor shoulders.
Usage: python liu_brine_pressure.py figure3.jpg brine.json prior_directory pressure.json.
"""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import theilslopes
from liu_brine_figure import GUIDES, SHA, native, read_trace, evaluate
from liu_joint_lag import arms
from liu_series_compliance import calculate
from liu_lag_time import width


def calculation(mask,g,r,shift,pars,fraction):
    wet=[read_trace(mask,g,i,r,shift) for i in (0,1)]
    dry=pars['dry'];spec=pars['wet'];tau=pars['tau_min']
    reversible=fraction*(dry['span_um']-62.4)*(1-arms(tau,False)[0]/60)
    delayed=(spec['span_um']-62.4-reversible)/arms(tau,True)[0]
    assert delayed>0
    p=np.array([v for v in range(65,159) if all(min(abs(tr[:,0]-v))<=2.5 for tr in wet)])
    w=np.interp(p,*wet[1][:,:2].T)-np.interp(p,*wet[0][:,:2].T)
    base=np.array([width(v,240.,3.7,tau,delayed) for v in p])
    central=(p>=80)&(p<=140)
    residual=(w-base)/dry['width_um']
    slope=theilslopes(residual[central],p[central]).slope
    level=np.median(residual[central]-slope*(p[central]-110))
    return dict(reference_MPa=110.,coefficient_at_reference=level,slope_per_MPa=slope), (p,w,base,dry['width_um'])


def main():
    fig,cal,prior,out=map(Path,sys.argv[1:])
    c=json.loads(cal.read_text())
    series=calculate(prior)
    f=series['wet_fraction_from_OL9']
    six=series['samples']['OL6']
    cyclic=json.loads((prior/'cycle_results.json').read_text())
    wet6=cyclic['OL6']['unloading_span_um']+60*six['wet_series_compliance_um_per_MPa']
    ratio6=(wet6-62.4)/(six['dry_span_um']-62.4)
    def ratio(par):
        return (par['wet']['span_um']-62.4)/(par['dry']['span_um']-62.4)
    donor_ratio=ratio(c['OL14'])
    a=np.asarray(native(fig,SHA),dtype=float)[525:1139,1050:2155]
    checks={}
    for name,(color,g) in GUIDES.items():
        dist=np.linalg.norm(a-color,axis=2)
        fit,(p,obs,base,dry)=calculation(dist<65,g,4,0,c[name],f)
        if name=='OL14':
            donor=fit
            variants=[]
            for th in (50,80):
                for rad in (3,5):
                    for s in (-1,1):
                        pars=evaluate(dist<th,g,rad,s)
                        fitv,_=calculation(dist<th,g,rad,s,pars,f)
                        fitv['OL6_multiplier']=ratio6/ratio(pars)
                        variants.append(fitv)
        added=dry*ratio(c[name])/donor_ratio*np.maximum(0,donor['coefficient_at_reference']+donor['slope_per_MPa']*(np.clip(p,60,160)-110))
        checks[name]={}
        for lo,hi in [(65,78),(80,140),(143,158)]:
            keep=(p>=lo)&(p<=hi)
            checks[name][str(lo)+'-'+str(hi)]={'n':int(sum(keep)),'baseline_width_mae_um':np.mean(abs(base[keep]-obs[keep])),
                                               'predicted_width_mae_um':np.mean(abs(base[keep]+added[keep]-obs[keep])),
                                               'observed_median_um':np.median(obs[keep]),'predicted_median_um':np.median((base+added)[keep])}
    out.write_text(json.dumps(dict(donor='OL14',pressure_floor_MPa=60.,pressure_cap_MPa=160.,coefficient=donor,
                               OL6_dry_width_um=c['OL6_dry_width_um'],OL6_multiplier=ratio6/donor_ratio,
                               OL6_predicted_wet_span_um=wet6,OL6_ratio=ratio6,OL14_ratio=donor_ratio,
                               OL15_ratio=ratio(c['OL15']),sensitivity=variants,checks=checks),indent=2)+'\n')
if __name__=='__main__':
    main()
