"""Independent post-hold traction balance, numerical checks and out-of-sample
scoring. Args: former evidence directory, frozen calibration, prior cycle scores,
and optionally the new MOOSE evidence directory."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from check_history_equilibrium import mineral_stress
from contact_transfer import AREA,fit
from liu_contact_memory import nominal,states,span_gap,FRAME


def result(name, params, prior, control=False):
    h=params['height_m']
    stem,anchor,por,initial=('OL6_cycle',7.,.261,.004225) if name=='OL6' else ('OL11',222.,.252,.003559)
    rho=initial/(AREA*h*(1-por))
    dry_span=params['dry_span_um']
    contact=fit(dry_span,(h,por,0.,rho,0.),FRAME)
    deck=(prior/(stem+'.i')).read_text()
    lock=float(deck.split("lock_stretch = '")[1].split("'")[0])
    with open(prior/(stem+'.csv')) as f:
        ref=next(r for r in csv.DictReader(f) if float(r['time'])==anchor)
    matrix=float(ref['mass_matrix'])/(h*rho)
    mag=float(ref['mag_mean'])/3000 if name=='OL11' else float(ref['mass_magnesite'])/(h*3000)
    bottom=float(ref['top_u'])-h*(lock-1)
    scale=1. if control else params['base_scale']
    def piola(j):
        return (mineral_stress(j,1e7,matrix,contact,128.2e9,80.5e9)
                +mineral_stress(j,1e7,mag,contact,114.7e9,69.9e9)-1e7
                +5836565817.807515*(j-lock))
    def travel(p):
        j=brentq(lambda j:scale*(piola(j)+250e6)-250e6+(p+10)*1e6,.9,1.03,xtol=2e-15)
        return -1e6*(bottom+h*(j-1))+FRAME*p
    t,p,up,down,low,high=nominal(True,.5)
    eq={x:travel(x) for x in np.unique(p)}
    visc,memory=states(t,p,low,high,params['tau_min'])
    u=np.array([eq[x] for x in p])
    if not control:
        u += params['delay_um_MPa']*visc + params['stroke_um']*(memory-1)
    span,width=span_gap(p,u,up,down)
    refgrid=np.arange(80.,141.,2)
    branches=np.array([np.interp(refgrid,p[up],u[up]),np.interp(refgrid,p[down][::-1],u[down][::-1])]).T
    return dict(span_um=span,width_um=width,change_um=dry_span-span),branches


def score(v, observed):
    return {key:100*(v[key]/val-1.) for key,val in observed.items()}


def main():
    prior,cal_path,scores_path=map(Path,sys.argv[1:4])
    calibration=json.loads(cal_path.read_text())
    earlier=json.loads(scores_path.read_text())['comparisons']
    checked={}
    for trim,pars in calibration.items():
        checked[trim]={}
        for name,par in pars['transfer'].items():
            obs={k:earlier[name][s] for k,s in [('span_um','observed_span_um'),
                ('width_um','observed_width_um'),('change_um','observed_travel_reduction_um')]}
            r,branches=result(name,par,prior)
            output=dict(analytic=r,observed=obs,signed_error_pct=score(r,obs))
            if trim=='0':
                base,_=result(name,par,prior,control=True)
                assert abs(base['span_um']-par['baseline_wet_span_um'])<.00001
                output['control']=base
                if len(sys.argv)>4:
                    evidence=Path(sys.argv[4])
                    m=json.loads((evidence/'contact_memory_results.json').read_text())[name]
                    for run in ('fine','coarse'):
                        assert max(abs(m[run][key]-r[key]) for key in r)<.01
                    with open(evidence/(name+'_0.5_branches.csv')) as f:
                        moose=np.array([[float(z[k]) for k in ('loading_um','return_um')] for z in csv.DictReader(f)])
                    delta=np.max(abs(branches-moose))
                    assert delta<.002,(name,delta)
                    output.update(moose=m['fine'],moose_error_pct=score(m['fine'],obs),max_branch_difference_um=delta)
            checked[trim][name]=output
    Path('contact_memory_check.json').write_text(json.dumps(checked,indent=2)+'\n')


if __name__=='__main__':
    main()
