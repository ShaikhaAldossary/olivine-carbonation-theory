"""Replay archived post-hold pressure cycles in MOOSE with donor-only parameters.
Arguments: compiled app, cyclic evidence folder, frozen calibration JSON."""
import csv
import json
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
from run_liu_contact_memory import cycle, function_knots, put_knots, rows, FRAME


def run(app,prior,name,parameters,rule,step):
    stem,anchor=('OL6_cycle',7.) if name=='OL6' else ('OL11',222.)
    base=(prior/(stem+'.i')).read_text()
    old=rows(prior/(stem+'.csv'))
    rec=cycle(step)
    post=[anchor+t/60 for t,p,l in rec]
    ts=sorted(t for t in old if t<=anchor)+post[1:]
    deck=base
    x,y=function_knots(deck,'load_func')
    pairs=[(t,v) for t,v in zip(x,y) if t<=anchor]
    assert pairs[-1][0]==anchor
    deck=put_knots(deck,'load_func',[t for t,v in pairs]+post[1:],
                   [v for t,v in pairs]+[-(10+p)*1e6 for t,p,l in rec[1:]])
    deck=re.sub("time_sequence = '[^']+'","time_sequence = '"+" ".join(map(str,ts))+"'",deck)
    deck=re.sub(r'  end_time = [^\n]+',f'  end_time = {ts[-1]}',deck,count=1)
    for key,value in [('equilibrium_scale',parameters['scale']),('axial_viscosity',parameters['eta_Pa_h']),
                      ('modulus',parameters['gain_Pa'])]:
        deck,n=re.subn(r"(?m)^    "+key+" = '[^']+'",f"    {key} = '{value}'",deck)
        assert n==1
    label=name+'_'+rule+'_'+str(step)
    Path(label+'.i').write_text(deck)
    with open(label+'.log','w') as log:
        proc=subprocess.run([app,'-i',label+'.i','Outputs/file_base='+label,'Executioner/nl_abs_tol=1e-5',
                             'Executioner/nl_rel_tol=1e-8','Executioner/dtmin=1e-8'],stdout=log,stderr=log)
    if proc.returncode:
        print(Path(label+'.log').read_text()[-3500:])
        proc.check_returncode()
    result=rows(label+'.csv')
    for t in (218.,anchor) if name=='OL11' else (anchor,):
        assert abs(result[t]['top_u']-old[t]['top_u'])<1e-10
        assert abs(result[t]['mass_matrix']-old[t]['mass_matrix'])<1e-6
        if name=='OL11':
            assert abs(result[t]['mag_mean']-old[t]['mag_mean'])<1e-5
            assert abs(result[t]['outlet']-old[t]['outlet'])<.01
    arms={}
    for t,(_,p,arm) in zip(post,rec):
        k=min(result,key=lambda v:abs(t-v))
        row=result[k]
        assert abs(k-t)<1e-8 and abs(row['force']-(p+10)*1e6)<15 and abs(row['pressure_check']-1e7)<1
        if arm in ('load','return') and p in range(80,141,2):
            arms[arm,p]=-1e6*row['top_u']+FRAME*p
    pts=[(p,arms['load',p],arms['return',p],arms['return',p]-arms['load',p]) for p in range(80,141,2)]
    with open(label+'_branches.csv','w') as f:
        w=csv.writer(f);w.writerow(['effective_MPa','loading_um','return_um','width_um']);w.writerows(pts)
    return dict(width_um=median(pt[3] for pt in pts),span_um=pts[-1][2]-pts[0][2])


if __name__=='__main__':
    app,prior,cal=sys.argv[1:]
    pars=json.loads(Path(cal).read_text())
    res={}
    original=json.loads((Path(prior)/'cycle_results.json').read_text())
    pars['original_same_grid']={'specimens':{
            n:dict(scale=1.,gain_Pa=5836565817.807515,eta_Pa_h=original[n]['viscosity_GPa_min']*1e9/60)
            for n in ('OL6','OL11')}}
    for rule in ('original_same_grid','fixed_viscosity','fixed_time'):
        res[rule]={}
        for name in ('OL6','OL11'):
            res[rule][name]={}
            for step in (1,.25):
                out=run(app,Path(prior),name,pars[rule]['specimens'][name],rule,step)
                res[rule][name][str(step)]=out
                print(rule,name,step,out,flush=True)
    Path('rate_moose.json').write_text(json.dumps(res,indent=2)+'\n')
