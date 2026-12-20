"""Drive OL-11 and OL-6 through the transferred, confined series contact model.
Arguments: MOOSE executable, previous cyclic run evidence directory, calibration JSON.
For imposed stress the series contact and column carry the same traction."""
import csv
import json
from math import exp
from pathlib import Path
import re
from statistics import median
import subprocess
import sys

FRAME = 1.04


def function_knots(deck, name):
    body = deck.split('  ['+name+']\n',1)[1].split('  []',1)[0]
    return [list(map(float,re.search("    "+axis+" = '([^']+)'",body)[1].split()))
            for axis in ('x','y')]


def put_knots(deck, name, x, y):
    assert len(x)==len(y) and all(b>a for a,b in zip(x,x[1:]))
    axes = ''.join("    "+k+" = '"+" ".join(map(str,v))+"'\n" for k,v in [('x',x),('y',y)])
    block = '  ['+name+"]\n    type = 'PiecewiseLinear'\n"+axes+'  []'
    deck,n = re.subn(r'  \['+name+r'\]\n.*?\n  \[\]',block,deck,count=1,flags=re.S)
    assert n==1
    return deck


def cycle(step, low=3.7, dwell=10.):
    levels=sorted({low,240.,*range(80,141,2),*(i*step for i in range(1,int(240/step)) if i*step>low)})
    rec=[(0.,240.,'start')]
    for label,grid in [('first',levels[-2::-1]),('load',levels[1:]),('return',levels[-2::-1])]:
        if label=='load' and dwell:
            for _ in range(20):
                rec.append((rec[-1][0]+dwell/20,low,'hold'))
        for p in grid:
            t,prev,_=rec[-1]
            rec.append((t+abs(p-prev)/25.,p,label))
    return rec


def series(rec,params):
    q,switched=rec[0][1],1.
    out=[0.]
    low=min(p for _,p,_ in rec)
    for (t,prev,_),(end,p,_) in zip(rec,rec[1:]):
        dt=end-t
        tau=params['tau_min']
        v=(p-prev)/dt
        q=p-v*tau+(q-prev+v*tau)*exp(-dt/tau)
        z=(p-low)/(240-low)
        switched=min(max(0.,min(1.,4*z)),max(switched,max(0.,min(1.,4*z-3))))
        out.append(params['delay_um_MPa']*(q-p)+params['stroke_um']*(switched-1.))
    return out


def rows(path):
    with open(path) as f:
        return {float(r['time']):{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)}


def run(app, prior, name, params, step, control=False):
    stem,anchor,bc=('OL6_cycle',7.,'series_hold') if name=='OL6' else ('OL11',222.,'contact_position')
    deck=(prior/(stem+'.i')).read_text()
    old = rows(prior/(stem+'.csv'))
    case=name+('_control' if control else '_'+str(step))
    rec=cycle(step)
    move=series(rec,params) if not control else [0.]*len(rec)
    scale=1. if control else params['base_scale']
    deck,n = re.subn("    axial_viscosity = '[^']+'","    axial_viscosity = '0'",deck,count=1)
    assert n==1 and "mineral_piola = 'P'" in deck and "equilibrium_scale = '1.0'" in deck
    deck=deck.replace("mineral_piola = 'P'","mineral_piola = 'P_history'").replace(
        "equilibrium_scale = '1.0'",f"equilibrium_scale = '{scale}'")
    times=[anchor+t/60 for t,p,label in rec]
    for fn in [bc,'load_func']:
        x,y=function_knots(deck,fn)
        pairs=[(t,v) for t,v in zip(x,y) if t<=anchor]
        assert pairs[-1][0]==anchor
        extra=([pairs[-1][1]-d*1e-6 for d in move] if fn==bc else [-(10+p)*1e6 for t,p,l in rec])
        deck=put_knots(deck,fn,[t for t,v in pairs]+times[1:],[v for t,v in pairs]+extra[1:])
    previous=sorted(t for t in old if t<=anchor)
    seq=previous+times[1:]
    deck=re.sub("time_sequence = '[^']+'","time_sequence = '"+" ".join(map(str,seq))+"'",deck)
    deck=re.sub(r'  end_time = [^\n]+',f'  end_time = {seq[-1]}',deck,count=1)
    Path(case+'.i').write_text(deck)
    with open(case+'.log','w') as f:
        job=subprocess.run([app,'-i',case+'.i','Outputs/file_base='+case,'Executioner/nl_abs_tol=1e-5',
                            'Executioner/nl_rel_tol=1e-8','Executioner/dtmin=1e-8'],stdout=f,stderr=f)
    if job.returncode:
        print(Path(case+'.log').read_text()[-3500:])
        job.check_returncode()
    result=rows(case+'.csv')
    for t in (anchor,218.) if name=='OL11' else (anchor,):
        assert abs(result[t]['top_u']-old[t]['top_u'])<1e-10
        assert abs(result[t]['mass_matrix']-old[t]['mass_matrix'])<1e-6
    lookup={}
    for time,(_,p,label),shift in zip(times,rec,move):
        key=min(result,key=lambda v:abs(time-v))
        r=result[key]
        assert abs(time-key)<1e-8 and abs(r['force']-(10+p)*1e6)<15 and abs(r['pressure_check']-1e7)<1
        if label in ('load','return') and p in range(80,141,2):
            lookup[label,p]=-1e6*r['top_u']+FRAME*p
    pts=[]
    for p in range(80,141,2):
        l,d=lookup['load',p],lookup['return',p]
        pts.append((p,l,d,d-l))
    with open(case+'_branches.csv','w') as f:
        writer=csv.writer(f)
        writer.writerow(['effective_MPa','loading_um','return_um','width_um'])
        writer.writerows(pts)
    gap=median(row[3] for row in pts)
    span=pts[-1][2]-pts[0][2]
    if control:
        assert abs(gap)<.0001 and abs(span-params['baseline_wet_span_um'])<.002
    return dict(width_um=gap,span_um=span,change_um=params['dry_span_um']-span)


if __name__=='__main__':
    app,prior,cal=sys.argv[1:]
    pars=json.loads(Path(cal).read_text())['0']['transfer']
    results={}
    for name in ('OL6','OL11'):
        results[name]={}
        for label,step,control in [('control',2,True),('coarse',2,False),('fine',.5,False)]:
            results[name][label]=run(app,Path(prior),name,pars[name],step,control)
            print(name,label,results[name][label],flush=True)
        assert abs(results[name]['coarse']['width_um']-results[name]['fine']['width_um'])<.01
    Path('contact_memory_results.json').write_text(json.dumps(results,indent=2)+'\n')
