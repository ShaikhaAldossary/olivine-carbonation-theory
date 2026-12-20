"""Score the locked MOOSE candidates and verify both wet branches with the independent column.
Args: calibration JSON, prior evidence, prior cycle scores, experimental paired OL-11 CSV,
contact-recovery evidence directory and (optionally) new MOOSE evidence."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from liu_rate_transfer import Column
from run_liu_contact_memory import cycle
from liu_contact_memory import FRAME
from liu_recorded_cycle import sample, measures


def read(path):
    with Path(path).open() as f: return list(csv.DictReader(f))


def errors(span,width,dry,obs):
    calc=dry-span
    return dict(span_um=span,width_um=width,change_um=calc,
                span_error_pct=100*abs(span/obs['observed_span_um']-1),
                width_error_pct=100*abs(width/obs['observed_width_um']-1),
                change_error_pct=100*abs(calc/obs['observed_travel_reduction_um']-1))


def aligned(grid,loading,unloading,paired):
    p,u,d=paired.T
    sim_u=np.interp(p,grid,loading);sim_d=np.interp(p,grid,unloading)
    mid=(p>=98)&(p<=102)
    offset=np.median(d[mid]-sim_d[mid])
    return dict(loading_mae_um=np.mean(abs(sim_u+offset-u)),
                unloading_mae_um=np.mean(abs(sim_d+offset-d)),
                width_mae_um=np.mean(abs((sim_d-sim_u)-(d-u))))


def main():
    cal,prior,sc,obs11,mix=map(Path,sys.argv[1:6])
    prior_scores=json.loads(sc.read_text())['comparisons']
    pars=json.loads(cal.read_text())
    dry={'OL9':84.20700237132095,'OL6':94.43,'OL11':87.0113493064}
    paired=np.array([[float(r[k]) for k in ('effective_MPa','observed_loading_um','observed_return_um')]
                     for r in read(obs11) if r['observed_loading_um'] and 80<=float(r['effective_MPa'])<=140])
    grid=np.arange(80.,141.,2.)
    out={}
    original=json.loads((prior/'cycle_results.json').read_text())
    pars['original_same_grid']={'specimens':{
              n:dict(scale=1.,gain_Pa=5836565817.807515,eta_Pa_h=original[n]['viscosity_GPa_min']*1e9/60)
              for n in ('OL6','OL11')}}
    for name in ('OL6','OL11'):
        out[name]={}
        obs=prior_scores[name]
        for method,folder,stem in [('equilibrium',prior,('OL11_zero' if name=='OL11' else None)),
                                   ('original_cyclic',prior,('OL11' if name=='OL11' else 'OL6_cycle')),
                                   ('joint_lag',prior,('OL11_joint' if name=='OL11' else 'OL6_joint')),
                                   ('contact_recovery',mix,name+'_0.5')]:
            if stem is None:
                s=errors(83.01363982342,0.,dry[name],obs)
            else:
                b=read(folder/(stem+'_branches.csv'))
                x,l,d=np.array([[float(r[k]) for k in ('effective_MPa','loading_um','return_um')] for r in b]).T
                s=errors(d[-1]-d[0],np.median(d-l),dry[name],obs)
                if name=='OL11':s.update(aligned(x,l,d,paired))
            out[name][method]=s
        wet=Column(name,dry[name],True,prior)
        for rule in ('original_same_grid','fixed_viscosity','fixed_time'):
            prm=pars[rule]['specimens'][name]
            verified=[]
            for resolution in (1,.25):
                rec=cycle(resolution)
                t,p=np.array([a[:2] for a in rec]).T
                l=np.array([a[2]=='load' for a in rec]);d=np.array([a[2]=='return' for a in rec])
                motion=wet.motion((t,p,l,d),prm['scale'],prm['gain_Pa'],prm['eta_Pa_h']*60)
                tension=sample(p,motion,l,grid);ret=sample(p,motion,d,grid)
                if len(sys.argv)>6:
                    b=read(Path(sys.argv[6])/(name+'_'+rule+'_'+str(resolution)+'_branches.csv'))
                    xx,up,down=np.array([[float(r[k]) for k in ('effective_MPa','loading_um','return_um')] for r in b]).T
                    assert np.array_equal(xx,grid)
                    diff=max(max(abs(tension-up)),max(abs(ret-down)))
                    assert diff<.002,(name,rule,diff)
                    verified.append(diff)
                    tension,ret=up,down
                s=errors(ret[-1]-ret[0],np.median(ret-tension),dry[name],obs)
                if name=='OL11':s.update(aligned(grid,tension,ret,paired))
                if resolution==1: coarse=s
            s['refinement_um']={k:abs(s[k]-coarse[k]) for k in ('span_um','width_um')}
            if verified:s['max_equilibrium_check_um']=max(verified)
            out[name][rule]=s
    Path('rate_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    for n,tests in out.items():
        for k,v in tests.items():
            print(n,k,*[round(v[z],3) for z in ('span_error_pct','change_error_pct','width_error_pct')])

if __name__=='__main__':main()
