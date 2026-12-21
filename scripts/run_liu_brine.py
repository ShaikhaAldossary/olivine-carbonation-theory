"""Run the OL-14-calibrated brine case and unchanged water control on archived MOOSE decks."""
from bisect import bisect_right
import csv
import json
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
from run_liu_contact_memory import function_knots, put_knots, rows


def interp(x,y,t):
    j=bisect_right(x,t)
    if j==0: return y[0]
    if j==len(x): return y[-1]
    return y[j-1]+(t-x[j-1])/(x[j]-x[j-1])*(y[j]-y[j-1])


def solve(app,prior,name,law,reversible,extra_loading=None,extra_reversible=None):
    stem,anchor,bc=('OL6_cycle',7.,'series_hold') if name=='OL6' else ('OL11',222.,'contact_position')
    deck=(prior/(stem+'.i')).read_text()
    seq=list(map(float,re.search("time_sequence = '([^']+)'",deck)[1].split()))
    xs,ys=function_knots(deck,'load_func')
    times=[t for t in seq if t>anchor]
    grid=[anchor]+times
    effective=[-interp(xs,ys,t)/1e6-10 for t in grid]
    low,high=min(effective),max(effective)
    assert abs(low-3.7)<1e-7 and abs(high-240)<1e-7
    state=1.
    shifts=[]
    for t,p in zip(grid,effective):
        z=(p-low)/(high-low)
        state=min(max(0,min(1,4*z)),max(state,max(0,min(1,4*z-3))))
        brine=0.
        if name=='OL6':
            fit=law['coefficient']
            capped=max(law['pressure_floor_MPa'],min(law['pressure_cap_MPa'],p))
            brine=law['OL6_dry_width_um']*law['OL6_multiplier']*max(0.,fit['coefficient_at_reference']+
                      fit['slope_per_MPa']*(capped-fit['reference_MPa']))
        extra=extra_loading(p) if extra_loading is not None and xs[-3]<t<xs[-2] else 0.
        if extra_reversible is not None:
            extra+=extra_reversible(p)
        shifts.append((brine*(1-state)+reversible*(high-p)+extra)*1e-6)
    if name=='OL6' or reversible:
        x,y=function_knots(deck,bc)
        old=[(t,v) for t,v in zip(x,y) if t<=anchor]
        assert old[-1][0]==anchor
        deck=put_knots(deck,bc,[t for t,v in old]+times,
                       [v for t,v in old]+[interp(x,y,t)+s for t,s in zip(times,shifts[1:])])
    Path(name+'.i').write_text(deck)
    with open(name+'.log','w') as f:
        job=subprocess.run([app,'-i',name+'.i','Outputs/file_base='+name,
                            'Executioner/nl_abs_tol=1e-5','Executioner/nl_rel_tol=1e-8',
                            'Executioner/dtmin=1e-8'],stdout=f,stderr=f)
    if job.returncode:
        print(Path(name+'.log').read_text()[-3500:])
        job.check_returncode()
    new=rows(name+'.csv')
    old=rows(prior/(stem+'.csv'))
    assert set(new)==set(old)
    checks={'translation_residual_um':0.,'pressure_difference_Pa':0.,'force_difference_N_per_m2':0.,
            'matrix_mass_difference':0.,'product_mass_difference':0.,'precycle_motion_difference_um':0.}
    prod='mass_magnesite' if name=='OL6' else 'integral_active_mass'
    for t,r in new.items():
        ref=old[t]
        shift=0 if t<=anchor else interp(grid,shifts,t)
        delta=r['top_u']-ref['top_u']
        for k,v in zip(checks,[1e6*abs(delta-shift),abs(r['pressure_check']-ref['pressure_check']),
                          abs(r['force']-ref['force']),abs(r['mass_matrix']-ref['mass_matrix']),
                          abs(r[prod]-ref[prod]),1e6*abs(delta) if t<=anchor else 0]):
            checks[k]=max(checks[k],v)
    assert checks['translation_residual_um']<.02 and checks['precycle_motion_difference_um']<.02,checks
    assert checks['pressure_difference_Pa']<1 and checks['force_difference_N_per_m2']<30,checks
    assert max(checks['matrix_mass_difference'],checks['product_mass_difference'])<1e-6,checks
    br=[]
    for p in range(80,141,2):
        u=[]
        for start,end in [(xs[-3],xs[-2]),(xs[-2],xs[-1])]:
            t=start+(end-start)*(p-(low if start==xs[-3] else high))/((high-low) if start==xs[-3] else (low-high))
            key=min(new,key=lambda k:abs(k-t))
            assert abs(key-t)<1e-8
            u.append(-1e6*new[key]['top_u']+1.04*p)
        br.append([p,*u,u[1]-u[0]])
    with open(name+'_branches.csv','w') as f:
        writer=csv.writer(f)
        writer.writerow(['effective_MPa','loading_um','return_um','width_um'])
        writer.writerows(br)
    return dict(width_um=median(v[3] for v in br),span_um=br[-1][2]-br[0][2],checks=checks,
                verified_timesteps=len(new))


if __name__=='__main__':
    app,prior,cal=sys.argv[1:]
    law=json.loads(Path(cal).read_text())
    assert law['donor']=='OL14'
    from liu_series_compliance import calculate
    compliance=calculate(Path(prior))
    Path('series_compliance.json').write_text(json.dumps(compliance,indent=2)+'\n')
    scores={name:solve(app,Path(prior),name,law,compliance['samples'][name]['wet_series_compliance_um_per_MPa']) for name in ('OL6','OL11')}
    Path('brine_results.json').write_text(json.dumps(scores,indent=2)+'\n')
