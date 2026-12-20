"""Run the stress-rate experiment on OL-9, OL-6, then OL-11.
Run in a solver evidence directory with the app and consolidation input."""
import csv
import json
import math
from pathlib import Path
import re
from statistics import median
import sys

from liu_finite_contact import ROOT, rows
from liu_hold_history import add, block, modulus, replace_function, replace_once, run_deck, target
from liu_joint_lag import parameters
from liu_lag_time import estimate, RATE

INPUT=json.loads((ROOT/'data/liu-cyclic-transfer/cycle_inputs.json').read_text())
DONOR=json.loads((ROOT/'data/liu-hold-history/ol9_history_calibration.json').read_text())


def generate(stem, prefix, h, dry, wet, width, dwell, step, zero=False, joint=None):
    deck=Path(stem+'.i').read_text()
    anchor=222. if stem=='refined' else 7.
    reference=rows(stem+'.csv')
    earlier=[r for r in reference if r['time']<=anchor]
    assert earlier[-1]['time']==anchor
    tau=estimate(dry,width)
    viscosity=0. if zero else tau/60 * 60e6*h*1e6/(wet-62.4)
    scale=1.
    if joint is not None:
        tau=joint['tau_min']
        viscosity=joint['eta_Pa_h']
        scale=joint['scale']
        deck=replace_once(deck,"modulus = '"+str(modulus())+"'","modulus = '"+str(joint['added_Pa'])+"'")
    deck=add(deck,'Materials',block('axial_lag',type='ADConfinedCycleLag',base_piola='P_history',
                 deformation_gradient='solid_reference_F',axial_viscosity=viscosity,
                 hold_end=anchor,output_piola='P_cycle',mineral_piola='P',equilibrium_scale=scale))
    pos=deck.index('  [momentum]')
    deck=deck[:pos]+replace_once(deck[pos:],"stress = 'P_history'","stress = 'P_cycle'")
    times=[r['time'] for r in earlier]
    # Preserve original pre-hold traction function instead of reconstructing it from reactions.
    old=deck.split('  [load_func]\n',1)[1].split('  []',1)[0]
    def axis(k):
        return list(map(float,re.search(k+" = '([^']+)'",old)[1].split()))
    knots=[(t,s) for t,s in zip(axis('x'),axis('y')) if t<=anchor]
    assert knots[-1][0]==anchor
    history={}
    current=anchor
    for label,p0,p1 in [('initial_unload',240.,3.7),('load',3.7,240.),('return',240.,3.7)]:
        if label=='load' and dwell:
            for j in range(1,21):
                times.append(current+j*dwell/(60*20))
            current=times[-1]
            knots.append((current,-13.7e6))
        grid=sorted(set([3.7,240.,*range(4,240,step),*range(80,141,2)]),reverse=p1<p0)
        start=current
        for p in grid[1:]:
            current=start+abs(p-p0)/(60*RATE)
            times.append(current)
            history[label,p]=current
        knots.append((current,-(p1+10)*1e6))
    deck=replace_function(deck,'load_func',*[list(z) for z in zip(*knots)])
    ex=deck[deck.index('[Executioner]'):deck.index('[Outputs]')]
    before=ex.split('  [TimeStepper]')[0].split('[]')[0].rstrip()
    before=re.sub(r'^  (?:dt|end_time|start_time) = .*\n','',before+'\n',flags=re.M)
    new=before+f"  start_time = {times[0]}\n  end_time = {times[-1]}\n  [TimeStepper]\n    type = TimeSequenceStepper\n    time_sequence = '"+' '.join(map(str,times))+"'\n  []\n[]\n"
    deck=replace_once(deck,ex,new)
    # At the smallest physical ramp increment, viscous tangent times one ULP
    # in F can exceed the old absolute residual threshold. The force, mass
    # and independent displacement checks below bound attainable accuracy.
    print('START CYCLE',prefix,flush=True)
    result=run_deck(prefix,deck,['Executioner/nl_abs_tol=1e-5',
                                 'Executioner/nl_rel_tol=1e-8','Executioner/dtmin=1e-8'])
    print('FINISH CYCLE',prefix,flush=True)
    def lookup(t):
        key=min(result,key=lambda v:abs(t-v))
        assert abs(key-t)<1e-8
        return result[key]
    def motion(label,p):
        r=lookup(history[label,p])
        assert abs(r['force']-(p+10)*1e6)<15 and abs(r['pressure_check']-10e6)<1
        return -1e6*r['top_u']+1.04*p
    pressures=list(range(80,141,2))
    w=[motion('return',p)-motion('load',p) for p in pressures]
    span=motion('return',140)-motion('return',80)
    assert abs(lookup(anchor)['top_u']-earlier[-1]['top_u'])<1e-9
    if stem=='refined':
        frozen=next(r for r in earlier if r['time']==218)
        for key,tol in [('mag_mean',1e-5),('top_u',1e-10),('outlet',.01),('pressure_check',1.)]:
            assert abs(lookup(218)[key]-frozen[key])<tol,(key,prefix)
    with open(prefix+'_branches.csv','w') as f:
        writer=csv.writer(f);writer.writerow(['effective_MPa','loading_um','return_um','width_um'])
        for p,wi in zip(pressures,w):writer.writerow([p,motion('load',p),motion('return',p),wi])
    return dict(applied_lag_min=tau,viscosity_GPa_min=viscosity*60/1e9,dwell_min=dwell,
                median_width_um=median(w),unloading_span_um=span)


def main():
    donors=json.loads(Path('donor_history.json').read_text())
    out={}
    joint=parameters(INPUT,DONOR)
    for name,h,width in [('OL9',.004957,INPUT['OL9']['dry']),('OL6',.005883,INPUT['OL6']['width_um'])]:
        state=donors[name]
        out[name]=generate(name,name+'_cycle',h,state['dry_span_um'],state['wet_span_um'],width,10.,2)
        out[name+'_joint']=generate(name,name+'_joint',h,state['dry_span_um'],state['wet_span_um'],width,10.,1,
                                   joint=joint[name])
    # Establish exactly the existing high-load reference on the same build.
    target(8,modulus(),'refined')
    args=('refined',.0049,87.0113493064,78.67176783692,INPUT['OL11']['width_um'])
    def case(key,dwell,step,zero=False):
        return generate(args[0],key,*args[1:],dwell,step,zero)
    for label,dwell,step,zero in [('OL11_coarse',10.,4,False),('OL11',10.,1,False),
                                  ('OL11_zero',10.,2,True),('OL11_no_dwell',0.,2,False),
                                  ('OL11_long_dwell',20.,2,False)]:
        out[label]=case(label,dwell,step,zero)
    for label,step in [('OL11_joint',1),('OL11_joint_coarse',4)]:
        out[label]=generate(args[0],label,*args[1:],10.,step,joint=joint['OL11'])
    out['joint_calibration']=joint
    assert abs(out['OL11_zero']['median_width_um'])<.01
    assert abs(out['OL11_zero']['unloading_span_um']-78.67176783692)<.01
    Path('cycle_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print('CYCLE',json.dumps(out),flush=True)


if __name__=='__main__':
    main()
