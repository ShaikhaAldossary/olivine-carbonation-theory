"""Two fixed-state mechanics observations on Liu OL-6 and OL-11.
Call with the MOOSE executable and reacted_stiffness.i as in run_ol11_minerals.
Optional --analytic-only uses the same uniform-state equilibrium without MOOSE.
"""
import csv
import json
import math
import subprocess
import sys
from pathlib import Path

from contact_transfer import AREA, root
from run_ol11_minerals import APP, PHASES, run

# Masses in kg, heights in m, phase mass fractions. Liu Tables 1, 3, 8.
# Initial assay is shared. Last columns are stage-VI final differential
# pressure (Pa), total apparatus + specimen dry/wet 80–140 MPa spans (µm).
SAMPLES = {
    'OL11': (.004900,.003559,.003742,.252,3160,.5067,.1427,.2149,5.6e5,87.0113493064,78.2447923086,.15),
    'OL6': (.005883,.004225,.004368,.261,3080,.5266,.0919,.2118,1.e6,94.43,84.91,.29),
}
FRAME=1.04  # µm/MPa, 0.26 mm at 250 MPa, assumed linear
HOST=(128.2e9,80.5e9)
MG=(114.7e9,69.9e9)
# Rounded lizardite Reuss and Voigt aggregate bounds, Reynard et al. Table 2.
# Use the same density in both comparisons (Liu Table 7).
HYD={'soft':(25e9,19e9),'stiff':(82e9,51e9)}


def mixture(total_fraction, mass, height, mag, serp, hyd):
    # Enforce total solid volume and mass; infer density of residual silicates.
    vol=AREA*height
    volumes={'matrix':total_fraction-mag*mass/(3000*vol)-serp*mass/(2565*vol)}
    phases={'matrix':(mass*(1-mag-serp)/(vol*volumes['matrix']),*HOST)}
    if mag:
        volumes['magnesite']=mag*mass/(vol*3000)
        phases['magnesite']=(3000,*MG)
    if serp:
        volumes['serpentine']=serp*mass/(vol*2565)
        phases['serpentine']=(2565,*HYD[hyd])
    assert min(volumes.values())>0 and total_fraction<1
    return volumes,phases


def stretch(state, contact, total, pressure):
    fractions, phases = state
    def balance(j):
        residual=total-pressure
        for name,f in fractions.items():
            _,bulk,shear=phases[name]
            x=contact*math.log(j)
            for _ in range(5):
                term=(1-contact)*pressure*math.exp(x)/bulk
                x-=(x+term-contact*math.log(j))/(1+term)
            residual+=f*contact/j*(shear*(j*j-1)*j**(-2/3)*2/3
                                    +bulk*(math.log(j)-x)/(1-contact))
        return residual
    return root(balance,.80,1.06)


def high_span(state,height,contact,p,frame):
    return 60*frame+1e6*height*(stretch(state,contact,80e6+p,p)-stretch(state,contact,140e6+p,p))


def low_displacement(state,height,contact,dp):
    # Exact total traction and a linear pressure profile. Three point Gauss check.
    pressures=[1e7+offset*math.sqrt(3/5)*dp/2 for offset in (-1,0,1)]
    return 1e6*height*sum(w*(stretch(state,contact,25e6,p)-1) for p,w in zip(pressures,(5/18,4/9,5/18)))


def measure(name,state,h,c,pressure,dp):
    fractions,phases=state
    PHASES.update(phases)
    masses={k:f*phases[k][0] for k,f in fractions.items()}
    weights={k:m/sum(masses.values()) for k,m in masses.items()}
    span=run(name,c,1-sum(fractions.values()),h,pressure,weights)
    assert abs(span-high_span(state,h,c,pressure,FRAME))<.003
    if pressure==0:
        return dict(span_um=span)
    # Reuse the same fixed-state mechanical deck; continue unloading to the
    # common flow-stage traction. Measure the mean-pressure and gradient states.
    deck=Path(name+'.i').read_text()
    x="x = '0 4 6 7 8'"
    y=f"y = '0 0 -250000000 {-140e6-pressure} {-80e6-pressure}'"
    assert x in deck and y in deck
    deck=deck.replace(x,"x = '0 4 6 7 8 9 10'").replace(y,y[:-1]+" -25000000 -25000000'")
    from run_ol11_minerals import block
    old=block('prescribed_p',type='FunctionDirichletBC',variable='p',boundary='left right',function='p_func')
    assert old in deck and 'nx = 1\n' in deck
    deck=deck.replace('nx = 1\n','nx = 8\n')
    # Interior pressure DOFs need Pa-scaled residuals; the single-element
    # calibration has both pressure nodes prescribed and cannot reveal this.
    old_pressure=block('p',scaling=1e5)
    assert old_pressure in deck
    deck=deck.replace(old_pressure,block('p',scaling=1e-6))
    funcs=[]; bcs=[]
    for side,sign in [('left',1),('right',-1)]:
        funcs.append(block('p_'+side,type='PiecewiseLinear',x='0 4 6 9 10',y=f'0 0 {pressure} {pressure} {pressure+sign*dp/2}'))
        bcs.append(block(side+'_drained',type='FunctionDirichletBC',variable='p',boundary=side,function='p_'+side))
    deck=deck.replace('[Functions]','[Functions]\n'+'\n'.join(funcs)).replace(old,'\n'.join(bcs))
    stem=name+'_flow'
    Path(stem+'.i').write_text(deck)
    with open(stem+'.log','w') as log:
        job=subprocess.run([APP,'-i',stem+'.i','Executioner/start_time=-0.25','Executioner/end_time=10',
                            'Executioner/dt=0.25','Executioner/nl_abs_tol=1e-8','Executioner/nl_rel_tol=1e-12','Outputs/file_base='+stem],stdout=log,stderr=subprocess.STDOUT)
    if job.returncode:
        print(Path(stem+'.log').read_text()[-4000:],flush=True)
        job.check_returncode()
    with open(stem+'.csv') as stream:
        rows={float(r['time']):r for r in csv.DictReader(stream)}
    for t,r in rows.items():
        if t < 0:
            continue
        for k,m in masses.items():
            assert abs(float(r['mass_'+k])/h-m)<1e-3
    for t,dp_check in [(9,0),(10,dp)]:
        r=rows[t]
        assert abs(float(r['force'])-25e6)<10 and abs(float(r['pressure_check'])-1e7)<2
        assert abs(1e6*float(r['top_u'])-low_displacement(state,h,c,dp_check))<.002
    return dict(span_um=span,u_um=1e6*float(rows[10]['top_u']),uniform_u_um=1e6*float(rows[9]['top_u']))


def evaluate(sample,frame=FRAME,solver=False):
    h,mi,mf,por,rhof,ol,mag,serp,dp,dry_obs,wet_obs,react_pct=SAMPLES[sample]
    V=AREA*h
    output={}
    for variant in ('residual_host','all_host_proxy','soft','stiff'):
        explicit=variant in HYD
        start=mixture(1-por,mi,h,0,.0359 if explicit else 0,variant)
        if variant=='residual_host':
            loss=mi*.8759-mf*ol
            active=mi-loss
            end=mixture((1-por)*active/mi,active,h,0,0,variant)
        else:
            end=mixture(mf/(rhof*V),mf,h,mag,serp if explicit else 0,variant)
        c=root(lambda c: high_span(start,h,c,0,frame)-dry_obs,.012,.85)
        if solver:
            tag=sample+'_'+variant
            dry=measure(tag+'_dry',start,h,c,0,0)
            start_meas=measure(tag+'_water',start,h,c,1e7,4e4)
            end_meas=measure(tag+'_reacted',end,h,c,1e7,dp)
            assert abs(dry['span_um']-dry_obs)<.003
        else:
            start_meas=dict(u_um=low_displacement(start,h,c,4e4))
            end_meas=dict(span_um=high_span(end,h,c,1e7,frame),u_um=low_displacement(end,h,c,dp))
        short=start_meas['u_um']-end_meas['u_um']
        obs=react_pct/100*h*1e6
        output[variant]=dict(dry_contact=c, reacted_span_um=end_meas['span_um'],
                             span_error_um=end_meas['span_um']-wet_obs,
                             strain_error_percentage_points=short/(h*1e6)*100-react_pct,
                             shortening_um=short, observed_minus_elastic_um=obs-short)
    return output


if __name__=='__main__':
    solver='--analytic-only' not in sys.argv
    results={sample:evaluate(sample,solver=solver) for sample in SAMPLES}
    results['apparatus_sensitivity']={str(frame):{sample:evaluate(sample,frame) for sample in SAMPLES} for frame in (.94,1.14)}
    Path('fixed_state_results.json').write_text(json.dumps(results,indent=2)+'\n')
    print('FIXED STATE',json.dumps({s:results[s] for s in SAMPLES}),flush=True)
