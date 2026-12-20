"""Conditional, open-system OL-11 flow experiment. Hours, metres, kg, Pa.
Only OL-5 hydraulic/mineral observations set the clogging coefficient.
Run as python ol11_flow.py APP COLUMN_INPUT from an empty output directory.
"""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

from contact_transfer import AREA, fit
from run_ol11_minerals import APP, PHASES, block, run

H, POR, K0 = .004900, .252, 3.1e-17
M0, MAG, SIL, CO2 = .003559, .084313, .060083, .044010
FO = 2*MAG + SIL - 2*CO2
RHO_MAG, MU = 3000., 2.15e-4
# x-only endpoint of olive permeability trace in native Figure 4 (~218 h).
HOURS, DP0, DPF = 218., 40000., 560000.
# cc STP/g water from Wiebe & Gaddy, compiled by IUPAC-NIST.
S = 25.81 + (27.81-25.81)*(100-75.99)/(101.33-75.99)
C_IN = S / 22.414 * 1000.  # mol/kg water, times assumed kg water per m3 upstream volume
DONOR_PORE = AREA*.004928*.268
DONOR_MAG = .003673*.1244
B = math.log(8.7e-17/4.5e-21)/(DONOR_MAG/RHO_MAG/DONOR_PORE)
GAMMA = B/(RHO_MAG*POR)  # per kg carbonate per m3 reference volume


def exact(retention, pressure_integral):
    # Integral input in Pa*h. Constant feed concentration with no axial dispersion.
    rate = 3600*MAG*retention*C_IN*K0/(MU*H**2)
    mag = math.log1p(GAMMA*rate*pressure_integral)/GAMMA
    return mag, K0*math.exp(-GAMMA*mag)


def write_deck(template, name, nodes, steps, retention, relative_k_expression):
    deck=template.replace("nx = 1\n",f"nx = {nodes}\n")
    def add(section, entries):
        nonlocal deck
        deck=deck.replace("["+section+"]","["+section+"]\n"+"\n".join(entries),1)
    add("Variables",[block(v,order='FIRST',initial_condition=0) for v in ('mag','sil')])
    add("AuxVariables",[block('water_gradient',order='FIRST')])
    # Quasistatic specimen-average reaction fed by Darcy flow. For the homogeneous
    # initial state and spatially uniform source, pressure varies linearly in x.
    add("Materials",[
        block('hydraulic',type='ADParsedMaterial',property_name='relative_k',
              coupled_variables='mag',expression=relative_k_expression),
        block('forcing',type='ADGenericFunctionMaterial',prop_names='active_dp',prop_values='reactive_dp'),
        block('capture',type='ADParsedMaterial',property_name='mag_rate',
              material_property_names='relative_k active_dp',
              expression=f'{3600*MAG*retention*C_IN*K0/(MU*H**2)}*relative_k*active_dp'),
        block('olivine_loss',type='ADParsedMaterial',property_name='host_rate',
              material_property_names='mag_rate',expression=f'-{FO/(2*MAG)}*mag_rate'),
        block('silica_gain',type='ADParsedMaterial',property_name='sil_rate',
              material_property_names='mag_rate',expression=f'{SIL/(2*MAG)}*mag_rate')])
    add('Kernels',[block(v+'_dt',type='ADTimeDerivative',variable=v) for v in ('mag','sil')]
        +[block(v+'_exchange',type='ADReferenceSpeciesBalance',variable=v,source=src)
          for v,src in [('mag','mag_rate'),('sil','sil_rate'),('v_matrix','host_rate')]])
    old=block('pressure_interior',type='ADDiffusion',variable='p')
    assert old in deck
    deck=deck.replace(old,block('pressure_interior',type='ADMatDiffusion',variable='p',
                                diffusivity='relative_k',save_in='water_gradient'))
    deck=deck.replace(block('p',scaling=1e5),block('p',scaling=1e-6))
    start=deck.index('[Functions]')
    end=deck.index('[Materials]',start)
    dp=f'({DP0}+{(DPF-DP0)/HOURS}*t)'
    fns=[
        block('load_func',type='PiecewiseLinear',x='-1 0',y='0 -25000000'),
        block('left_pressure',type='PiecewiseLinear',x=f'-1 0 {HOURS}',y=f'0 {1e7+DP0/2} {1e7+DPF/2}'),
        block('right_pressure',type='PiecewiseLinear',x=f'-1 0 {HOURS}',y=f'0 {1e7-DP0/2} {1e7-DPF/2}'),
        block('reactive_dp',type='ParsedFunction',expression=f'if(t<=0,0,{dp})')]
    deck=deck[:start]+'[Functions]\n'+'\n'.join(fns)+'\n[]\n'+deck[end:]
    old=block('prescribed_p',type='FunctionDirichletBC',variable='p',boundary='left right',function='p_func')
    assert old in deck
    deck=deck.replace(old,'\n'.join(block('p_'+side,type='FunctionDirichletBC',variable='p',boundary=side,
                                           function=side+'_pressure') for side in ('left','right')))
    add('Postprocessors',[block(v+'_mean',type='ElementAverageValue',variable=v) for v in ('mag','sil')]
        +[block('outlet',type='PointValue',variable='water_gradient',point=f'{H} 0 0'),
          block('inlet',type='PointValue',variable='water_gradient',point='0 0 0')])
    start=deck.index('[Executioner]')
    end=deck.index('[Outputs]',start)
    t=[-1.,-.5,0.]+[HOURS*(j/steps)**2 for j in range(1,steps+1)]
    deck=deck[:start]+f"""[Executioner]
  type = Transient
  solve_type = NEWTON
  scheme = implicit-euler
  start_time = -1
  end_time = {HOURS}
  nl_abs_tol = 1e-9
  nl_rel_tol = 1e-10
  automatic_scaling = false
  petsc_options_iname = '-ksp_type -pc_type'
  petsc_options_value = 'preonly lu'
  [TimeStepper]
    type = TimeSequenceStepper
    time_sequence = '{' '.join(map(str,t))}'
  []
[]
"""+deck[end:]
    Path(name+'.i').write_text(deck)


def solve(template,name,nx,steps,retention, *, relative_k_expression=None, exact_solution=exact):
    if relative_k_expression is None:
        relative_k_expression=f'exp(-{GAMMA}*mag)'
    write_deck(template,name,nx,steps,retention,relative_k_expression)
    with open(name+'.log','w') as log:
        job=subprocess.run([APP,'-i',name+'.i','Outputs/file_base='+name],stdout=log,stderr=subprocess.STDOUT)
    if job.returncode:
        print(Path(name+'.log').read_text()[-5000:],flush=True);job.check_returncode()
    with open(name+'.csv') as f:
        rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    base=next(r for r in rows if r['time']==0)
    prev=base
    carbon_mol=0.
    for r in rows:
        t=r['time']
        if t<0:continue
        q=-r['outlet']*K0/MU*AREA
        assert abs(r['outlet']+r['inlet'])<max(.01,1e-7*abs(r['outlet']))
        assert abs(r['pressure_check']-1e7)<.2 and abs(r['force']-25e6)<10
        carbon_mol += q*3600*(t-prev['time'])*C_IN*retention
        assert abs(r['mag_mean']*AREA*H/MAG-carbon_mol)<2e-7
        assert abs(r['sil_mean']-r['mag_mean']*SIL/(2*MAG)) < 2e-4
        loss=AREA*(base['mass_matrix']-r['mass_matrix'])
        assert abs(loss-carbon_mol*FO/2)<2e-8 and loss<.8759*M0
        prev=r
    last=rows[-1]
    assert abs(last['time']-HOURS)<1e-8
    dp=DPF
    k=-last['outlet']*K0*H/dp
    expected=exact_solution(retention,HOURS*(DP0+DPF)/2)[1]
    return dict(elements=nx,steps=steps,retention=retention,
                strain_pct=100*(base['top_u']-last['top_u'])/H,
                shortening_um=(base['top_u']-last['top_u'])*1e6,
                k_m2=k,flow_m3_s=-last['outlet']*K0*AREA/MU,
                closed_form_k_m2=expected,carbonate_mol=carbon_mol,
                carbonate_g=carbon_mol*MAG*1000,terminal_relative_numerical_error=k/expected-1)


def main():
    rho=M0/(AREA*H*(1-POR))
    c=fit(87.0113493064,(H,POR,0.,rho,0.),1.04)
    PHASES['matrix']=(rho,128.2e9,80.5e9)
    run('initial_column',c,POR,H,0,{'matrix':1.})
    template=Path('initial_column.i').read_text()
    cases={name:solve(template,name,n,steps,ret) for name,n,steps,ret in
           [('coarse',2,128,1.),('primary',4,256,1.),('fine',8,512,1.),('no_reaction',4,128,0.)]}
    assert abs(cases['fine']['terminal_relative_numerical_error'])<.02
    assert abs(cases['fine']['strain_pct']-cases['primary']['strain_pct'])<.0003
    sensitivity={tag:exact(ret,HOURS*dp)[1] for tag,ret,dp in
                 [('late_pressure_increase',1,DP0),('early_pressure_increase',1,DPF),
                  ('ten_percent_carbon_retained',.1,(DP0+DPF)/2)]}
    data=dict(inlet_mol_m3=C_IN,clogging_coefficient=B,contact=c,cases=cases,analytical_pressure_and_capture_sensitivity=sensitivity)
    Path('prediction.json').write_text(json.dumps(data,indent=2)+'\n')
    print('OL-11 PREDICTION',json.dumps(data),flush=True)

if __name__=='__main__':main()
