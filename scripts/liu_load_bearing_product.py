"""Repeat the archived OL-11 flow with its predicted magnesite load-bearing.
The preserved supply law is conditional; measured post-test mineral and wet
displacement do not set any parameter. Record the required supersaturation.
"""
import csv
from io import StringIO
import json
import math
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile

from liu_magnesite_appearance import (
    APP, AREA, H, M, P, R, T, add, block, enable_magnesite, expose, mean, prop, replace_once
)


def function_schedule(name,times,values):
    return block(name,type='PiecewiseLinear',x=' '.join(map(str,times)),y=' '.join(map(str,values)))


def mechanical_followup(deck):
    # After flow terminates, enforce zero gradient and freeze the reaction.
    # Ramp through the post-test load cycle in pseudo-time (elastic comparison).
    tag=block('load_func',type='PiecewiseLinear',x='-1 0',y='0 -25000000')
    times=[-1,0,218,219,221,222,223,224,225,226,227]
    load=[0,25,25,25,250,250,13.7,250,150,90,13.7]
    deck=replace_once(deck,tag,function_schedule('load_func',times,[-s*1e6 for s in load]))
    for side,sign in [('left',1),('right',-1)]:
        y=[0,P+sign*2e4,P+sign*2.8e5,P]
        pattern=r"  \["+side+r"_pressure\]\n.*?\n  \[\]"
        deck,n=re.subn(pattern,function_schedule(side+'_pressure',[-1,0,218,219],y),deck,count=1,flags=re.S)
        assert n==1
    deck=replace_once(deck,'if(t<=0,0,','if(t<=0,0,if(t>218,0,')
    a=re.search(r"(\[reactive_dp\].*?expression = ')([^']+)(')",deck,re.S)
    assert a
    deck=deck[:a.end(2)]+')'+deck[a.end(2):]
    deck=replace_once(deck,'end_time = 218.0','end_time = 227')
    deck,n=re.subn(r"(time_sequence = '[^']+)'",r"\1 219 220 221 222 223 224 225 226 227'",deck)
    assert n==1
    return deck


def main():
    archive=Path(__file__).resolve().parents[1]/'docs/ol11-flow/ol11-refined.zip'
    with ZipFile(archive) as z:
        old=list(csv.DictReader(StringIO(z.read('with_settlement.csv').decode())))
        deck=z.read('with_settlement.i').decode()
    deck=mechanical_followup(enable_magnesite(deck))
    deck=add(deck,'Variables',block('active_fraction',order='FIRST',initial_condition=0,scaling=1.))
    deck=add(deck,'Materials',
        prop('phi_mag','max(active_fraction,0)',variables='active_fraction'),
        prop('inventory_constraint','mag-solid_reference_J*rho_mag*active_fraction',variables='mag active_fraction',
             props='solid_reference_J rho_mag'),
        prop('active_mass','solid_reference_J*rho_mag*phi_mag',props='solid_reference_J rho_mag phi_mag'),
        prop('omega_required',f'exp({M}*mean_pc_mag/({R*T}*rho_mag))',props='mean_pc_mag rho_mag'))
    deck=add(deck,'Kernels',block('actual_product_mass',type='ADReferenceSpeciesBalance',variable='active_fraction',source='inventory_constraint'))
    deck=add(deck,'Postprocessors',block('bottom_u',type='PointValue',variable='u',point='0 0 0'))
    deck=expose(deck,['mean_pc_mag','omega_required','active_mass'])
    name='reactive_active'
    Path(name+'.i').write_text(deck)
    with open(name+'.log','w') as log:
        job=subprocess.run([APP,'-i',name+'.i','Outputs/file_base='+name],stdout=log,stderr=subprocess.STDOUT)
    if job.returncode:
        print(Path(name+'.log').read_text()[-5000:],flush=True)
        job.check_returncode()
    with open(name+'.csv') as f:
        rows={float(r['time']):{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)}
    for r in old:
        t=float(r['time'])
        if t<0:
            continue
        v=rows[t]
        assert abs(v['pressure_check']-P)<1 and abs(v['force']-25e6)<10
        assert abs(v['mag_mean']-float(r['mag_mean']))<1e-4
        assert math.isclose(v['outlet'],float(r['outlet']),rel_tol=2e-6,abs_tol=.01)
        assert abs(mean(v,'active_mass')-v['mag_mean'])<1e-4
    start,last=rows[0.],rows[218.]
    assert abs(mean(start,'active_mass'))<1e-10
    for t in range(219,228):
        r=rows[t]
        assert abs(r['mag_mean']-last['mag_mean'])<1e-6 and abs(r['mass_matrix']-last['mass_matrix'])<1e-7
        assert abs(r['pressure_check']-P)<1
    for t,stress in [(225,150e6),(226,90e6)]:
        assert abs(rows[t]['force']-stress)<10
    piston=(start['top_u']-last['top_u'])*1e6
    base=(start['bottom_u']-last['bottom_u'])*1e6
    span=(rows[226]['top_u']-rows[225]['top_u'])*1e6+60*1.04
    k=-last['outlet']*3.1e-17*H/5.6e5
    result=dict(reactive_piston_shortening_um=piston, continuum_shortening_um=piston-base, base_settlement_um=base,
                strain_error_percentage_points=100*piston/(H*1e6)-.15, magnesite_g=last['mag_mean']*AREA*H*1e3,
                apparent_permeability_m2=k,permeability_error_log10=math.log10(k/2e-20),
                wet_unloading_span_um=span,wet_minus_dry_unloading_span_um=span-87.0113493064,
                flow_end_mean_omega_required=mean(last,'omega_required'),flow_end_mean_phase_compression_MPa=mean(last,'mean_pc_mag')/1e6)
    Path('reactive_active_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print('ACTIVE FLOW',json.dumps(result),flush=True)


if __name__=='__main__':
    main()
