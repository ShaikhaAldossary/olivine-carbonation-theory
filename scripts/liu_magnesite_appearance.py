"""Verify the zero-mass limit and constrained equilibrium in a confined MOOSE
column. Run with executable and consolidation input path from an output directory.
Synthetic solution inventories are controls, not reconstructed Liu fluid chemistry.
"""
import csv
import json
import math
from pathlib import Path
import subprocess

from contact_transfer import AREA, fit
from run_ol11_minerals import APP, PHASES, block, run

H = 0.004900
T = 423.15
R = 8.314462618
M = 0.084313  # kg/mol MgCO3
C0 = 300.0  # synthetic number of dissolved Mg/C pairs per m3 reference at Omega=1
RHO = 3000.0
KS = 114.7e9
POR = .252
M0 = .003559
HOST_RHO = M0/(AREA*H*(1-POR))
CONTACT = fit(87.0113493064, (H,POR,0.,HOST_RHO,0.),1.04)
K = CONTACT*KS
G = CONTACT*69.9e9
P = 10e6


def table(name, values):
    times=' '.join(str(i) for i in range(len(values)))
    return block(name,type='PiecewiseLinear',x=times,y=' '.join(map(str,values)))


def add(deck, section, *entries):
    tag='['+section+']'
    assert deck.count(tag)==1
    return deck.replace(tag,tag+'\n'+'\n'.join(entries),1)


def replace_once(deck, old, new):
    assert deck.count(old)==1, old
    return deck.replace(old,new,1)


def prop(name, expression, variables='', props=''):
    params=dict(type='ADParsedMaterial',property_name=name,expression=expression)
    if variables:
        params['coupled_variables']=variables
    if props:
        params['material_property_names']=props
    return block('eval_'+name,**params)


def expose(deck,names):
    return add(deck,'Postprocessors',*(block('integral_'+name,type='ADElementIntegralMaterialProperty',mat_prop=name)
                                      for name in names))


def load_path(deck, loads, pressures):
    a,b=deck.index('[Functions]'),deck.index('[Materials]')
    return deck[:a]+'[Functions]\n'+table('load_func',[-x for x in loads])+'\n'+table('p_func',pressures)+'\n[]\n'+deck[b:]


def execute(name,deck,dt,end):
    deck=replace_once(deck,block('p',scaling=1e5),block('p',scaling=1e-6))
    Path(name+'.i').write_text(deck)
    with open(name+'.log','w') as log:
        proc=subprocess.run([APP,'-i',name+'.i','Executioner/start_time=-'+str(dt),
            'Executioner/end_time='+str(end),'Executioner/dt='+str(dt),'Executioner/nl_abs_tol=1e-8',
            'Executioner/nl_rel_tol=1e-12','Outputs/file_base='+name],stdout=log,stderr=subprocess.STDOUT)
    if proc.returncode:
        print(Path(name+'.log').read_text()[-6000:],flush=True)
        proc.check_returncode()
    with open(name+'.csv') as stream:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream) if float(row['time'])>=0]


def scalar_branch(j,p,fraction):
    # Independent scalar root of the matched grain equation and single-prime trace.
    a=1-K/KS
    x=0.
    for _ in range(8):
        z=a*p*math.exp(x)
        x-=(KS*x+z-K*math.log(j))/(KS+z)
    b=math.exp(x)
    return b,-fraction/b*K/a*(math.log(j)-x)


def mean(row,key):
    return row['integral_'+key]/H


def enable_magnesite(deck):
    replacements={'volume_fractions':('phi_matrix','phi_mag'),
        'reference_fractions':(str(1-POR),'0'), 'reference_densities':(str(HOST_RHO),str(RHO)),
        'allocated_bulk_moduli':(str((1-POR)*CONTACT*128.2e9),'0'),
        'mineral_bulk_moduli':('128200000000.0',str(KS)), 'shear_moduli':(str(CONTACT*80.5e9),str(G)),
        'densities':('rho_matrix','rho_mag'),'mineral_jacobians':('grain_J_matrix','grain_J_mag')}
    for key,(host,mag) in replacements.items():
        deck=replace_once(deck,f"{key} = '{host}'",f"{key} = '{host} {mag}'")
    deck=replace_once(deck,"type = 'ADLogarithmicMinerals'",f"""type = 'ADLogarithmicMinerals'
    incipient_normalized_bulk_moduli = '0 {K}'
    compressive_phase_pressures = 'mean_pc_host mean_pc_mag'""")
    return deck


def growth_deck(template):
    loads=[0,25e6,25e6,25e6,55e6,25e6,25e6,25e6,25e6]
    pressures=[0]+[P]*8
    stock=[C0,.8*C0,C0,2*C0,2*C0,2*C0,.8*C0,C0,2*C0]
    deck=load_path(template,loads,pressures)
    deck=add(deck,'Functions',table('pair_inventory',stock))
    deck=add(deck,'Variables',block('excess',order='FIRST',initial_condition=0,scaling=1.0))
    # excess is a signed auxiliary equilibrium coordinate. Only its positive
    # part is an actual current mineral fraction; no numerical seed is used.
    deck=enable_magnesite(deck)
    deck=add(deck,'Materials',block('feed',type='ADGenericFunctionMaterial',prop_names='stock',prop_values='pair_inventory'),
        prop('phi_mag','max(excess,0)',variables='excess'),
        prop('log_threshold',f'({M}/{R*T})*mean_pc_mag/rho_mag',props='mean_pc_mag rho_mag'),
        prop('affinity_residual',f'stock-{C0}*exp(log_threshold/2)-solid_reference_J*rho_mag*excess/{M}',
             variables='excess',props='stock log_threshold solid_reference_J rho_mag'),
        prop('solid_pairs',f'solid_reference_J*rho_mag*phi_mag/{M}',props='solid_reference_J rho_mag phi_mag'))
    deck=add(deck,'Kernels',block('phase_equilibrium',type='ADReferenceSpeciesBalance',variable='excess',source='affinity_residual'))
    return expose(deck,['phi_mag','mean_pc_mag','grain_J_mag','rho_mag','solid_pairs','stock','log_threshold'])


def verify_path(name,template,nx,dt):
    deck=replace_once(growth_deck(template),'nx = 1\n',f'nx = {nx}\n')
    rows=execute(name,deck,dt,8)
    result={}
    max_residual=0
    for row in rows:
        time=row['time']
        stock,solid,pc,rho,f,z=[mean(row,key) for key in ('stock','solid_pairs','mean_pc_mag','rho_mag','phi_mag','log_threshold')]
        fluid=stock-solid
        j=1+row['top_u']/H
        b,ind_pc=scalar_branch(j,row['pressure_check'],f)
        assert abs(pc-ind_pc)<2 and abs(rho-RHO/b)<1e-4
        assert abs(row['mass_matrix']-M0/AREA)<1e-7
        assert fluid>0 and solid>=-1e-8
        log_omega=2*math.log(fluid/C0)
        residual=max(0,log_omega-z) if solid<1e-7 else abs(log_omega-z)
        max_residual=max(max_residual,residual)
        assert residual<2e-7 and abs(solid-j*f*rho/M)<1e-6
        if time.is_integer():
            result[int(time)]=dict(stock_pairs_mol_m3=stock,aqueous_pairs_mol_m3=fluid,solid_pairs_mol_m3=solid,
                                    omega=math.exp(log_omega),omega_eq=math.exp(z),phase_pc_mpa=pc/1e6,
                                    top_u_um=1e6*row['top_u'])
    for t in (0,1,2,6,7):
        assert abs(result[t]['solid_pairs_mol_m3'])<1e-7 and abs(result[t]['omega_eq']-1)<1e-10
    assert result[1]['omega']<1 and result[3]['solid_pairs_mol_m3']>0
    assert result[4]['omega_eq']>result[3]['omega_eq']>1
    assert result[4]['solid_pairs_mol_m3']<result[3]['solid_pairs_mol_m3']
    for t in (5,8):
        assert abs(result[t]['solid_pairs_mol_m3']-result[3]['solid_pairs_mol_m3'])<1e-6
    return dict(states=result,max_complementarity_error_log_omega=max_residual)


def endpoint():
    # Post-test mineral and density are conditioning data (Liu Tables 1,3,8).
    mass=.003742
    weight=.1427
    bulk_vol=AREA*H
    total=mass/(3160*bulk_vol)
    f=weight*mass/(RHO*bulk_vol)
    hostrho=(1-weight)*mass/((total-f)*bulk_vol)
    PHASES['matrix']=(hostrho,128.2e9,80.5e9)
    weights={'matrix':1-weight,'magnesite':weight}
    run('endpoint_template',CONTACT,1-total,H,P,weights)
    deck=load_path(Path('endpoint_template.i').read_text(),[0,25e6],[0,P])
    deck=replace_once(deck,"type = 'ADLogarithmicMinerals'","type = 'ADLogarithmicMinerals'\n    compressive_phase_pressures = 'mean_pc_host mean_pc_mag'")
    deck=expose(deck,['mean_pc_mag','rho_magnesite','phi_magnesite'])
    last=execute('conditioned_endpoint',deck,.25,1)[-1]
    j=1+last['top_u']/H
    pc=mean(last,'mean_pc_mag')
    rho=mean(last,'rho_magnesite')
    b,check=scalar_branch(j,P,mean(last,'phi_magnesite'))
    assert abs(check-pc)<2 and abs(rho-RHO/b)<1e-4
    assert abs(last['force']-25e6)<3 and abs(last['pressure_check']-P)<1
    assert abs(last['mass_magnesite']*AREA-mass*weight)<1e-10
    return dict(phase_compression_mpa=pc/1e6,molar_volume_cm3_mol=M/rho*1e6,
                omega_eq=math.exp(M/rho*pc/(R*T)),reference_mass_g=1000*weight*mass,
                reference_mag_volume_fraction=f)


if __name__=='__main__':
    PHASES['matrix']=(HOST_RHO,128.2e9,80.5e9)
    run('host_template',CONTACT,POR,H,0,{'matrix':1.})
    template=Path('host_template.i').read_text()
    coarse=verify_path('appearance',template,1,.25)
    fine=verify_path('refined',template,4,.125)
    for t in coarse['states']:
        assert abs(coarse['states'][t]['solid_pairs_mol_m3']-fine['states'][t]['solid_pairs_mol_m3'])<1e-6
    data=dict(temperature_K=T,calibrated_dry_contact=CONTACT,coarse=coarse,refined=fine,conditioned_endpoint=endpoint())
    Path('growth_results.json').write_text(json.dumps(data,indent=2)+'\n')
    print('GROWTH CHECK',json.dumps(data),flush=True)
