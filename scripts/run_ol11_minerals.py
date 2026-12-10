"""Fixed-state OL-11 confined unloading. Run from the evidence directory.

Liu et al. 2024, Tables 1, 3, 7, 8 and Fig. 3d (doi:10.1016/j.ijrmms.2024.105886).
End-Step-VI porosity and height proxy the Step VIII reference configuration.
All silicates except explicit silica use forsterite elastic properties as a
matrix proxy, including hydrated minerals. Free silica was not identified.
Three-phase case substitutes stoichiometric silica for part of this matrix
at the same total solid volume and magnesite weight fraction. This is a
conditional endpoint contrast, not a simulation of reaction or phase birth.

K_s,G (GPa): Henderson & Henderson, Cambridge Handbook of Earth Science Data,
Table 3.2 (forsterite, quartz); Yang et al., EPSL 392 (2014), 292-299
(magnesite). Use ambient adiabatic values as proxies at 150 C. The allocated
bulk modulus is phi_ref*c*K_s; frame shear is c*G. One dimensionless contact
factor c fits the Step II response only and is shared by all phases.
"""
import csv
import json
import math
import subprocess
import sys
from pathlib import Path

APP = sys.argv[1]
COLUMN = Path(sys.argv[2]).with_name('column.i').read_text()
PRE = 60 * 1.4501891551071897
FRAME = 60 * 1.04
# rho (kg/m3), grain bulk and shear moduli (Pa). Matrix density is
# a representative dunite value (Liu); mineral moduli are forsterite proxies.
PHASES = {'matrix': (3320, 128.2e9, 80.5e9),
          'magnesite': (3000, 114.7e9, 69.9e9),
          'silica': (2650, 37e9, 44.7e9)}


def block(name, **params):
    lines = [f'  [{name}]']
    for key, value in params.items():
        lines.append(f"    {key} = '{value}'")
    return '\n'.join(lines + ['  []'])


def section(name, items):
    return f'[{name}]\n' + '\n'.join(items) + '\n[]\n'


def run(name, contact, porosity, height, pressure, weights):
    volumes = {s: w / PHASES[s][0] for s, w in weights.items()}
    fractions = {s: (1-porosity)*v/sum(volumes.values()) for s,v in volumes.items()}
    variables = [block('u', order='SECOND', scaling=.0001), block('p', scaling=1e5)]
    materials = [block('kinematics', type='ADSolidReferenceKinematics', displacements='u'),
                 block('pressure', type='ADOlivineReconstruction', backbone='p', value='pressure', gradient='grad_p'),
                 block('constants', type='ADGenericConstantMaterial', prop_names='positive zero', prop_values='1 0'),
                 block('zero_flux', type='ADGenericConstantVectorMaterial', prop_names='flux',prop_values='0 0 0'),
                 block('load', type='ADGenericFunctionVectorMaterial',prop_names='traction',prop_values='load_func 0 0')]
    kernels = [block('momentum',type='ADCarbonationMomentum',variable='u',component=0,stress='P', deformation_gradient='solid_reference_F',jacobian='solid_reference_J',save_in='reaction',density='positive',fluid_density='positive',fluid_production='zero',relative_flux='flux'),
               block('pressure_interior',type='ADDiffusion',variable='p')]
    post = [block('top_u',type='PointValue',variable='u',point=f'{height} 0 0'),
            block('force',type='PointValue',variable='reaction',point='0 0 0'),
            block('pressure_check',type='PointValue',variable='p',point=f'{height/2} 0 0')]
    for s,f in fractions.items():
        variables.append(block('v_'+s,initial_condition=f,scaling=1e4))
        materials.extend([block('reconstruct_'+s,type='ADOlivineReconstruction',backbone='v_'+s,value='phi_'+s,gradient='grad_'+s),
                          block('mass_'+s,type='ADReferenceMass',jacobian='solid_reference_J',volume_fraction='phi_'+s,density='rho_'+s,storage='m_'+s)])
        kernels.append(block('storage_'+s,type='ADReferenceMassStorage',variable='v_'+s,storage='m_'+s))
        post.append(block('mass_'+s,type='ADElementIntegralMaterialProperty',mat_prop='m_'+s))
    def vector(values):
        return ' '.join(map(str,values))
    materials.append(block('mineral',type='ADLogarithmicMinerals',deformation_gradient='solid_reference_F',jacobian='solid_reference_J',pressure='pressure',stress='P',biot='B',
        volume_fractions=vector('phi_'+s for s in weights),reference_fractions=vector(fractions.values()),
        reference_densities=vector(PHASES[s][0] for s in weights),allocated_bulk_moduli=vector(fractions[s]*contact*PHASES[s][1] for s in weights),
        mineral_bulk_moduli=vector(PHASES[s][1] for s in weights),shear_moduli=vector(contact*PHASES[s][2] for s in weights),
        densities=vector('rho_'+s for s in weights),mineral_jacobians=vector('grain_J_'+s for s in weights)))
    deck = COLUMN[:COLUMN.index('[Variables]')].replace('nx = 40','nx = 1').replace('xmax = 0.1',f'xmax = {height}')
    deck += section('Variables',variables) + section('AuxVariables',[block('reaction',order='SECOND')])
    deck += section('Functions',[block('load_func',type='PiecewiseLinear',x='0 4 6 7 8',y=f'0 0 -250000000 {-140e6-pressure} {-80e6-pressure}'),block('p_func',type='PiecewiseLinear',x='0 4 6 8',y=f'0 0 {pressure} {pressure}')])
    deck += section('Materials',materials) + section('Kernels',kernels)
    deck += section('BCs',[block('fixed',type='DirichletBC',boundary='left',variable='u',value=0),
                           block('load_top',type='ADReferenceTraction',boundary='right',variable='u',component=0,traction='traction'),
                           block('prescribed_p',type='FunctionDirichletBC',variable='p',boundary='left right',function='p_func')])
    deck += section('Postprocessors',post) + COLUMN[COLUMN.index('[Preconditioning]'):]
    input_path = Path(name+'.i')
    input_path.write_text(deck)
    with open(name+'.log','w') as log:
        completed = subprocess.run([APP,'-i',str(input_path),'Executioner/start_time=-0.25','Executioner/end_time=8','Executioner/dt=0.25','Executioner/nl_abs_tol=1e-5','Outputs/file_base='+name],stdout=log,stderr=subprocess.STDOUT)
    if completed.returncode:
        print(Path(name+'.log').read_text()[-5000:],flush=True)
        completed.check_returncode()
    with open(name+'.csv') as stream:
        rows = {float(r['time']):r for r in csv.DictReader(stream)}
    for t, effective in [(7,140e6),(8,80e6)]:
        row=rows[t]
        assert abs(float(row['force'])-effective-pressure)<10
        assert abs(float(row['pressure_check'])-pressure)<1
        for s,f in fractions.items():
            assert abs(float(row['mass_'+s])/height-PHASES[s][0]*f)<1e-4
    return FRAME+1e6*(float(rows[8]['top_u'])-float(rows[7]['top_u']))


def baseline(name, contact):
    return run(name,contact,.252,.004900,0,{'matrix':1})


if __name__ == '__main__':
    c0,c1=.048,.065
    d0=baseline('fit0',c0)
    for i in range(1,12):
        d1=baseline('fit'+str(i),c1)
        if abs(d1-PRE)<.002:
            break
        c0,c1,d0=c1,c1-(d1-PRE)*(c1-c0)/(d1-d0),d1
    else:
        raise RuntimeError('Step II fit did not converge')
    mag=.1427
    sil=mag*60.083/(2*84.313)
    results={'pre':d1,'contact':c1}
    for name,weights in [('geometry',{'matrix':1}),('magnesite',{'matrix':1-mag,'magnesite':mag}),
                         ('retained_silica',{'matrix':1-mag-sil,'magnesite':mag,'silica':sil})]:
        results[name]=run(name,c1,.173,.004892,1e7,weights)
    results['observed']=1.3040798718106745*60
    Path('comparison.json').write_text(json.dumps(results,indent=2))
    print(json.dumps(results,indent=2),flush=True)
