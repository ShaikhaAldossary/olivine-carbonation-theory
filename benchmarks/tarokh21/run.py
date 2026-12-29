#!/usr/bin/env python3
"""Equilibrated hydrostatic verification of unmodified MOOSE solid mechanics.
MPa for stress, pressure, moduli; reference unit cube; no chemistry/flow PDE.
A pressure-controlled equilibrium is obtained by iterating the finite-area
conversion of applied pressure to nominal traction (no fit to strain).
"""
from pathlib import Path
import argparse, csv, json, math, subprocess
import numpy as np
K = 2060.9562455978048
KS = 24000.0
PHI = .526
DENSITY = 2240.0 # author-inferred solid density, cancels in conserved mass
GS = [1000., 2000.]
TOL_MPA = 1.e-6
NMAX = 10
def schedule(case):
    if case == 'drained':
        P = np.array([0, 15]+list(np.arange(17.5,35.01,2.5))+list(np.arange(32.5,14.99,-2.5)))
        p = np.array([0]+[10.]*(len(P)-1))
    elif case == 'unjacketed':
        P = np.array([0,15]+list(np.arange(17,35.01,2)))
        p = np.array([0,10]+list(np.arange(12,30.01,2)))
    else:
        raise ValueError(case)
    return P,p
def seq(a): return ' '.join(f'{v:.15g}' for v in a)
def block(name, entries):
    return ' ['+name+']\n'+''.join('  '+k+' = '+str(v)+'\n' for k,v in entries.items())+' []\n'
def wrap(name,s): return '['+name+']\n'+s+'[]\n'
def deck(P,p,T,G,n,file_base):
    s="""# New verification deck; unchanged Foster app materials/kernels
# Pressure and stress in MPa. P is compressive positive, nominal traction negative.
# Time is a load-step coordinate, NOT experimental time.
[Mesh]
 type = GeneratedMesh
 dim = 3
 nx = NX
 ny = 1
 nz = 1
 elem_type = HEX8
[]
""".replace('NX',str(n))
    s+=wrap('Variables',''.join(block(v,{'order':'FIRST'}) for v in ['ux','uy','uz','p'])+block('phi',{'initial_condition':str(PHI)}))
    s+=wrap('Functions',block('p_path',{'type':'PiecewiseLinear','x':"'"+seq(range(len(P)))+"'","y":"'"+seq(p)+"'"})+block('traction_path',{'type':'PiecewiseLinear','x':"'"+seq(range(len(T)))+"'","y":"'"+seq(T)+"'"}))
    s+=wrap('Materials',
       block('kinematics',{'type':'ADSolidReferenceKinematics','displacements':"'ux uy uz'"})+
       block('pressure',{'type':'ADOlivineReconstruction','backbone':'p','value':'pressure','gradient':'grad_pressure'})+
       block('solid_fraction',{'type':'ADOlivineReconstruction','backbone':'phi','value':'solid_phi','gradient':'grad_solid_phi'})+
       block('constants',{'type':'ADGenericConstantMaterial','prop_names':"'rho_f rho source'","prop_values":"'1 1 0'"})+
       block('vectors',{'type':'ADGenericConstantVectorMaterial','prop_names':'W','prop_values':"'0 0 0'"})+
       block('mass',{'type':'ADReferenceMass','jacobian':'solid_reference_J','volume_fraction':'solid_phi','density':'density','storage':'solid_mass'})+
       block('mineral',{'type':'ADLogarithmicMinerals','deformation_gradient':'solid_reference_F','jacobian':'solid_reference_J','pressure':'pressure','volume_fractions':'solid_phi','reference_fractions':PHI,'reference_densities':DENSITY,'allocated_bulk_moduli':K,'mineral_bulk_moduli':KS,'shear_moduli':G,'densities':'density','mineral_jacobians':'mineral_J','stress':'P','biot':'B'})+
       block('traction_x',{'type':'ADGenericFunctionVectorMaterial','prop_names':'tx','prop_values':"'traction_path 0 0'"})+
       block('traction_y',{'type':'ADGenericFunctionVectorMaterial','prop_names':'ty','prop_values':"'0 traction_path 0'"})+
       block('traction_z',{'type':'ADGenericFunctionVectorMaterial','prop_names':'tz','prop_values':"'0 0 traction_path'"}))
    s+=wrap('Kernels',block('solid_storage',{'type':'ADReferenceMassStorage','variable':'phi','storage':'solid_mass'})+
       block('pressure',{'type':'ADTimeDerivative','variable':'p'})+
       ''.join(block('momentum_'+a,{'type':'ADCarbonationMomentum','variable':'u'+a,'component':i,'stress':'P','deformation_gradient':'solid_reference_F','jacobian':'solid_reference_J','density':'rho','fluid_density':'rho_f','fluid_production':'source','relative_flux':'W'}) for i,a in enumerate('xyz')))
    # All nodes in the 1x1x1 or 2x1x1 mesh are on a prescribed-pressure face.
    # Reference symmetry planes x=0,y=0,z=0. GeneratedMesh front/back naming
    # is resolved by its documented standard (front z=+max, back z=min).
    faces=list(zip('xyz',['left','bottom','back'],['right','top','front']))
    s+=wrap('BCs',block('p_bc',{'type':'FunctionDirichletBC','variable':'p','boundary':"'left right top bottom front back'","function":"p_path"})+
      ''.join(block('symmetry_'+a,{'type':'DirichletBC','variable':'u'+a,'boundary':lo,'value':0})+
              block('load_'+a,{'type':'ADReferenceTraction','variable':'u'+a,'component':i,'traction':'t'+a,'boundary':hi}) for i,(a,lo,hi) in enumerate(faces)))
    props=[('Jout','solid_reference_J'),('bout','mineral_J'),('Binit','B'),('rhoout','density'),('massout','solid_mass')]
    s+=wrap('AuxVariables',''.join(block(v,{'family':'MONOMIAL','order':'CONSTANT'}) for v,_ in props))
    s+=wrap('AuxKernels',''.join(block(v,{'type':'ADMaterialRealAux','variable':v,'property':prop,'execute_on':'TIMESTEP_END'}) for v,prop in props))
    s+=wrap('Postprocessors',''.join(block(v,{'type':'ElementAverageValue','variable':var,'execute_on':'TIMESTEP_END'}) for v,var in [('J','Jout'),('b','bout'),('B','Binit'),('rho','rhoout'),('ms','massout'),('solid','phi'),('pmean','p')])+
       ''.join(block('u'+a+'_side',{'type':'SideAverageValue','variable':'u'+a,'boundary':hi,'execute_on':'TIMESTEP_END'}) for a,lo,hi in faces))
    s+=f"""[Executioner]
 type = Transient
 scheme = implicit-euler
 dt = 1
 num_steps = {len(P)-1}
 solve_type = NEWTON
 nl_abs_tol = 1e-10
 nl_rel_tol = 1e-10
 petsc_options_iname = '-pc_type'
 petsc_options_value = 'lu'
[]
[Outputs]
 csv = true
 file_base = {file_base}
[]
"""
    return s
def load(csvpath,steps):
    with csvpath.open() as f:
        records=list(csv.DictReader(f))
    bytime={round(float(r['time']),9):r for r in records}
    # Do not interpolate or accept incomplete histories.
    assert all(i in bytime for i in range(1,steps+1)),list(bytime)
    return {k:np.array([float(bytime[i][k]) for i in range(1,steps+1)]) for k in ['J','b','B','rho','ms','solid','pmean','ux_side','uy_side','uz_side']}
def scalar(P,p):
    # Independent algebraic form: exact mineral root (monotone for p>=0) and Cauchy equilibrium.
    # Used for comparison AFTER MOOSE, never to set loading or iterate its traction.
    k=K/PHI; a=1-k/KS
    def root(J):
        lo,hi=-1.,1.
        for _ in range(80):
            mid=(lo+hi)/2
            if mid+a*p*math.exp(mid)/KS-(k/KS)*math.log(J)>0:hi=mid
            else:lo=mid
        return math.exp((lo+hi)/2)
    lo,hi=.8,1.05
    for _ in range(80):
        J=(lo+hi)/2;b=root(J)
        sig=-p+(PHI/J)*k/a*math.log(J/b)
        if sig+P>0:hi=J
        else:lo=J
    J=(lo+hi)/2;b=root(J)
    return J,b,PHI*b/J,1-PHI*b/J*k/(KS+a*p*b)
def run_case(binary,out,name,G,n):
    P,p=schedule(name)
    T=-P.copy()
    out.mkdir(parents=True,exist_ok=True)
    history=[]
    for i in range(NMAX):
        tag='iter%02d'%i
        d=out/(tag+'.i')
        d.write_text(deck(P,p,T,G,n,tag))
        with (out/(tag+'.log')).open('w') as log:
            subprocess.run([str(binary),'-i',d.name],cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
        v=load(out/(tag+'.csv'),len(P)-1)
        assert np.all(v['J']>0) and np.all(v['solid']>0) and np.all(v['solid']<1)
        # End-of-step true pressure reconstructed from converged nominal traction and surface area.
        actual=-T[1:]/v['J']**(2/3)
        err=float(np.max(np.abs(actual-P[1:])))
        history.append({'iteration':i,'max_pressure_error_MPa':err})
        (out/'traction_iterations.json').write_text(json.dumps(history,indent=2)+'\n')
        ls=1+np.stack([v[k] for k in ['ux_side','uy_side','uz_side']])
        # Verify that cube actually underwent homogeneous isotropic stretch;
        # otherwise the area relation J^(2/3) cannot be applied.
        assert np.max(np.ptp(ls,axis=0))<1e-7,ls
        assert np.max(np.abs(np.prod(ls,axis=0)-v['J']))<1e-7,ls
        if err<TOL_MPA: break
        T=np.concatenate([[0.],-P[1:]*v['J']**(2/3)])
    else: raise RuntimeError('Pressure-area iteration did not converge')
    refs=np.array([scalar(Pi,pi) for Pi,pi in zip(P[1:],p[1:])])
    assert np.max(np.abs(v['pmean']-p[1:]))<1e-8
    assert np.max(np.abs(v['ms']/(PHI*DENSITY)-1))<1e-8
    errs={n:float(np.max(np.abs(v[n]-refs[:,j]))) for j,n in enumerate(['J','b','solid','B'])}
    assert max(errs.values())<2e-8,errs
    Vp=v['J']*(1-v['solid'])
    strain=1-v['J']/v['J'][0];pore=1-Vp/Vp[0]
    with (out/'verified.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['step','P_MPa','p_MPa','realized_P_MPa','J','mineral_J','solid_fraction','Biot','reference_solid_mass','bulk_microstrain','pore_microstrain'])
        for z in range(len(P)-1):
            w.writerow([z+1,P[z+1],p[z+1],actual[z],v['J'][z],v['b'][z],v['solid'][z],v['B'][z],v['ms'][z],1e6*strain[z],1e6*pore[z]])
    return {'case':name,'G_MPa':G,'nx':n,'steps':len(P)-1,'iterations':i+1,
            'max_true_pressure_error_MPa':err,'max_scalar_differences':errs,
            'max_relative_solid_mass_error':float(np.max(np.abs(v['ms']/(PHI*DENSITY)-1))),
            'max_isotropy_error':float(np.max(np.ptp(ls,axis=0))),
            'peak_bulk_microstrain':float(max(strain)*1e6),'peak_pore_microstrain':float(max(pore)*1e6)},v
def main():
    ap=argparse.ArgumentParser();ap.add_argument('binary',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--prepare-only',action='store_true');a=ap.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
    if a.prepare_only:
        for name in ['drained','unjacketed']:
            P,p=schedule(name)
            for G in GS:
                (out/f'{name}_G{G:.0f}.i').write_text(deck(P,p,-P,G,1,'initial'))
        return
    binary=a.binary.resolve()
    results=[];vectors={}
    for name in ['drained','unjacketed']:
        for G,n in [(GS[0],1),(GS[1],1),(GS[0],2)]:
            print('Running',name,G,n,flush=True)
            row,v=run_case(binary,out/f'{name}_G{G:.0f}_nx{n}',name,G,n)
            results.append(row);vectors[name,G,n]=v
    repeat={}
    for name in ['drained','unjacketed']:
        base=vectors[name,GS[0],1]
        for desc,G,n in [('G_invariance',GS[1],1),('mesh_repeat',GS[0],2)]:
            vals={k:float(np.max(np.abs(base[k]-vectors[name,G,n][k]))) for k in ['J','b','solid','B']}
            repeat[name+'_'+desc]=vals
            assert max(vals.values())<2e-8, vals
    (out/'summary.json').write_text(json.dumps({'status':'MOOSE homogeneous equilibrium verification only; prescribed pore pressure','cases':results,'repeat_checks':repeat},indent=2)+'\n')
    print(json.dumps(results,indent=2))
if __name__=='__main__':main()
