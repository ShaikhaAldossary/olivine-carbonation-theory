"""Isolated numerical diagnostic on SHA-verified archived MOOSE output.
No baseline modifications; alternative closure is a hypothesis, not a fit.
Run from the workspace root: python diagnostic/ol11_hydraulic_audit.py
"""
import csv, json, math, hashlib, re
from pathlib import Path
import numpy as np
from scipy.special import lambertw
from scipy.optimize import brentq
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parents[1]
SNAP=ROOT/'audit_snapshot'
OUT=ROOT/'diagnostic'
H=.0049
AREA=math.pi*.0193**2/4
V=AREA*H
PHI=.252
K0=3.1e-17
KT=2e-20
MAG=.084313
SIL=.060083
CO2=.044010
FO=2*MAG+SIL-2*CO2
M0=.003559
RHO=M0/(V*(1-PHI))
DP0,DPF,T=40000.,560000.,218.
G0=.033118227017482446
RATE=.002253031880585401
MASS_TARGET=.003742*.1427*1000
# Published Table 8 pore volumes are rounded at 0.01 cm3.
SPECS={
 'OL5':(8.7e-17,4.5e-21,.39,.26,.003673*.1244*1000),
 'OL6':(9.4e-17,1.3e-20,.45,.30,4.368*.0919),
 'OL7':(2.4e-16,2.4e-21,.37,.26,3.691*.1357),
 'OL8':(7.5e-17,2.4e-20,.37,.30,3.641*.0634),
 'OL11':(K0,KT,.36,.25,MASS_TARGET),
}
def read(path):
 with path.open() as f:return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
def log_error(k):return math.log10(k/KT)
def rel(k):return 100*(k/KT-1)
def gamma_new(silica_rho=2200, donor_initial=.39, donor_final=.26):
 # gross carbonate volume + silica-equivalent volume - dissolved host volume
 b=math.log(SPECS['OL5'][0]/SPECS['OL5'][1])/(1-donor_final/donor_initial)
 v_specific=1/3000+SIL/(2*MAG*silica_rho)-FO/(2*MAG*RHO)
 return b*v_specific/PHI,b,v_specific

def solve(times,gamma):
 # Backward Euler on the actual solver output time rows. For a time-level
 # pressure dp, x=M_new-M_old satisfies x=dt*RATE*dp*exp(-gamma*(M_old+x)).
 # Lambert W gives its unique nonnegative solution. Independent of MOOSE.
 m=np.zeros_like(times)
 for i in range(1,len(times)):
  dp=DP0+(DPF-DP0)*times[i]/T
  z=gamma*(times[i]-times[i-1])*RATE*dp*math.exp(-gamma*m[i-1])
  m[i]=m[i-1]+float(lambertw(z).real)/gamma
 return m,K0*np.exp(-gamma*m)
def exact(gamma,t):
 dose=DP0*t+(DPF-DP0)*t*t/(2*T)
 return math.log1p(gamma*RATE*dose)/gamma,K0/(1+gamma*RATE*dose)
def result(gamma,ts):
 m,k=solve(ts,gamma)
 return dict(gamma=gamma,carbonate_g=m[-1]*V*1000,final_k_m2=k[-1],
             relative_error_pct=rel(k[-1]),log_error=log_error(k[-1]),
             continuous_limit_k_m2=exact(gamma,T)[1],
             time_discretization_relative_pct=100*(k[-1]/exact(gamma,T)[1]-1))
def main():
 rows=[r for r in read(SNAP/'solved/OL11.csv') if 0<=r['time']<=T]
 ts=np.array([r['time'] for r in rows]); m_actual=np.array([r['mag_mean'] for r in rows])
 k_actual=np.array([-r['outlet']*K0*H/(DP0+(DPF-DP0)*r['time']/T) for r in rows])
 assert len(ts)>500 and ts[0]==0 and ts[-1]==T
 m,k=solve(ts,G0)
 measurement_error=float(max(abs(m-m_actual)))
 flux_error=float(max(abs(k/k_actual-1)))
 assert measurement_error<1e-5 and flux_error<1e-7,(measurement_error,flux_error)
 a,b=rows[0],rows[-1]
 shortening=(a['top_u']-b['top_u'])*1e6
 base=result(G0,ts);new_gamma,donor_b,v=gamma_new()
 altered=result(new_gamma,ts)
 g_endpoint_fixed=math.log(K0/KT)/m_actual[-1]
 g_endpoint_coupled=brentq(lambda g:solve(ts,g)[1][-1]/KT-1,G0*.01,G0)
 fixed_k=K0*math.exp(-new_gamma*m_actual[-1])
 exact_fixed_mass=math.log(K0/KT)/G0*V*1000
 dose=(K0/KT-1)/(G0*RATE)
 # Inverse average pressure requirement from existing exp law. NOT a
 # reconstructed experimental pressure history; requires unrealized histories.
 equivalent_dp=dose/T
 stage_change=(T*DPF-dose)/(DPF-DP0)
 obs_path=SNAP/'docs/ol11-flow/figure4_scoring.csv'
 with obs_path.open() as f: obs=[(float(r['time_h']),float(r['observed'])) for r in csv.DictReader(f) if r['quantity']=='k' and float(r['time_h'])>0]
 t_obs,k_obs=np.array(obs).T
 dose_obs=(K0/k_obs-1)/(G0*RATE)
 low=DP0*t_obs; high=DPF*t_obs
 # Approx. ±2 pixels, using the prior figure native 51.9 pixels/decade.
 ratio=10**(2/51.9)
 dose_min=(K0/(k_obs*ratio)-1)/(G0*RATE)
 dose_max=(K0/(k_obs/ratio)-1)/(G0*RATE)
 outside_low=int(sum(dose_max<low));outside_high=int(sum(dose_min>high))
 # A necessary test for monotone pressure ramp: accumulated mean pressure
 # must be nondecreasing. A selected early/late window does not identify steps.
 # Use a necessary bound independent of exact inter-step timing: no past
 # cumulative dose can exceed the terminal total dose for target.
 exceeds_terminal=(dose_min>dose)
 trace_mae={}
 for label,g in [('baseline',G0),('net_pore',new_gamma),('endpoint_fitted_not_a_prediction',g_endpoint_coupled)]:
  _,q=solve(ts,g);pred=np.interp(t_obs,ts,np.log10(q))
  trace_mae[label]=float(np.mean(abs(pred-np.log10(k_obs))))
 holdouts={}
 for name,(ki,kt,vi,vf,mg) in SPECS.items():
  g=donor_b
  kp=ki*math.exp(-g*(1-vf/vi))
  holdouts[name]={'conditioned_on_measured_pore_volume':True,'pore_loss_fraction':1-vf/vi,'predicted_k_m2':kp,'observed_k_m2':kt,'relative_error_pct':100*(kp/kt-1),'log_error':math.log10(kp/kt),'effective_b_from_observations':math.log(ki/kt)/(1-vf/vi)}
 # Simple parameter uncertainty: donor rounding and diagnostic silica product
 # density (range is an illustrative scenario, not a measured error bar).
 sweep=[]
 for sr in (2000.,2200.,2400.,2600.):
  for vi in (.385,.39,.395):
   for vf in (.255,.26,.265):
    g,_,_=gamma_new(sr,vi,vf);r=result(g,ts)
    sweep.append((sr,vi,vf,g,r['final_k_m2'],r['carbonate_g'],K0*math.exp(-g*m_actual[-1])))
 old_mass=b['mag_mean']*V*1000
 res={'provenance':{'baseline_commit':'0106487a4f4b486819ce12831c37983ee79f026d','solver_run':50723717917,
         'archive_sha256':hashlib.sha256((SNAP/'artifacts/liu-assay-and-reversal.zip').read_bytes()).hexdigest(),
         'scope':'Independent time-discrete replay of retrieved MOOSE data; no new MOOSE solve claimed by this script.'},
      'baseline_verification':{'reaction_rows':len(rows),'max_mag_density_error_kg_m3':measurement_error,'max_relative_k_error':flux_error,
         'MOOSE_shortening_um':shortening,'MOOSE_k_m2':float(k_actual[-1]),'MOOSE_carbonate_g':old_mass,'MOOSE_strain_pct':100*shortening*1e-6/H},
      'alternative':{'donor':'OL5 Table 8','donor_b':donor_b,'silica_density_assumed_kg_m3':2200,'host_rho_kg_m3':RHO,'net_volume_per_kg_carbonate_m3':v,'gamma_ratio':new_gamma/G0,
      'frozen_state_k_m2':fixed_k,'frozen_relative_error_pct':rel(fixed_k),'frozen_log_error':log_error(fixed_k),'frozen_state_carbonate_g':old_mass,
      'coupled_discrete':altered,'baseline_discrete':base,'additional_carbonate_pct':100*(altered['carbonate_g']/old_mass-1),'predicted_pore_volume_loss_cm3':old_mass/1000*v*1e6},
      'donor_transfer_using_measured_pore_loss':holdouts,
      'parameter_sensitivity':{'assumptions':'silica-equivalent density illustrative 2000-2600 kg/m3; OL5 rounded pore volumes independently ±0.005 cm3',
        'cases':len(sweep),'coupled_k_range':[min(x[4] for x in sweep),max(x[4] for x in sweep)],'coupled_carbonate_range_g':[min(x[5] for x in sweep),max(x[5] for x in sweep)],
        'frozen_k_range':[min(x[6] for x in sweep),max(x[6] for x in sweep)]},
      'inverse_diagnostic_not_prediction':{'target_k_at_fixed_old_mass_gamma':g_endpoint_fixed,
        'target_k_coupled_gamma':g_endpoint_coupled,'target_k_coupled_gamma_ratio':g_endpoint_coupled/G0,'target_k_coupled_carbonate_g':result(g_endpoint_coupled,ts)['carbonate_g'],
        'mass_needed_at_original_closure_g':exact_fixed_mass,'mass_change_pct':100*(exact_fixed_mass/old_mass-1),
        'target_equivalent_average_dp_Pa':equivalent_dp,'baseline_average_dp_Pa':(DP0+DPF)/2,'two_level_step_time_h':stage_change,
        'figure4_visible_k_rows':len(obs),'outside_min_dp_bound_even_with_2px':outside_low,'outside_max_dp_bound_even_with_2px':outside_high,'past_dose_exceeds_target_endpoint_even_with_2px':int(sum(exceeds_terminal)), 'log_mae':trace_mae}}
 (OUT/'ol11_hydraulic_audit.json').write_text(json.dumps(res,indent=2)+'\n')
 with (OUT/'hydraulic_trace.csv').open('w') as f:
  w=csv.writer(f);w.writerow(['time_h','baseline_k_m2','net_pore_coupled_k_m2','net_pore_frozen_k_m2','baseline_carbonate_g','net_pore_coupled_carbonate_g'])
  nm,nk=solve(ts,new_gamma)
  for t,k1,k2,mm,nn in zip(ts,k,nk,m,nm):w.writerow([t,k1,k2,K0*math.exp(-new_gamma*mm),mm*V*1000,nn*V*1000])
 print(json.dumps(res,indent=2))

if __name__=='__main__':main()
