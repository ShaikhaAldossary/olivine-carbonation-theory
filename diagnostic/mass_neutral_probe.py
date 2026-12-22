"""Test whether changing carbon delivery independently can preserve mechanical
state. This is an inverse diagnostic, not independently calibrated chemistry.
It never uses OL11 measured final permeability to determine either parameter.
"""
from ol11_scalar_mechanics import *
from scipy.special import lambertw

def time_replay(ts,g,r):
 mass=np.zeros_like(ts)
 for i in range(1,len(ts)):
  dp=DP0+(DPF-DP0)*ts[i]/T
  z=g*(ts[i]-ts[i-1])*RATE*r*dp*math.exp(-g*mass[i-1])
  mass[i]=mass[i-1]+float(lambertw(z).real)/g
 return mass,K0*np.exp(-g*mass)

def main():
 ts=np.array([r['time'] for r in ROWS if 0<=r['time']<=T]); base,kb=time_replay(ts,G0,1)
 g=gamma_new()[0]
 # Freeze accepted final carbonate, *not* fit measured permeability or strain.
 eta=brentq(lambda r:time_replay(ts,g,r)[0][-1]-base[-1],0,1,xtol=1e-14)
 m,k=time_replay(ts,g,eta)
 assert abs(m[-1]-base[-1])<1e-9
 baseline=reconstruct(lambda t:float(np.interp(t,ts,base,left=0,right=base[-1])))
 alt=reconstruct(lambda t:float(np.interp(t,ts,m,left=0,right=m[-1])))
 # Apply only differential response to archived MOOSE row; no fit to wet curve.
 final=[dict(z,top_u=z['top_u']+(y['top_u']-x['top_u']),mag_mean=y['mag_mean']) for z,x,y in zip(ROWS,baseline,alt)]
 assert max(abs(x['top_u']-y['top_u']) for x,y in zip(final,ROWS) if x['time']>=T)<1e-13
 branch=branches(final,OUT/'mass_neutral_scalar')
 # Correct reactive-stage datum and reference; prior scoring used .02%
 # water-stage datum only to align Figure 4.
 with (SNAP/'docs/ol11-flow/figure4_scoring.csv').open() as f:
  obs=[(float(r['time_h']),float(r['observed'])) for r in csv.DictReader(f) if r['quantity']=='cumulative_strain_pct']
 t_obs,y_obs=np.array(obs).T
 def strain_score(rows):
  s=[r for r in rows if 0<=r['time']<=T]
  t=np.array([r['time'] for r in s]);v=np.array([.02+100*(s[0]['top_u']-r['top_u'])/H for r in s])
  return float(np.mean(abs(np.interp(t_obs,t,v)-y_obs)))
 # Exact trajectory-preserving identity: if effective capture falls as the
 # ratio of the original and alternative hydraulic closures, the modeled
 # precipitation source is identical at every mass. This is constructed
 # algebraically and does not establish residence-time kinetics or chemistry.
 captured_fraction=np.exp(-(G0-g)*base)
 identity_error=float(np.max(abs(captured_fraction*K0*np.exp(-g*base)/kb-1)))
 assert identity_error<1e-13
 # OL5 donor required advective-only retention given reported terminal k
 # and mineral inventory (which prior work established was not enough for
 # full chemistry). Lower bound assumes max pressure at every instant,
 # highest proxy carbon of brine. Cannot be used to justify eta transfer.
 Cwater=1236.0590534625408
 ki,kf,mag,h,T5=8.7e-17,4.5e-21,.0004569212,.004928,90.
 beta=math.log(ki/kf)/mag
 def capture(C,dp):return (ki/kf-1)/(beta*(3600*AREA*C*MAG*ki/(2.15e-4*h))*T5*dp)
 res={'scope':'Inverse mass-neutral feasibility only: effective capture chosen solely to keep numerical endpoint mineral inventory, not fitted to target final k; unmeasured retention for OL11, not independently validated',
      'gamma_net_pore':g,'required_effective_capture':eta,'baseline_carbonate_g':base[-1]*V*1000,'candidate_carbonate_g':m[-1]*V*1000,
      'baseline_k_m2':kb[-1],'candidate_k_m2':k[-1],'candidate_k_error_pct':abs(rel(k[-1])),
      'baseline_reactive_strain_trace_mae_percentage_points':strain_score(ROWS),'candidate_reactive_strain_trace_mae_percentage_points':strain_score(final),
      'max_reactive_displacement_change_um':max(abs(x['top_u']-y['top_u'])*1e6 for x,y in zip(final,ROWS) if 0<=x['time']<=T),
      'max_postflow_displacement_change_um':max(abs(x['top_u']-y['top_u'])*1e6 for x,y in zip(final,ROWS) if x['time']>=T),
      'trajectory_preserving_identity':{'capture_start':float(captured_fraction[0]),'capture_end':float(captured_fraction[-1]),'max_relative_source_identity_error':identity_error,'scope':'constructed equality of old and new source; not independently constrained and not a prediction'},
      'OL5_advective_capture_min_under_optimistic_proxy':capture(640+Cwater,1e6),
      'OL5_advective_capture_required_linear_pressure_proxy':capture(640+Cwater,520000.),
      'donor_assumptions':'640 mol/m3 bicarbonate plus pure-water dissolved CO2 proxy (not measured brine concentration); 90 h; 1 MPa max throughout for lower bound. Diffusion may add carbon. Not a chemical proof.'}
 (OUT/'mass_neutral_probe.json').write_text(json.dumps(res,indent=2)+'\n')
 print(json.dumps(res,indent=2))
if __name__=='__main__':main()
