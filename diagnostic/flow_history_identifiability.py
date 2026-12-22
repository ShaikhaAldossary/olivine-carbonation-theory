"""Conditional capture bounds using already archived visible Fig. 4 k points.
Log-linear gap interpolation and pressure scenarios are assumptions, not raw data.
"""
import csv, json, math
import numpy as np
from scipy.integrate import trapezoid
from ol11_hydraulic_audit import *
CIN=1236.0590534625408
MU=2.15e-4
capture=json.loads((OUT/'mass_neutral_probe.json').read_text())['required_effective_capture']
with (SNAP/'docs/ol11-flow/figure4_scoring.csv').open() as f:
 obs=[(float(r['time_h']),float(r['observed'])) for r in csv.DictReader(f) if r['quantity']=='k' and 0<float(r['time_h'])<T]
v=np.array([(0.,K0)]+obs+[(T,KT)])
assert len(obs)==319
def calculate(n,shift):
 t=np.linspace(0,T,n+1)
 logs=np.log10(v[:,1]);logs[1:-1]+=shift
 k=10**np.interp(t,v[:,0],logs)
 scenarios={}
 for name,p in [('minimum',np.full_like(t,DP0)),('linear',DP0+(DPF-DP0)*t/T),('maximum',np.full_like(t,DPF))]:
  # Source: Darcy Eq 7; model feed concentration assumption.
  q=AREA*k*p/(MU*H)
  carbon=trapezoid(q,t)*3600*CIN*MAG*1000
  scenarios[name]=dict(advected_carbonate_equivalent_g=carbon,
    required_capture_to_match_assay=MASS_TARGET/carbon,
    mass_at_inverse_capture_g=carbon*capture)
 return scenarios
out=calculate(21800,0)
fine=calculate(43600,0)
assert max(abs(fine[k]['advected_carbonate_equivalent_g']/out[k]['advected_carbonate_equivalent_g']-1) for k in out)<1e-5
result={'scope':'Conditional reconstruction of advective carbon exposure from digitized permeability. Pressure histories are unknown; constant-min/max are limiting scenarios, not recorded history. Log-linear gap interpolation and feed concentration are assumptions. Diffusion, effluent chemistry and phase storage not reconstructed.',
 'observation_rows':len(obs),'scenarios':out,'figure_reading_sensitivity_minus_2px':calculate(21800,-2/51.9),'figure_reading_sensitivity_plus_2px':calculate(21800,2/51.9),'inverse_capture':capture}
(OUT/'flow_history_identifiability.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
