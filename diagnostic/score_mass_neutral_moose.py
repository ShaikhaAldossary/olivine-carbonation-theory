"""Score actual new MOOSE output against the exact accepted metric definitions."""
from ol11_scalar_mechanics import *
from mass_neutral_probe import time_replay
import shutil,subprocess
from statistics import median
folder=OUT/'mass_neutral_moose'
raw=read(folder/'OL11.csv');a={r['time']:r for r in ROWS};b={r['time']:r for r in raw}
assert a.keys()==b.keys()
input_meta=json.loads((folder/'diagnostic_input.json').read_text())
old='exp(-0.033118227017482446*mag)'
new=f"exp(-{input_meta['new_gamma']:.17g}*mag)"
deck=(folder/'OL11.i').read_text()
old_capture="0.002253031880585401*relative_k*active_dp"
new_capture=f"{RATE*input_meta['effective_capture']:.17g}*relative_k*active_dp"
assert deck.replace(new,old).replace(new_capture,old_capture)==DECK
assert hashlib.sha256(DECK.encode()).hexdigest()==input_meta['baseline_sha256']
assert 'Finished Executing' in (folder/'OL11.log').read_text()
_,expected_k=time_replay(np.array([r['time'] for r in raw if 0<=r['time']<=T]),input_meta['new_gamma'],input_meta['effective_capture'])
def summary(r):
 s,e=r[0],r[T]; short=1e6*(s['top_u']-e['top_u']);k=-e['outlet']*K0*H/DPF
 return dict(shortening_um=short,shortening_relative_error_pct=100*abs(short/7.35-1),
   axial_strain_pct=100*short*1e-6/H,final_k_m2=k,permeability_relative_error_pct=100*abs(k/KT-1),
   permeability_signed_log_error=math.log10(k/KT),magnesite_g=e['mag_mean']*V*1000,
   magnesite_relative_error_pct=100*abs(e['mag_mean']*V*1000/MASS_TARGET-1))
# Verify archived stoichiometry, phase mass, equal and opposite pressure-flux
# and force history on the full solved path.
base_mass=b[0]['mass_matrix']
phase_error=max(abs(r['integral_active_mass']/H-r['mag_mean']) for r in raw if r['time']>=0)
host_error=max(abs((base_mass-r['mass_matrix'])-H*r['mag_mean']*FO/(2*MAG)) for r in raw if r['time']>=0)
silica_error=max(abs(r['sil_mean']-r['mag_mean']*SIL/(2*MAG)) for r in raw if r['time']>=0)
flux_error=max(abs(r['inlet']+r['outlet']) for r in raw)
pressure_diff=max(abs(a[t]['pressure_check']-b[t]['pressure_check']) for t in a)
force_diff=max(abs(a[t]['force']-b[t]['force']) for t in a)
mass_after_flow=max(abs(b[t]['mag_mean']-b[T]['mag_mean']) for t in b if t>T)
assert phase_error<1e-4 and host_error<1e-6 and silica_error<2e-4
assert flux_error<.1 and pressure_diff<1 and force_diff<30 and mass_after_flow<1e-6
# Write a separate scoring directory; do not overwrite original solver files.
sc=OUT/'mass_neutral_scoring';sc.mkdir(exist_ok=True)
br=branches(raw,sc)
# Preserve actual candidate deck and CSV bytes, rather than normalized CSV.
for name in ('OL11.i','OL11.csv'):
 shutil.copy2(folder/name,sc/name)
script=SNAP/'scripts/score_liu_brine.py'
scorefile=OUT/'mass_neutral_scores.json'
subprocess.run([sys.executable,str(script),str(SNAP/'fig3-000.jpg'),
 str(SNAP/'docs/liu-brine-transfer/ol11_wet_observations.csv'),str(SNAP/'prior'),str(sc),str(scorefile)],check=True)
base=json.loads((SNAP/'docs/liu-assay-and-reversal/scores.json').read_text())
cand=json.loads(scorefile.read_text())
metrics=json.loads((SNAP/'docs/liu-assay-and-reversal/protected_metrics.json').read_text())['comparisons']
comparisons=[]
for x in metrics:
 s,q,k=x['sample'],x['window_MPa'],x['metric']; aa=base[s]['candidate'];bb=cand[s]['candidate']
 if q!='80-140':aa=aa['outside_scoring_window'][q];bb=bb['outside_scoring_window'][q]
 delta=bb[k]-aa[k]
 comparisons.append(dict(sample=s,window_MPa=q,metric=k,baseline=aa[k],candidate=bb[k],difference=delta,regression=delta>1e-6))
baseline,candidate=summary(a),summary(b)
scalar=read(OUT/'mass_neutral_scalar/OL11.csv')
compare_scalar=max(abs(x['top_u']-y['top_u'])*1e6 for x,y in zip(scalar,raw))
assert compare_scalar<.003
def trace_error(rows,kind):
 with (SNAP/'docs/ol11-flow/figure4_scoring.csv').open() as f:
  tr=[(float(r['time_h']),float(r['observed'])) for r in csv.DictReader(f) if r['quantity']==kind]
 t_obs,obs=np.array(tr).T
 rr=[r for r in rows if 0<=r['time']<=T];time=np.array([r['time'] for r in rr])
 if kind=='k':
  val=np.array([-r['outlet']*K0*H/(DP0+(DPF-DP0)*r['time']/T) for r in rr])
  return float(np.mean(abs(np.interp(t_obs,time,np.log10(val))-np.log10(obs))))
 val=np.array([.02+100*(rr[0]['top_u']-r['top_u'])/H for r in rr])
 return float(np.mean(abs(np.interp(t_obs,time,val)-obs)))
trace={k:dict(baseline=trace_error(ROWS,k),candidate=trace_error(raw,k)) for k in ('k','cumulative_strain_pct')}
res=dict(trace_mae=trace,provenance={'run_id':50960972068,'workflow_commit':'77bba3bab2c1d4456cf60d0b902df1e7a75fb39c',
  'archive_sha256':hashlib.sha256((OUT/'ol11-mass-neutral-feasibility.zip').read_bytes()).hexdigest(),
  'workflow_conclusion':'success including artifact upload and local independently verified scoring',
  'solver_scope':'actual MOOSE, eight elements, same tolerances as accepted driver, frozen cycle schedules; donor net pore closure + effective capture selected solely to preserve baseline predicted carbonate mass; inverse feasibility not a predictive validation'},
  baseline=baseline,candidate=candidate,checks={'rows':len(raw),'phase_mass_density_max_error_kg_m3':phase_error,'host_mass_max_error_kg_m2':host_error,
  'silica_density_max_error_kg_m3':silica_error,'boundary_flux_equal_opposite_max_residual':flux_error,
  'max_pressure_diff_Pa':pressure_diff,'max_force_diff_Pa':force_diff,'max_mag_change_after_flow_kg_m3':mass_after_flow,
  'scalar_k_relative_diff':candidate['final_k_m2']/expected_k[-1]-1,'scalar_max_displacement_diff_um':compare_scalar},
  protected_metrics_checked=len(comparisons),regressions=sum(r['regression'] for r in comparisons),comparisons=comparisons,
  accepted=False)
(OUT/'mass_neutral_moose_results.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps({k:v for k,v in res.items() if k!='comparisons'},indent=2))
print('Regressions:');print(json.dumps([r for r in comparisons if r['regression']],indent=2))
