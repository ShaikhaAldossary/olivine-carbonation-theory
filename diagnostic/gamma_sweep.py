"""Predeclared one-parameter reduction sweep of the existing clogging law.
A scalar surrogate matched to actual archived and new MOOSE; not extra MOOSE runs.
Use same protected scoring definitions and reject any regression >1e-6.
"""
from ol11_scalar_mechanics import *
from score_liu_brine import score,water_outside
from statistics import mean
from tempfile import TemporaryDirectory

def main():
 ts=np.array([r['time'] for r in ROWS if 0<=r['time']<=T])
 baseline_mass,_=solve(ts,G0)
 base_rows=reconstruct(lambda t:float(np.interp(t,ts,baseline_mass,left=0,right=baseline_mass[-1])))
 baseline=json.loads((SNAP/'docs/liu-assay-and-reversal/scores.json').read_text())['OL11']['candidate']
 water=SNAP/'docs/liu-brine-transfer/ol11_wet_observations.csv'
 with water.open() as f:
  obs=np.array([[float(r[k]) for k in ('effective_MPa','observed_loading_um','observed_return_um')] for r in csv.DictReader(f) if r['observed_loading_um'] and 80<=float(r['effective_MPa'])<=140]).T
 with (SNAP/'docs/ol11-flow/figure4_scoring.csv').open() as f:
  strain=np.array([(float(r['time_h']),float(r['observed'])) for r in csv.DictReader(f) if r['quantity']=='cumulative_strain_pct']).T
 protected=[x for x in json.loads((SNAP/'docs/liu-assay-and-reversal/protected_metrics.json').read_text())['comparisons'] if x['sample']=='OL11']
 def check(g):
  m,k=solve(ts,g)
  candidate_raw=reconstruct(lambda t:float(np.interp(t,ts,m,left=0,right=m[-1])))
  candidate=[dict(z,top_u=z['top_u']+(y['top_u']-x['top_u']),mag_mean=y['mag_mean']) for z,x,y in zip(ROWS,base_rows,candidate_raw)]
  with TemporaryDirectory() as temp:
   folder=Path(temp);br=branches(candidate,folder);s=score(np.array(br).T[:3],obs,78.2447923086,87.0113493064)
   s['outside_scoring_window']=water_outside(folder,water)
  comparisons=[]
  for x in protected:
   q,key=x['window_MPa'],x['metric'];a=baseline;b=s
   if q!='80-140':a=a['outside_scoring_window'][q];b=b['outside_scoring_window'][q]
   delta=float(b[key]-a[key])
   if delta>1e-6:comparisons.append(dict(window=q,metric=key,regression=delta))
  c=[r for r in candidate if 0<=r['time']<=T]
  short=1e6*(c[0]['top_u']-c[-1]['top_u'])
  trace_err=float(np.mean(abs(np.interp(strain[0],ts,[.02+100*(c[0]['top_u']-r['top_u'])/H for r in c])-strain[1])))
  return dict(gamma_ratio=g/G0,final_k_m2=float(k[-1]),permeability_error_pct=abs(rel(k[-1])),
   carbonate_g=float(m[-1]*V*1000),shortening_um=short,shortening_error_pct=100*abs(short/7.35-1),
   strain_trace_mae_pp=trace_err,protected_regression_count=len(comparisons),regressions=comparisons)
 labels=[1.,.999,.99,.98,.95,.9,gamma_new()[0]/G0,.8,.7,.55,.4,.3]
 results=[check(G0*x) for x in labels]
 assert results[0]['protected_regression_count']==0
 res={'scope':'unfitted, predeclared gamma-only sensitivity conditional on existing input/rate/forcing; each is numerical scalar calculation not a new MOOSE run; OL6 unchanged',
      'cases':results, 'lower_gamma_cases':len(results)-1,
      'lower_gamma_cases_passing_all_30':sum(r['protected_regression_count']==0 for r in results[1:])}
 (OUT/'gamma_sweep.json').write_text(json.dumps(res,indent=2)+'\n')
 for r in results:print(f"{r['gamma_ratio']:.6f}  {r['permeability_error_pct']:.3f}%  {r['shortening_error_pct']:.3f}%  {r['protected_regression_count']} regressions",flush=True)
 print(res['lower_gamma_cases_passing_all_30'])
if __name__=='__main__':main()
