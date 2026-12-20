"""Compare frozen MOOSE outputs at digitized stress rows. No fitting to wet data."""
import csv
import json
from itertools import combinations
from pathlib import Path
from statistics import median

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data"/"ol10-history"

def read(path):
    with path.open() as f:return list(csv.DictReader(f))

def interpolate(points,p):
    keys=sorted(points)
    if not keys[0]<=p<=keys[-1]:raise ValueError(f"No prediction at {p}")
    i=int(p)
    if i==p:return points[i]
    return points[i]+(p-i)*(points[i+1]-points[i])

def robust_span(x,y):
    return 60*median((y[j]-y[i])/(x[j]-x[i]) for i,j in combinations(range(len(x)),2))

def main():
    obs=json.loads((ROOT/"docs/ol10-cycle-audit/loop_data.json").read_text())["nominal"]
    bands={}
    branches={}
    held={}
    pred_widths={}
    for stage,tag in [('dry','pre'),('wet','post'),('wet_pore_capacity','post')]:
        raw=read(Path(stage+'_prediction.csv'))
        curves={side:{float(r['stress_mpa']):float(r['external_um']) for r in raw if r['side']==side}
                for side in ('load','unload')}
        pred_widths[stage]=[interpolate(curves['unload'],p)-interpolate(curves['load'],p) for p in obs['rows']]
        for lower,upper in [(100,110),(125,135)]:
            idx=[i for i,p in enumerate(obs['rows']) if lower<=p<=upper]
            observed=median(obs[tag][i] for i in idx)
            prediction=median(pred_widths[stage][i] for i in idx)
            bands[f'{stage}_{lower}_{upper}']=dict(observed_um=observed,prediction_um=prediction,
                                 abs_relative_pct=100*abs(observed-prediction)/observed)
        for side,limb in [('load','left'),('unload','right')]:
            rows=read(DATA/(tag+'_'+limb+'.csv'))
            stress=[float(r['effective_MPa']) for r in rows]
            measured=robust_span(stress,[1000*float(r['displacement_mm']) for r in rows])
            predicted=robust_span(stress,[interpolate(curves[side],p) for p in stress])
            branches[stage+'_'+side]=dict(observed_um=measured,prediction_um=predicted,
                                           abs_relative_pct=100*abs(predicted-measured)/measured)
        if stage=='dry':
            datum=json.loads((DATA/'dry_parameters.json').read_text())['parameters'][1]
            rows=read(DATA/'dry_observations.csv')
            for use in ('True','False'):
                errs=[interpolate(curves[r['side']],float(r['stress_mpa']))+datum-float(r['external_um'])
                      for r in rows if r['training']==use and 15<=float(r['stress_mpa'])<=235]
                held[use]=dict(rows=len(errs),rmse_um=(sum(e*e for e in errs)/len(errs))**.5)
    changes={}
    for lower,upper in [(100,110),(125,135)]:
        idx=[i for i,p in enumerate(obs['rows']) if lower<=p<=upper]
        changes[str(lower)]=dict(observed_um=median(obs['post'][i]-obs['pre'][i] for i in idx),
                    predicted_um=median(pred_widths['wet'][i]-pred_widths['dry'][i] for i in idx),
                    pore_capacity_prediction_um=median(pred_widths['wet_pore_capacity'][i]-pred_widths['dry'][i] for i in idx))
    results=dict(band_widths=bands,wet_minus_dry_width=changes,branch_spans=branches,
                 dry_external_errors=held)
    txt=json.dumps(results,indent=2)
    Path('history_scores.json').write_text(txt+'\n')
    print('BEGIN OL10 SCORES\n'+txt+'\nEND OL10 SCORES')

if __name__=='__main__':main()
