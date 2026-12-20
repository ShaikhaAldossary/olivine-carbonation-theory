"""Check the OL-11 Figure 3d unloading shape after calibrating on OL-9.
Run from the evidence directory with Figure 3, calibration JSON and output
from the independent equilibrium check. Figure displacement origins are arbitrary."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.stats import theilslopes
from ol11_observations import native
from check_history_equilibrium import predict

STRESSES = np.arange(60., 191., 10)
RETURN = [249,268,285,301,317.5,334,349.5,365,379.5,396,411,425.5,441,457]
LOADING = [225,242,259,276.5,292.5,308.5,324,337,352.5,369,383.5,398.5,413.5,429]


def digitize(a, path):
    dist=np.linalg.norm(a-193,axis=2)
    neutral=np.ptp(a,axis=2)<24
    points={}
    for y in range(250,425):
        p=(500.5-y)/1.314
        if 60<=p<=190:
            x=round(np.interp(p,STRESSES,path))
            pixel=np.flatnonzero((dist[y,x-4:x+5]<45) & neutral[y,x-4:x+5])
            if len(pixel) and np.ptp(pixel)<=6 and (len(pixel)==1 or max(np.diff(pixel))<=2):
                points[p]=(x-4+np.median(pixel)-141)/1.22
    return points


def main():
    img=native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226')
    a=np.asarray(img.crop((1050,525,2155,1139)),dtype=float)
    c=json.loads(Path(sys.argv[2]).read_text())
    s=json.loads(Path('ol11_history.json').read_text())['refined']
    spec=(.0049,.252,3.559,s['final_carbonate_g'],87.0113493064)
    obs=digitize(a,RETURN)
    load=digitize(a,LOADING)
    p=np.array(sorted(obs))
    y=np.array([obs[i] for i in p])
    pred=np.array(predict(spec,1.04,c['dry_II_um'],c['wet_VIII_um'],p))
    zero=(p>=98)&(p<=102)
    assert zero.sum()>=3
    # Remove a constant display offset, shared by all three pressure bands.
    translation=np.median(y[zero]-pred[zero])
    pred+=translation
    out={}
    for label,mask in [('below',p<80),('central',(p>=80)&(p<=140)),('above',p>140)]:
        out[label]=dict(rows=int(mask.sum()), stress_range_MPa=[min(p[mask]),max(p[mask])],
                        aligned_mae_um=float(np.mean(abs(y[mask]-pred[mask]))))
    central=(p>=80)&(p<=140)
    out['redigitized_span_um']=60*float(theilslopes(y[central],p[central]).slope)
    both=[i for i in p if 80<=i<=140 and i in load]
    widths=np.array([obs[i]-load[i] for i in both])
    out['observed_wet_loop_um']=dict(common_rows=len(both), median=np.median(widths),
                                    lower_quartile=np.quantile(widths,.25),upper_quartile=np.quantile(widths,.75))
    out['simulated_posthold_loop_width_um']=0.0  # unique reversible equilibrium at fixed composition and history
    Path('wet_return_shape.json').write_text(json.dumps(out,indent=2)+'\n')
    with open('wet_return_shape.csv','w') as f:
        w=csv.writer(f)
        w.writerow(['effective_MPa','observed_return_um','aligned_model_return_um','observed_loading_um'])
        for i,v,calc in zip(p,y,pred):
            w.writerow([i,v,calc,load.get(i,'')])


if __name__=='__main__':
    main()
