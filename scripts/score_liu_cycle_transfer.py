"""Score solver CSVs after calibration, with OL-6 read independently from Fig. 3d.
Arguments: native Fig. 3 JPEG and archived OL-11 paired measured branches."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from liu_cycle_inputs import native, panel, WET6

def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def main():
    r=json.loads(Path('cycle_results.json').read_text())
    a=np.asarray(native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226')).astype(float)[525:1139,1050:2155]
    w6=panel(a,'OL6',WET6)
    w6['sensitivity_um']=[panel(a,'OL6',WET6,i,j)['width_um'] for i in (3,4,5) for j in (65,85)]
    source=read(sys.argv[2])
    paired=[s for s in source if 80<=float(s['effective_MPa'])<=140 and s['observed_loading_um']]
    p,y,z=np.array([[float(s[k]) for k in ['effective_MPa','observed_loading_um','observed_return_um']] for s in paired]).T
    w11=float(np.median(z-y))
    wet={'OL9':(43.29595085590154,77.67164849983105,84.20700237132095),
         'OL6':(w6['width_um'],84.91,94.43),'OL11':(w11,78.2447923086,87.0113493064)}
    out={'OL6_trace':w6,'comparisons':{}}
    for name in ['OL9','OL9_joint','OL6','OL6_joint','OL11','OL11_joint','OL11_zero',
                 'OL11_coarse','OL11_joint_coarse','OL11_no_dwell','OL11_long_dwell']:
        spec=name.split('_')[0]
        w,travel,dry=wet[spec]
        v=r[name]
        calc=v['unloading_span_um']; wid=v['median_width_um']
        result=dict(observed_width_um=w,simulated_width_um=wid,width_error_pct=100*(wid/w-1),
                    observed_span_um=travel,simulated_span_um=calc,span_error_pct=100*(calc/travel-1),
                    observed_travel_reduction_um=dry-travel,predicted_travel_reduction_um=dry-calc,
                    travel_reduction_error_pct=100*((dry-calc)/(dry-travel)-1))
        if spec=='OL9':
            raw=read(('OL9_joint' if name.endswith('_joint') else 'OL9_cycle')+'.csv')
            branch=[(float(k['force'])/1e6-10,-1e6*float(k['top_u'])+1.04*(float(k['force'])/1e6-10))
                    for k in raw if 7 <= float(k['time']) <= 7+(240-3.7)/1500+1e-10]
            stress,travel=np.array(sorted(branch)).T
            first=float(np.interp(140,stress,travel)-np.interp(80,stress,travel))
            result.update(first_wet_span_um=first,observed_first_wet_span_um=80.73154907839294,
                          first_minus_final_span_um=first-calc,observed_first_minus_final_um=3.05990057856189)
        if spec=='OL11':
            b=read(name+'_branches.csv')
            x,up,down=np.array([[float(bi[k]) for k in ['effective_MPa','loading_um','return_um']] for bi in b]).T
            u=np.interp(p,x,up);d=np.interp(p,x,down)
            center=(p>=98)&(p<=102)
            off=np.median(z[center]-d[center])
            result.update(paired_rows=len(p),paired_row_simulated_median_width_um=float(np.median(d-u)),
                          aligned_loading_mae_um=float(np.mean(abs(u+off-y))),
                          aligned_return_mae_um=float(np.mean(abs(d+off-z))),
                          width_mae_um=float(np.mean(abs((d-u)-(z-y)))))
        out['comparisons'][name]=result
    Path('cycle_scores.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
