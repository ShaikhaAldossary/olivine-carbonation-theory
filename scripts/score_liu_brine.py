"""Score completed MOOSE runs and archived controls against native Liu Fig. 3d.
Usage: python score_liu_brine.py figure3.jpg wet_return_shape.csv prior/ new/ scores.json
"""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from liu_cycle_inputs import WET6, band, native, panel
from liu_brine_figure import SHA
from run_liu_contact_memory import function_knots


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def red(a):
    l,r=[band(a,[255,0,0],g) for g in WET6]
    grid=[p for p in np.arange(80,141.) if all(min(t[0])<=p<=max(t[0]) and
          min(abs(t[0]-p))<2.5 for t in (l,r))]
    return np.array([grid,(np.interp(grid,*l)-141)/1.22,(np.interp(grid,*r)-141)/1.22])


def branches(name,folder,prior):
    stem='OL6_cycle' if prior and name=='OL6' else name
    b=rows(folder/(stem+'_branches.csv'))
    return np.array([[float(r[k]) for k in ('effective_MPa','loading_um','return_um')] for r in b]).T


def score(traces,obs,wet_span,dry):
    x,u,d=traces
    p,y,z=obs
    pred_u=np.interp(p,x,u)
    pred_d=np.interp(p,x,d)
    center=(p>=98)&(p<=102)
    assert np.any(center)
    off=np.median(z[center]-pred_d[center])
    wid=np.median(d-u)
    ref=np.median(z-y)
    span=d[-1]-d[0]
    return dict(width_um=wid,reference_width_um=ref,width_error_pct=100*abs(wid/ref-1),
                wet_span_um=span,wet_span_error_pct=100*abs(span/wet_span-1),wet_span_reference_um=wet_span,
                travel_reduction_um=dry-span,travel_reduction_reference_um=dry-wet_span,
                travel_reduction_error_pct=100*abs((dry-span)/(dry-wet_span)-1),paired_rows=len(p),
                loading_mae_um=np.mean(abs(pred_u+off-y)),unloading_mae_um=np.mean(abs(pred_d+off-z)),
                width_mae_um=np.mean(abs((pred_d-pred_u)-(z-y))))


def outer(a,folder,prior):
    mask=np.linalg.norm(a-[255,0,0],axis=2)<75
    ps=[60,65,70,75,80,95,110,125,140,145,150,155,160,165]
    guides=[[288,301,311,322,333,362,391,419,446,455,465,473,483,491],
            [348,359,369,378,388,414,441,466,490,498,504,512,521,529]]
    raw=rows(folder/(('OL6_cycle' if prior else 'OL6')+'.csv'))
    central,_,obs_down=red(a)
    cg,_,model_down=branches('OL6',folder,prior)
    center=(central>=98)&(central<=102)
    offset=np.median((obs_down-np.interp(central,cg,model_down))[center])
    ans={}
    for lo,hi in [(65,78),(143,158)]:
        curves=[]
        for start,end in [(7.3242,7.4817333333333),(7.4817333333333,7.6392666666667)]:
            pts=[(float(r['force'])/1e6-10,-1e6*float(r['top_u'])) for r in raw if start-1e-9<=float(r['time'])<=end+1e-9]
            curves.append(np.array(sorted(pts)).T)
        diffs=[];observed=[];predicted=[];load_abs=[];return_abs=[]
        for row in range(285,420):
            p=(500.5-row)/1.314
            if not lo<=p<=hi:continue
            samples=[]
            for g in guides:
                x=round(np.interp(p,ps,g))
                hits=np.flatnonzero(mask[row,x-4:x+5])+x-4
                if len(hits) and np.ptp(hits)<=6 and (len(hits)==1 or max(np.diff(hits))<=2):
                    samples.append(np.median(hits))
            if len(samples)==2:
                w=(samples[1]-samples[0])/1.22
                est=np.interp(p,*curves[1])-np.interp(p,*curves[0])
                diffs.append(abs(est-w));observed.append(w);predicted.append(est)
                load_abs.append(abs(np.interp(p,*curves[0])+1.04*p+offset-(samples[0]-141)/1.22))
                return_abs.append(abs(np.interp(p,*curves[1])+1.04*p+offset-(samples[1]-141)/1.22))
        if diffs:ans[str(lo)+'-'+str(hi)]=dict(rows=len(diffs),width_mae_um=np.mean(diffs),loading_mae_um=np.mean(load_abs),unloading_mae_um=np.mean(return_abs),
                                         observed_width_um=np.median(observed),predicted_width_um=np.median(predicted))
    return ans


def water_outside(folder,water):
    measured=[r for r in rows(water) if r['observed_loading_um']]
    p,y,z=np.array([[float(r[k]) for k in ('effective_MPa','observed_loading_um','observed_return_um')] for r in measured]).T
    times,_=function_knots((folder/'OL11.i').read_text(),'load_func')
    raw=rows(folder/'OL11.csv')
    vals=[]
    for start,end in [(times[-3],times[-2]),(times[-2],times[-1])]:
        pts=[]
        for r in raw:
            if start-1e-8<=float(r['time'])<=end+1e-8:
                eff=float(r['force'])/1e6-10
                pts.append((eff,-1e6*float(r['top_u'])+1.04*eff))
        vals.append(np.interp(p,*np.array(sorted(pts)).T))
    u,d=vals
    off=np.median((z-d)[(p>=98)&(p<=102)])
    result={}
    for lo,hi in [(65,78),(143,158),(158,190),(143,190)]:
        mask=(p>=lo)&(p<=hi)
        result[str(lo)+'-'+str(hi)]=dict(n=int(sum(mask)),loading_mae_um=np.mean(abs((u+off-y)[mask])),
               unloading_mae_um=np.mean(abs((d+off-z)[mask])),width_mae_um=np.mean(abs(((d-u)-(z-y))[mask])))
    return result


def main():
    figure,water,prior,new,out=map(Path,sys.argv[1:])
    a=np.asarray(native(figure,SHA),dtype=float)[525:1139,1050:2155]
    obs={'OL6':red(a),'OL11':np.array([[float(r[k]) for k in ('effective_MPa','observed_loading_um','observed_return_um')]
         for r in rows(water) if r['observed_loading_um'] and 80<=float(r['effective_MPa'])<=140]).T}
    result={}
    for name,(span,dry) in {'OL6':(84.91,94.43),'OL11':(78.2447923086,87.0113493064)}.items():
        result[name]={}
        for key,folder in [('previous',prior),('candidate',new)]:
            old=key=='previous'
            result[name][key]=score(branches(name,folder,old),obs[name],span,dry)
            result[name][key]['outside_scoring_window']=outer(a,folder,old) if name=='OL6' else water_outside(folder,water)
    out.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    main()
