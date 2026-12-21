"""Run the predeclared assay and dry-reversal transfer on the original MOOSE histories."""
import json
import math
from pathlib import Path
from statistics import median
import sys
from liu_series_compliance import calculate
from run_liu_brine import interp,rows,solve,function_knots


def reversal(prior,pars):
    name='OL11'
    deck=(prior/(name+'.i')).read_text()
    times,_=function_knots(deck,'load_func')
    raw=rows(prior/(name+'.csv'))
    curves=[]
    for a,b in [(times[-3],times[-2]),(times[-2],times[-1])]:
        pts=sorted((r['force']/1e6-10,-1e6*r['top_u']) for t,r in raw.items() if a-1e-8<=t<=b+1e-8)
        curves.append(tuple(zip(*pts)))
    low,high=3.7,240.
    mid=(low+high)/2
    def gap(p):return interp(*curves[1],p)-interp(*curves[0],p)
    def release(p):
        # Preserve distance as fraction of the dry and wet pressure excursions.
        dx=(high-p)*(250-3.4)/(high-low)
        return -math.expm1(-(max(0.,dx)/pars['scale_MPa'])**pars['shape'])
    def raw_width(p):
        return gap(p) if p<=mid else gap(mid)*release(p)/release(mid)
    grid=list(range(80,141,2))
    norm=median(gap(p) for p in grid)/median(raw_width(p) for p in grid)
    def delta(p):
        # The low hold retains its original displacement at reloading onset.
        gate=max(0.,min(1.,4*(p-low)/(high-low)))
        return gate*(norm*raw_width(p)-gap(p))
    return delta


def main():
    app,prior,lawpath,assaypath,waterpath=sys.argv[1:]
    prior=Path(prior)
    law=json.loads(Path(lawpath).read_text())
    six=json.loads(Path(assaypath).read_text())['samples']['OL6']
    water=json.loads(Path(waterpath).read_text())
    law['OL6_multiplier']=six['brine_multiplier']
    cyc=json.loads((prior/'cycle_results.json').read_text())
    c6=(six['wet_span_um']-cyc['OL6']['unloading_span_um'])/60
    c11=calculate(prior)['samples']['OL11']['wet_series_compliance_um_per_MPa']
    results={'OL6':solve(app,prior,'OL6',law,c6),
             'OL11':solve(app,prior,'OL11',law,c11,reversal(prior,water))}
    Path('assay_results.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':
    main()
