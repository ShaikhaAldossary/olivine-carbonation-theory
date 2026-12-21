"""Run the predeclared assay and dry-reversal transfer on the original MOOSE histories."""
import json
import math
from pathlib import Path
from statistics import median
import sys
from liu_series_compliance import calculate
from liu_network_curve import network_curve
from liu_pore_budget import pore_budget
from run_liu_brine import interp,rows,solve,function_knots


def reversal(prior,pars,stiffness_ratio):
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
        # At fixed viscosity and ramp rate, the pressure release scale is
        # proportional to compliance. Carry the dry spectrum to the wet column.
        dx=(high-p)/stiffness_ratio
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
    app,prior,lawpath,assaypath,waterpath,curvepath=sys.argv[1:]
    prior=Path(prior)
    law=json.loads(Path(lawpath).read_text())
    six=json.loads(Path(assaypath).read_text())['samples']['OL6']
    water=json.loads(Path(waterpath).read_text())
    pore=pore_budget()
    frac=pore['remaining']
    law['OL6_multiplier']=six['brine_multiplier']*frac['OL6']/frac['OL14']
    cyc=json.loads((prior/'cycle_results.json').read_text())
    c6=(six['wet_span_um']-cyc['OL6']['unloading_span_um'])/60
    water_series=calculate(prior)['samples']['OL11']
    c11=water_series['wet_series_compliance_um_per_MPa']
    wet_span=cyc['OL11']['unloading_span_um']+60*c11
    ratio=(wet_span-62.4)/(water_series['dry_span_um']-62.4)
    # OL-11 uses the forward magnesite inventory. Conserved forsterite
    # carbonation adds CO2 to solids with molar ratio M_CO2/M_MgCO3.
    initial_mass=3.559
    carbonate=json.loads((prior/'finite_contact.json').read_text())['carbonate_g']
    reacted_mass=initial_mass+carbonate*44.010/84.313
    water_fraction=1-pore['cm3_per_gram_index']*initial_mass*(carbonate/reacted_mass)/.36
    assert 0<water_fraction<1
    curve=network_curve(prior,json.loads(Path(curvepath).read_text()),six,c6)
    results={'OL6':solve(app,prior,'OL6',law,c6,extra_reversible=curve),
             'OL11':solve(app,prior,'OL11',law,c11,reversal(prior,water,ratio*water_fraction)),
             'pore_budget':pore,'wet_to_dry_water_compliance':ratio,'mobile_water_fraction':water_fraction,
             'OL11_forward_magnesite_g':carbonate,'OL11_stoichiometric_final_solid_mass_g':reacted_mass}
    Path('assay_results.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':
    main()
