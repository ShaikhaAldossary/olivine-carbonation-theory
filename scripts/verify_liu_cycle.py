"""Independent uniaxial balance on the OL-11 post-hold solver path.
Run from the evidence folder. Stress reconstruction is independent of its
MOOSE material wrapper, with a common pressure and constant solid masses."""
import csv
import json
import math
from pathlib import Path
from check_history_equilibrium import mineral_stress
from contact_transfer import AREA, fit, root


def main():
    results=json.loads(Path('cycle_results.json').read_text())
    h=.0049;por=.252
    rho=.003559/(AREA*h*(1-por))
    contact=fit(87.0113493064,(h,por,0.,rho,0.),1.04)
    checks={}
    for name in ['OL11','OL11_joint','OL11_zero']:
        with open(name+'.csv') as f:
            rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f) if float(r['time'])>=222]
        ref=rows[0]
        assert ref['time']==222
        lock=1+(ref['top_u']-ref['bottom_u'])/h
        host=ref['mass_matrix']/(h*rho);mag=ref['mag_mean']/3000
        base=lambda j: (mineral_stress(j,1e7,host,contact,128.2e9,80.5e9)
                       +mineral_stress(j,1e7,mag,contact,114.7e9,69.9e9)-1e7)
        cfg=results['joint_calibration']['OL11']
        scale=cfg['scale'] if name=='OL11_joint' else 1.
        gain=cfg['added_Pa'] if name=='OL11_joint' else 5.836565817807515e9
        visc=results[name]['viscosity_GPa_min']*1e9/60
        previous=lock;time=222.
        errors=[];energy=0
        for row in rows[1:]:
            dt=row['time']-time
            def residual(j):
                return scale*(base(j)+250e6)-250e6+gain*(j-lock)+visc*(j-previous)/dt+row['force']
            j=root(residual,.90,1.03)
            direct=1+(row['top_u']-row['bottom_u'])/h
            errors.append(abs(j-direct)*h*1e6)
            energy+=visc*(j-previous)**2/dt
            previous=j;time=row['time']
        assert max(errors)<.005,(name,max(errors))
        checks[name]=dict(max_length_difference_um=max(errors),dissipated_J_per_m3=energy,steps=len(errors))
    Path('independent_cycle_check.json').write_text(json.dumps(checks,indent=2)+'\n')


if __name__=='__main__':
    main()
