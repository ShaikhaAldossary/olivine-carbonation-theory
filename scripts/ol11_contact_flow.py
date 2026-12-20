"""At the common 15 MPa effective load, transfer irreversible settlement per
fraction of starting olivine consumed. OL-5 alone sets this coefficient.
Run after ol11_flow.py in its GitHub Actions artifact directory.
"""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

from contact_transfer import AREA, fit, root
from ol11_flow import M0,H,POR,MAG,FO,DONOR_MAG,DP0,DPF,HOURS
from run_ol11_minerals import APP,block

OLIVINE_FRACTION=.8759


def mean_stretch(solid_fraction,contact,dp):
    # Average stretch of layers under common nominal traction and a linear
    # pore-pressure profile. In confined 1D nominal and Cauchy axial stress agree.
    ks,g=128.2e9,80.5e9
    def stretch(p):
        def balance(j):
            x=contact*math.log(j)
            for _ in range(6):
                term=(1-contact)*p*math.exp(x)/ks
                x-=(x+term-contact*math.log(j))/(1+term)
            elastic=g*(j*j-1)*j**(-2/3)*2/3+ks*(math.log(j)-x)/(1-contact)
            return 25e6-p+solid_fraction*contact*elastic/j
        return root(balance,.8,1.04)
    v=math.sqrt(3/5)*dp/2
    return sum(weight*stretch(1e7+x) for weight,x in [(5/18,-v),(4/9,0),(5/18,v)])


def donor_factor(span):
    h,por,mass=.004928,.268,.003502
    rho=mass/(AREA*h*(1-por))
    contact=fit(span,(h,por,0.,rho,0.),1.04)
    lost=DONOR_MAG*FO/(2*MAG)
    elastic=mean_stretch(1-por,contact,DP0)-mean_stretch(1-por-lost/(rho*AREA*h),contact,1e6)
    exposure=lost/(OLIVINE_FRACTION*mass)
    return ((.0015-elastic)/exposure,elastic,contact)


def read(name):
    with open(name) as f:return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


def main():
    calibration=json.loads((Path(__file__).resolve().parents[1]/'data/ol11-flow/ol5_dry.json').read_text())
    factor,donor_elastic,c5=donor_factor(calibration['nominal']['span_um'])
    rows=read('fine.csv')
    pos=lambda r: -H*factor*r['mag_mean']*AREA*H*FO/(2*MAG*OLIVINE_FRACTION*M0)
    deck=Path('fine.i').read_text()
    old=block('fixed',type='DirichletBC',boundary='left',variable='u',value=0)
    assert deck.count(old)==1
    # MOOSE stores converged source history in CSV. Use it to prescribe series motion.
    f=block('contact_position',type='PiecewiseLinear',
            x=' '.join(str(r['time']) for r in rows),y=' '.join(str(pos(r)) for r in rows))
    deck=deck.replace(old,block('fixed',type='FunctionDirichletBC',boundary='left',variable='u',function='contact_position'))
    deck=deck.replace('[Functions]','[Functions]\n'+f,1)
    Path('with_settlement.i').write_text(deck)
    with open('with_settlement.log','w') as log:
        job=subprocess.run([APP,'-i','with_settlement.i','Outputs/file_base=with_settlement'],stdout=log,stderr=subprocess.STDOUT)
    if job.returncode:
        print(Path('with_settlement.log').read_text()[-5000:],flush=True);job.check_returncode()
    new=read('with_settlement.csv')
    assert len(new)==len(rows)
    for a,b in zip(rows,new):
        assert abs(a['time']-b['time'])<1e-10
        assert abs(a['top_u']+pos(a)-b['top_u'])<1e-11
        for key,tol in [('force',10),('pressure_check',.2),('mag_mean',1e-4),('outlet',.1)]:
            assert abs(a[key]-b[key])<tol
    start=next(r for r in new if r['time']==0)
    delta=start['top_u']-new[-1]['top_u']
    result=dict(donor_contact=c5,donor_elastic_strain_pct=100*donor_elastic,
                settlement_per_olivine_fraction=factor,predicted_shortening_um=1e6*delta,
                predicted_strain_pct=100*delta/H,support_settlement_um=-1e6*pos(rows[-1]))
    Path('contact_prediction.json').write_text(json.dumps(result,indent=2)+'\n')
    print('OL-11 CONTACT PREDICTION',json.dumps(result),flush=True)


if __name__=='__main__':main()
