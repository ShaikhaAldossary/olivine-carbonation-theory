"""Confined elastic endpoint comparison, Liu et al. 2024, Tables 1–3,8; Fig 3d.
Only OL-6 determines the exponent. OL-11 and OL-10 retain their pre-reaction
calibrations. Equilibrium reduction is cross-checked against the MOOSE driver.
"""
import csv
import math
from pathlib import Path
import json
import sys
from dataclasses import dataclass

@dataclass(frozen=True)
class Specimen:
    initial_por: float
    final_por: float
    initial_h: float
    final_h: float
    dry_g: float
    mag: float
    before: float

SAMPLES={
    'OL6':Specimen(.261,.173,.005883,.005865,4.368,.0919,94.43),
    'OL11':Specimen(.252,.173,.004900,.004892,3.742,.1427,87.0113493064),
    'OL10R':Specimen(.257,.264,.005030,.005025,3.463,0,80.7786885246),
    'OL10L':Specimen(.257,.264,.005030,.005025,3.463,0,82.7981557377)}
AREA=math.pi*.0193**2/4
def root(fun,lo,hi):
    a=fun(lo)
    if a*fun(hi)>0:raise ValueError('Unbracketed root')
    for _ in range(52):
        mid=(lo+hi)/2
        if fun(mid)*a>0:lo=mid
        else:hi=mid
    return (lo+hi)/2

def state(sample,post):
    if not post:return sample.initial_h,sample.initial_por,0.,3320.,0.
    h=sample.final_h
    por=sample.final_por
    mag=sample.mag
    density=sample.dry_g*.001/(AREA*h*(1-por))
    matrix_density=(1-mag)/(1/density-mag/3000)
    return h,por,1e7,matrix_density,mag

def span(contact,st,frame,low_mpa=80,high_mpa=140):
    h,por,p,density,mag=st
    volumes=[(1-mag)/density,mag/3000]
    fractions=[(1-por)*v/sum(volumes) for v in volumes]
    def stretch(stress):
        def residual(j):
            value=stress
            for f,k,g in zip(fractions,(128.2e9,114.7e9),(80.5e9,69.9e9)):
                if f==0:continue
                x=contact*math.log(j)
                for _ in range(4):
                    term=(1-contact)*p*math.exp(x)/k
                    x-=(x+term-contact*math.log(j))/(1+term)
                value+=f/j*contact*(g*j**(-2/3)*(j*j-1)*2/3+k*(math.log(j)-x)/(1-contact))
            return value
        return root(residual,.75,1.06)
    return frame*(high_mpa-low_mpa)+h*1e6*(stretch(low_mpa*1e6)-stretch(high_mpa*1e6))

def fit(target,st,frame):
    return root(lambda c:span(c,st,frame)-target,.012,.85)

def calculate(frame=1.04,before6=94.43,after6=84.91):
    cal=SAMPLES['OL6']
    pre_c=fit(before6,state(cal,False),frame)
    post_c=fit(after6,state(cal,True),frame)
    power=math.log(post_c/pre_c)/math.log((1-cal.final_por)/(1-cal.initial_por))
    out={}
    for name,s in SAMPLES.items():
        c=pre_c if name=='OL6' else fit(s.before,state(s,False),frame)
        final_c=c*((1-s.final_por)/(1-s.initial_por))**power
        out[name]=dict(pre_c=c,post_c=final_c,pred=span(final_c,state(s,True),frame))
    return power,out

def main():
    power,results=calculate()
    if len(sys.argv)>2:
        from run_ol11_minerals import PHASES,run
        for name,s in SAMPLES.items():
            h,por,p,density,mag=state(s,True)
            PHASES['matrix']=(density,128.2e9,80.5e9)
            weights={'matrix':1-mag}
            if mag:weights['magnesite']=mag
            value=run(name,results[name]['post_c'],por,h,p,weights)
            assert abs(results[name]['pred']-value)<.002
            with open(name+'.csv') as stream:
                for row in csv.DictReader(stream):
                    if float(row['time']) in (7,8):
                        mass=1000*AREA*sum(float(row['mass_'+k]) for k in weights)
                        assert abs(mass-s.dry_g)<1e-5
            results[name]['moose_um']=value
    data=dict(exponent=power,cases=results)
    Path('transfer.json').write_text(json.dumps(data,indent=2))
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()

