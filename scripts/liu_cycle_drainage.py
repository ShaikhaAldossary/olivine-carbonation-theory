"""Two-sided drainage sensitivity of the fixed-time cyclic model. This uses a
linearized stress-controlled Kelvin/Biot slab driven at the sample ends. It
returns the incremental change from its perfectly drained counterpart.
Usage: rate_calibration.json prior-evidence/"""
import json
from pathlib import Path
import sys
import numpy as np
from liu_rate_transfer import Column,resolved_nominal
from liu_recorded_cycle import measures,sample

VISCOSITY=2.15e-4  # Pa s, Liu Table 2, reactive fluids


def correction(t,pressure,e,tau,h,k,biot,kfluid,n_modes):
    # Pressure and E*compressive_strain use MPa. Each odd sine mode sees the
    # same normalized loading. Integrate each relaxation mode exactly on ramps.
    # Positive fluid pressure resists compression. Both face pressures are fixed.
    phi=.173
    storage=phi/kfluid+(biot-phi)/128.2e9
    m=1/storage
    odd=np.arange(1,2*n_modes,2)
    leak=(odd*np.pi/h)**2*k*m/VISCOSITY*60
    weight=8/(np.pi*odd)**2
    s=(1.+biot**2*m/e)/tau+leak
    fast=.5*(s+np.sqrt(s*s-4*leak/tau))
    slow=(leak/tau)/fast
    frac=(fast-1/tau)/(fast-slow)
    rate=np.r_[slow,fast,1/tau]
    coef=np.r_[weight*frac,weight*(1-frac),-weight.sum()]
    x=np.full_like(rate,pressure[0])
    response=np.zeros(len(t))
    cache={}
    for i,dt in enumerate(np.diff(t),1):
        key=round(dt,10)
        if key not in cache:
            oma=-np.expm1(-rate*dt)
            cache[key]=(1.-oma,dt-oma/rate)
        decay,ramp=cache[key]
        x=pressure[i-1]+(x-pressure[i-1])*decay+(pressure[i]-pressure[i-1])/dt*ramp
        response[i]=coef@x
    return h*1e12/e*response


def main():
    pars=json.loads(Path(sys.argv[1]).read_text())['fixed_time']['specimens']
    prior=Path(sys.argv[2])
    t,p,l,d,*_=resolved_nominal(True,.5)
    results={}
    for n,h,dry,kmeas in [('OL6',.005883,94.43,1.3e-20),('OL11',.0049,87.0113493064,2e-20)]:
        col=Column(n,dry,True,prior)
        par=pars[n]
        scale,gain,eta=par['scale'],par['gain_Pa'],par['eta_Pa_h']*60
        e=col.modulus(scale,gain)
        tau=eta/e
        base=col.motion((t,p,l,d),scale,gain,eta)
        unperturbed=np.array(measures(p,base,l,d))
        out={}
        for label,k in ([('step_VI',kmeas),('forward_OL11',6.366959976319049e-21)] if n=='OL11' else [('step_VI',kmeas)]):
            rows=[]
            for biot in (.6, .8, 1.):
                for kfluid in (1e9,2e9,3e9):
                    shift=correction(t,p,e,tau,h,k,biot,kfluid,16)
                    check=correction(t,p,e,tau,h,k,biot,kfluid,32)
                    delta=np.max(abs(check-shift))
                    assert delta<.001
                    pred=np.array(measures(p,base+check,l,d))
                    rows.append(dict(biot=biot,Kfluid_GPa=kfluid/1e9,
                                     span_correction_um=pred[0]-unperturbed[0],
                                     width_correction_um=pred[1]-unperturbed[1],
                                     max_truncation_difference_um=delta))
            out[label]=rows
        results[n]=out
    Path('drainage_sensitivity.json').write_text(json.dumps(results,indent=2)+'\n')
    for n,configs in results.items():
        for config,r in configs.items():
            print(n,config,[(min(v[k] for v in r),max(v[k] for v in r)) for k in ('span_correction_um','width_correction_um')])

if __name__=='__main__': main()
