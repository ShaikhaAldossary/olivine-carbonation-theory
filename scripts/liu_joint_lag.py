"""Separate equilibrium compliance and cyclic lag using two dry observables.
OL-9 additionally supplies the transferable reaction-associated changes."""
from statistics import median
from liu_lag_time import advance, RATE


def arms(tau,wet):
    high,low=(240.,3.7) if wet else (250.,3.4)
    length=(high-low)/RATE
    at_low=advance(high,high,low,length,tau)
    start=advance(at_low,low,low,10.,tau)
    peak=advance(start,low,high,length,tau)
    def down(p): return advance(peak,high,p,(high-p)/RATE,tau)
    def up(p): return advance(start,low,p,(p-low)/RATE,tau)
    return [down(140)-down(80),median(down(p)-up(p) for p in range(80,141))]


def fit_pair(span,width,wet):
    solid=span-62.4
    def err(tau):
        travel,gap=arms(tau,wet)
        return gap*solid/travel-width
    lo,hi=.01,5.
    assert err(lo)<0<err(hi)
    for _ in range(60):
        mid=(lo+hi)/2
        if err(mid)>0:hi=mid
        else:lo=mid
    tau=(lo+hi)/2
    return tau,solid/arms(tau,wet)[0]


def parameters(inputs,cal):
    h9=.004957
    td,cd=fit_pair(cal['dry_II_um'],inputs['OL9']['dry'],False)
    tw,cw=fit_pair(cal['wet_VIII_um'],inputs['OL9']['wet'],True)
    gain=(1/cw-1/cd)*h9*1e12
    result={}
    for name,h,dry,width in [('OL9',h9,cal['dry_II_um'],inputs['OL9']['dry']),
                             ('OL6',.005883,94.43,inputs['OL6']['width_um']),
                             ('OL11',.0049,87.0113493064,inputs['OL11']['width_um'])]:
        dt,comp=fit_pair(dry,width,False)
        eq_dry=h*1e12/comp
        dry_apparent=h*60e12/(dry-62.4)
        assert eq_dry>0 and gain>0
        result[name]=dict(tau_min=dt*tw/td,added_Pa=gain,scale=eq_dry/dry_apparent,eta_Pa_h=(eq_dry+gain)*dt*tw/td/60,
                          dry_tau_min=dt,dry_equilibrium_compliance_um_MPa=comp)
    return result
