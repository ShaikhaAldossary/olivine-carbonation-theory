"""Compare equal-clogging and sheltered diffusive mineral deposition.
Calibrate both on OL-5. Run in an empty folder with the OL-11 scoring CSV.
The analytical reactor accounts for retained advective and diffusive carbon
separately; this is not a pore-scale or full chemistry calculation."""
import csv
import json
import math
from pathlib import Path
import sys
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from statistics import mean

A=math.pi*.0193**2/4
D=2e-10
MU=2.15e-4
MM=.084313
RHO=3000.
CWATER=(25.81+(27.81-25.81)*(100-75.99)/(101.33-75.99))/22.414*1000
# H (m), initial porosity and k, end differential pressure (Pa), duration (Fig. 4,
# horizontal axis, approx.), terminal permeability, assay-derived carbonate (kg).
SPEC={
 'OL5':(.004928,.268,8.7e-17,1e6,90.,4.5e-21,.003673*.1244),
 'OL6':(.005883,.261,9.4e-17,1e6,166.,1.3e-20,.004368*.0919),
 'OL7':(.004910,.257,2.4e-16,1.03e6,67.,2.4e-21,.003691*.1357),
 'OL11':(.004900,.252,3.1e-17,5.6e5,218.,2e-20,.003742*.1427)}


def rates(spec,c):
    h,phi,k0,*_=spec
    return 3600*A*c*MM*k0/(MU*h),3600*A*c*MM*D/h


def reactor(spec,c,b,alpha,chi,t):
    h,phi,k0,pf,duration,_,_=spec
    beta=b/(RHO*A*h*phi)
    qa,qd=rates(spec,c)
    diff=qd*alpha*t
    z=beta*chi*diff
    # Integrating factor for exp(beta*(M_adv+chi*M_diff)).
    adm=quad(lambda u:math.exp(-z*u)*(4e4+(pf-4e4)*u*t/duration),0.,1.)[0]
    adv=math.log1p(beta*qa*t*adm)/beta
    return adv,diff,k0*math.exp(-beta*adv-z)


def calibrate(c,chi):
    spec=SPEC['OL5']
    h,phi,k0,pf,t,kf,m=spec
    qa,qd=rates(spec,c)
    if chi == 1:
        b=math.log(k0/kf)*RHO*A*h*phi/m
        residual=lambda g:sum(reactor(spec,c,b,g,chi,t)[:2])-m
        alpha=brentq(residual,0,4)
    elif chi == 0:
        beta=(k0/kf-1)/(qa*t*(4e4+pf)/2)
        b=beta*RHO*A*h*phi
        connected=math.log(k0/kf)/beta
        alpha=(m-connected)/(qd*t)
    else:
        def active_coefficient(g):
            return math.log(k0/kf)*RHO*A*h*phi/(m-(1-chi)*qd*g*t)
        def residual(g):
            return sum(reactor(spec,c,active_coefficient(g),g,chi,t)[:2])-m
        alpha=brentq(residual,0,m/(qd*t))
        b=active_coefficient(alpha)
    assert alpha>=0
    return b,alpha


def run(c,chi,observed):
    b,alpha=calibrate(c,chi)
    out={'connected_coefficient':b,'gradient_fraction':alpha,'specimens':{}}
    for name,s in SPEC.items():
        h,phi,k0,pf,t,kf,m=s
        inlet=CWATER if name=='OL11' else c
        a,d,k=reactor(s,inlet,b,alpha,chi,t)
        qa,qd=rates(s,inlet)
        beta=b/(RHO*A*h*phi)
        def balance(time,y):
            kg=k0*math.exp(-beta*(y[0]+chi*y[1]))
            return [qa*(kg/k0)*(4e4+(pf-4e4)*time/t),qd*alpha]
        ivp=solve_ivp(balance,[0,t],[0.,0.],rtol=1e-9,atol=1e-15)
        assert ivp.success and max(abs(z-e) for z,e in zip(ivp.y[:,-1],(a,d)))<5e-12
        result=dict(advected_carbonate_g=1000*a,diffusive_carbonate_g=1000*d,
                    total_carbonate_g=1000*(a+d),observed_carbonate_g=1000*m,
                    carbonate_error_pct=100*((a+d)/m-1),k_m2=k,observed_k_m2=kf,
                    k_error_pct=100*(k/kf-1),log_k_error=math.log10(k/kf))
        if name=='OL5':
            assert abs(k/kf-1)<1e-8 and abs((a+d)/m-1)<1e-8
        if name=='OL11':
            result['figure4_log_mae']=mean(abs(math.log10(reactor(s,inlet,b,alpha,chi,x)[2]/v))
                                           for x,v in observed)
        out['specimens'][name]=result
    return out


if __name__=='__main__':
    with open(sys.argv[1]) as f:
        obs=[(float(r['time_h']),float(r['observed'])) for r in csv.DictReader(f) if r['quantity']=='k']
    out={}
    # Brine has 0.64 M bicarbonate plus unknown dissolved CO2. The upper scenario
    # uses the existing pure-water CO2 estimate as a proxy. Lower scenarios
    # assess solubility uncertainty; they are not measured brine concentrations.
    for c in (640.,640.+.75*CWATER,640.+CWATER):
        out[str(round(c,3))]={label:run(c,chi,obs) for label,chi in [('sheltered',0),('equal',1)]}
    sweep=[]
    for i in range(21):
        c=640+i*CWATER/20
        for j in range(21):
            chi=j/20
            b,g=calibrate(c,chi)
            # Across one specimen length, a concentration difference greater
            # than the inlet concentration is outside this gradient scenario.
            if 0<=g<=1:
                s=SPEC['OL11']
                a,d,k=reactor(s,CWATER,b,g,chi,s[4])
                sweep.append((k,1000*(a+d)))
    out['feasible_grid']=dict(points=len(sweep), design_points=441,
                              k_range_m2=[min(x for x,_ in sweep),max(x for x,_ in sweep)],
                              carbonate_range_g=[min(x for _,x in sweep),max(x for _,x in sweep)])
    target=SPEC['OL11']
    donors=[SPEC[n] for n in ('OL5','OL6','OL7')]
    out['passive_bypass_check']=dict(
        max_common_absolute_floor_m2=min(s[5] for s in donors),
        max_common_relative_floor=min(s[5]/s[2] for s in donors),
        max_transferred_relative_floor_m2=target[2]*min(s[5]/s[2] for s in donors),
        same_load_OL5_upper_m2=SPEC['OL5'][5],
        same_load_OL5_fraction_at_OL11_m2=target[2]*SPEC['OL5'][5]/SPEC['OL5'][2],
        shortfall_from_best_grid_k_m2=target[5]-max(k for k,_ in sweep))
    Path('transport_partition.json').write_text(json.dumps(out,indent=2)+'\n')
