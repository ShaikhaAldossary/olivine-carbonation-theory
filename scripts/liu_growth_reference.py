"""Independent uniform-state and thickness-integrated checks for the two MOOSE runs.
From the repository root, run with the two results JSONs and the original flow ZIP.
"""
import csv
import json
import math
from io import StringIO
from pathlib import Path
import sys
from zipfile import ZipFile

H=.0049
AREA=math.pi*.0193**2/4
P=1e7
R=8.314462618
T=423.15
M=.084313
RHO=3000.
C0=300.
C=.06611447057821192
HP=(128.2e9,80.5e9)
MP=(114.7e9,69.9e9)
HOST_RHO=.003559/(AREA*H*.748)


def zero(fun,lo,hi):
    val=fun(lo)
    assert val*fun(hi)<=0
    for _ in range(64):
        mid=(lo+hi)/2
        if fun(mid)*val>0:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2


def branch(j,pair,ref_volume,p):
    bulk,shear=pair
    x=zero(lambda x: x+(1-C)*p*math.exp(x)/bulk-C*math.log(j),-.2,.2)
    b=math.exp(x)
    # ref_volume = M_s^ref/rho_s^ref. Current volume fraction = ref_volume*b/J.
    trace=ref_volume/j*C*bulk/(1-C)*(math.log(j)-x)
    axial=trace+ref_volume/j*C*shear*(j*j-1)*j**(-2/3)*2/3
    return b,-trace,axial


def state(host,mag,tau,p):
    j=zero(lambda j:tau-p+branch(j,HP,host,p)[2]+branch(j,MP,mag,p)[2],.85,1.03)
    b,pc,_=branch(j,MP,mag,p)
    log_omega=M*b/RHO*pc/(R*T)
    return j,log_omega


def flow(host,mag,tau,dp):
    return sum(w*state(host,mag,tau,P+x*math.sqrt(3/5)*dp/2)[0] for x,w in [(-1,5/18),(0,4/9),(1,5/18)])


def expected(archive):
    with ZipFile(archive) as z:
        rows=list(csv.DictReader(StringIO(z.read('fine.csv').decode())))
        moving=list(csv.DictReader(StringIO(z.read('with_settlement.csv').decode())))
    end=rows[-1]
    mag=float(end['mag_mean'])/RHO
    host=float(end['mass_matrix'])/(H*HOST_RHO)
    support=-1e6*(float(moving[-1]['top_u'])-float(end['top_u']))
    short=1e6*H*(flow(.748,0,25e6,4e4)-flow(host,mag,25e6,5.6e5))
    wet_span=60*1.04+1e6*H*(state(host,mag,90e6,P)[0]-state(host,mag,150e6,P)[0])
    rho_earth=3160.
    ref_mag=.003742*.1427/(AREA*H*RHO)
    ref_all=.003742/(rho_earth*AREA*H)
    eq=math.exp(state(ref_all-ref_mag,ref_mag,25e6,P)[1])
    compare=dict(continuum_shortening_um=short,reactive_piston_shortening_um=short+support,wet_unloading_span_um=wet_span)
    return compare,eq


def check(growth_path,flow_path,archive):
    g=json.loads(Path(growth_path).read_text())
    f=json.loads(Path(flow_path).read_text())
    predicted,eq=expected(archive)
    # Companion code uses a 3-point average, MOOSE resolves the gradient in space.
    for k,v in predicted.items():
        assert abs(f[k]-v)<.002,(k,v,f[k])
    assert abs(g['conditioned_endpoint']['omega_eq']-eq)<1e-8
    for t,d in g['refined']['states'].items():
        total=d['stock_pairs_mol_m3']; t=int(t)
        tau=0 if t==0 else (55e6 if t==4 else 25e6)
        pressure=0 if t==0 else P
        if total<=C0+1e-8:
            solid=0.
        else:
            def balance(n):
                _,z=state(.748,n*M/RHO,tau,pressure)
                return n+C0*math.exp(z/2)-total
            solid=zero(balance,0,total)
        assert abs(solid-d['solid_pairs_mol_m3'])<1e-6
    print(json.dumps(dict(independent_flow=predicted,independent_endpoint_omega_eq=eq,checked=True),indent=2))


if __name__=='__main__':
    check(*sys.argv[1:4])
