"""Estimate dry viscosity and equilibrium mineral tangent jointly, then transfer
one wet contact modulus from OL-9 under either fixed viscosity or fixed lag.
Usage: Figure3.jpg cycle_inputs.json ol9_history_calibration.json cyclic-evidence/"""
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.stats import theilslopes
from liu_ol9_history import centers
from liu_cycle_inputs import band,DRY
from contact_transfer import AREA, fit
from check_history_equilibrium import mineral_stress
from liu_recorded_cycle import record, measures, sample
from liu_contact_memory import FRAME, nominal
from ol11_observations import native

SPEC={'OL9':(.004957,.272,.003507,'OL9_cycle',7.),
      'OL6':(.005883,.261,.004225,'OL6_cycle',7.),
      'OL11':(.0049,.252,.003559,'OL11',222.)}


class Column:
    def __init__(self, name, dry_span, wet, prior):
        h,por,m0,stem,anchor=SPEC[name]
        self.h=h
        rho=m0/(AREA*h*(1-por))
        contact=fit(dry_span,(h,por,0.,rho,0.),FRAME)
        self.peak=240. if wet else 250.
        pressure=1e7 if wet else 0.
        matrix,mag=1-por,0.
        self.bottom=0.
        if wet:
            with (prior/(stem+'.csv')).open() as f:
                r=next(x for x in csv.DictReader(f) if float(x['time'])==anchor)
            matrix=float(r['mass_matrix'])/(h*rho)
            if name=='OL11':
                mag=float(r['mag_mean'])/3000
            elif 'mass_magnesite' in r:
                mag=float(r['mass_magnesite'])/(h*3000)
        def mech(j):
            return (mineral_stress(j,pressure,matrix,contact,128.2e9,80.5e9)
                    +mineral_stress(j,pressure,mag,contact,114.7e9,69.9e9)-pressure)
        lock=brentq(lambda j:mech(j)+250e6,.9,1.03)
        if wet:
            declared=float(re.search("lock_stretch = '([^']+)'",(prior/(stem+'.i')).read_text())[1])
            assert abs(lock-declared)<1e-9
            self.bottom=float(r['top_u'])-h*(lock-1.)
        self.origin=-1e6*(self.bottom+h*(lock-1.))
        # Quartic interpolation of the smooth mineral stress in micrometre
        # increments about peak compression; verify error on an offset grid.
        z=np.linspace(-300.,40.,101)
        def stress(z): return (-mech(lock-z/(h*1e6))-250e6)*1e-6
        self.coeff=np.polynomial.polynomial.polyfit(z,[stress(a) for a in z],4)
        cz=z[:-1]+.43*np.diff(z)
        assert max(abs(np.polynomial.polynomial.polyval(cz,self.coeff)-[stress(a) for a in cz]))<.001
        self.coeff[0]=0.

    def coefficients(self, scale, gain):
        c=self.coeff*scale
        c[1]+=gain/(self.h*1e12)
        return c

    def modulus(self,scale,gain):
        c=self.coefficients(scale,gain)
        def z(p): return brentq(lambda x:np.polynomial.polynomial.polyval(x,c)+self.peak-p,-300,40)
        return self.h*60e12/(z(140)-z(80))

    def motion(self,history,scale,gain,eta):
        t,p,up,down=history[:4]
        c0,c1,c2,c3,c4=self.coefficients(scale,gain)
        visc=eta/(self.h*1e12)  # Pa min -> MPa min per micrometre
        z=0.
        # Recorded plateaux can start slightly below the nominal peak stress.
        if abs(p[0]-self.peak)>1e-10:
            z=brentq(lambda x:(((c4*x+c3)*x+c2)*x+c1)*x+self.peak-p[0],-300,40)
        arr=[z]
        for dt,pressure in zip(np.diff(t),p[1:]):
            k=visc/dt
            rhs=pressure-self.peak+k*z
            for _ in range(4):
                val=(((c4*z+c3)*z+c2)*z+c1+k)*z-rhs
                jac=((4*c4*z+3*c3)*z+2*c2)*z+c1+k
                z-=val/jac
            arr.append(z)
        assert min(arr)>-300 and max(arr)<40
        return self.origin+np.asarray(arr)+FRAME*p

    def metrics(self,history,scale,gain,eta):
        p,up,down=history[1:4]
        return measures(p,self.motion(history,scale,gain,eta),up,down)


def resolved_nominal(wet, step=.5, hold_step=.025):
    t,p,up,down,low,high=nominal(wet,step)
    # The nominal geometry contains just two timestamps for the lower hold.
    # Resolve the decay during that hold before using backward Euler.
    i=int(np.argmax(np.diff(t)))
    assert p[i]==p[i+1]==low
    interior=np.linspace(t[i],t[i+1],1+int(np.ceil((t[i+1]-t[i])/hold_step)))[1:-1]
    tf=np.r_[t[:i+1],interior,t[i+1:]]
    mask=lambda side:np.r_[side[:i+1],np.zeros(len(interior),bool),side[i+1:]]
    return tf,np.interp(tf,t,p),mask(up),mask(down),low,high


def recorded(a,wet):
    t,p,up,down,_,xs=record(a,wet)
    # Preserve measured breakpoints, with smaller substeps inside each pixel.
    tf=np.linspace(t[0],t[-1],8*(len(t)-1)+1)
    pf=np.interp(tf,t,p)
    mask=lambda side:(tf>=min(t[side]))&(tf<=max(t[side]))
    return tf,pf,mask(up),mask(down),np.interp(tf,t,xs)


def return_pressures(a, name, wet):
    # OL-9 slope targets were estimated on the black and blue traces at the
    # same time columns. Recover precisely the pressure values used there.
    if name=='OL9':
        grid=[]
        bounds=(839,871) if wet else (791,819)
        for x in range(bounds[0],bounds[1]+1):
            y=centers(a,787 if wet else 220,952 if wet else 430,x,95,True)
            u=centers(a,730 if wet else 95,837 if wet else 205,x,95,False)
            if y is not None and u is not None:
                pressure=(1059.5-y)/1.6-10 if wet else (503.5-y)/(462/300)
                if 80<=pressure<=140: grid.append(pressure)
        assert len(grid)>=12
        return np.array(sorted(grid))
    # Readable dry return rows in panel d, including gaps in the dash-dot line.
    crop=a[525:1139,1050:2155].astype(float)
    gray=name=='OL11'
    return band(crop,193 if gray else [255,0,0],DRY[name][1],4,42 if gray else 75,gray)[0]


def calibration_metrics(column,h,parameters,slopes):
    p,up,down=h[1:4]
    y=column.motion(h,*parameters)
    travel=60*theilslopes(sample(p,y,down,slopes),slopes).slope
    return travel,measures(p,y,up,down)[1]


def calibration(a,inputs,donor,prior):
    dryspan={'OL9':donor['dry_II_um'],'OL6':94.43,'OL11':87.0113493064}
    widths={'OL9':inputs['OL9']['dry'],**{n:inputs[n]['width_um'] for n in ('OL6','OL11')}}
    dry,wet,elastic,history={},{},{},{}
    for name in SPEC:
        dry[name]=Column(name,dryspan[name],False,prior)
        wet[name]=Column(name,dryspan[name],True,prior)
        history[name]=recorded(a,False) if name=='OL9' else resolved_nominal(False,.125)
        pressures=return_pressures(a,name,False)
        def residual(x):
            scale,eta=np.exp(x)
            return np.array(calibration_metrics(dry[name],history[name],(scale,0.,eta*1e9),pressures))-[dryspan[name],widths[name]]
        # Check multiple starts on the physically short-time branch.
        fits=[least_squares(residual,np.log([.9,guess]),bounds=(np.log([.5,.2]),np.log([1.5,120.])))
              for guess in (12.,30.)]
        best=min(fits,key=lambda f:f.cost)
        assert best.success and max(abs(best.fun))<.005,(name,best.fun)
        scale,eta=np.exp(best.x);eta*=1e9
        e=dry[name].modulus(scale,0.)
        elastic[name]=dict(scale=scale,dry_eta_Pa_min=eta,dry_secant_Pa=e,dry_lag_min=eta/e)
    h9=recorded(a,True)
    pressures=return_pressures(a,'OL9',True)
    out={'dry':elastic}
    for rule in ('fixed_viscosity','fixed_time'):
        def params(n,gain):
            pars=elastic[n];scale=pars['scale']
            eta=pars['dry_eta_Pa_min']
            if rule=='fixed_time':
                eta*=wet[n].modulus(scale,gain)/pars['dry_secant_Pa']
            return scale,gain,eta
        gain=brentq(lambda g:calibration_metrics(wet['OL9'],h9,params('OL9',g),pressures)[0]-donor['wet_VIII_um'],
                    0.,12.e9)
        travel=wet['OL9'].motion(h9,*params('OL9',gain))
        ix=h9[4]
        rec=np.median(travel[(ix>=680)&(ix<=684)&(np.isclose(ix,np.round(ix)))])-np.median(
            travel[(ix>=736)&(ix<=740)&(np.isclose(ix,np.round(ix)))])
        out[rule]={'added_modulus_Pa':gain,'donor_recorded_span_and_width_um':calibration_metrics(wet['OL9'],h9,params('OL9',gain),pressures),
                   'donor_low_hold_recovery_um':rec,'specimens':{}}
        for n in SPEC:
            scale,_,eta=params(n,gain)
            out[rule]['specimens'][n]=dict(scale=scale,gain_Pa=gain,eta_Pa_h=eta/60)
    return out


if __name__=='__main__':
    a=np.asarray(native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'))
    inp,donor=[json.loads(Path(f).read_text()) for f in sys.argv[2:4]]
    pars=calibration(a,inp,donor,Path(sys.argv[4]))
    Path('rate_calibration.json').write_text(json.dumps(pars,indent=2)+'\n')
