"""Nonlinear tangent-delay and OL-9-only recovery tests. See constitutive_checks.md.
Args: native figure, frozen rate calibration, cycle inputs, donor calibration,
prior evidence directory, earlier scores, paired OL-11 observations."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq,least_squares
from liu_rate_transfer import (Column,SPEC,calibration_metrics,recorded,resolved_nominal,
                               return_pressures,FRAME,native)
from liu_recorded_cycle import measures,sample
from score_liu_rate_transfer import aligned,read,errors
from run_liu_contact_memory import cycle


class TangentColumn(Column):
    def motion(self,h,scale,gain,tau):
        t,p=h[:2]
        # With viscosity = time * current equilibrium tangent, the internal
        # equilibrium stress obeys a linear lag even when the mineral stress
        # is nonlinear. Use the backward-Euler update on applied stress.
        internal=np.empty_like(p)
        internal[0]=p[0]
        for i,dt in enumerate(np.diff(t),1):
            internal[i]=(tau*internal[i-1]+dt*p[i])/(tau+dt)
        c=self.coefficients(scale,gain)
        z=(internal-self.peak)/c[1]
        for _ in range(6):
            val=(((c[4]*z+c[3])*z+c[2])*z+c[1])*z+self.peak-internal
            jac=((4*c[4]*z+3*c[3])*z+2*c[2])*z+c[1]
            z-=val/jac
        assert min(z)>-300 and max(z)<40 and max(abs(val))<1e-7
        return self.origin+z+FRAME*p


def hold(h,y):
    x=h[-1]
    exact=np.isclose(x,np.round(x))
    return np.median(y[exact&(x>=680)&(x<=684)])-np.median(y[exact&(x>=736)&(x<=740)])


def main():
    jpg,rate,inp,donor,prior,sc,obs11=map(Path,sys.argv[1:])
    a=np.asarray(native(jpg,'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'))
    rate,inp,donor,sc=[json.loads(x.read_text()) for x in (rate,inp,donor,sc)]
    dryspan={'OL9':donor['dry_II_um'],'OL6':94.43,'OL11':87.0113493064}
    paired=np.array([[float(r[k]) for k in ('effective_MPa','observed_loading_um','observed_return_um')]
                    for r in read(obs11) if r['observed_loading_um'] and 80<=float(r['effective_MPa'])<=140])
    dry,wet,ta,columns={},{},{},{}
    h9=recorded(a,True)
    pfit=return_pressures(a,'OL9',True)
    for n in SPEC:
        dry[n]=TangentColumn(n,dryspan[n],False,prior)
        wet[n]=TangentColumn(n,dryspan[n],True,prior)
        columns[n]=Column(n,dryspan[n],True,prior)
        hist=recorded(a,False) if n=='OL9' else resolved_nominal(False,.125)
        p_dry=return_pressures(a,n,False)
        width=inp[n]['dry'] if n=='OL9' else inp[n]['width_um']
        def resid(x):
            return np.array(calibration_metrics(dry[n],hist,(x[0],0.,x[1]),p_dry))-[dryspan[n],width]
        sol=least_squares(resid,[.9,1.6],bounds=([.5,.1],[1.5,5.]))
        assert sol.success and max(abs(sol.fun))<.001
        ta[n]=sol.x
    def tangent(n,g): return ta[n][0],g,ta[n][1]
    gt=brentq(lambda g:calibration_metrics(wet['OL9'],h9,tangent('OL9',g),pfit)[0]-donor['wet_VIII_um'],0.,12.e9)
    def params(n,g,exponent):
        rat=rate['dry'][n]
        factor=columns[n].modulus(rat['scale'],g)/rat['dry_secant_Pa']
        return rat['scale'],g,rat['dry_eta_Pa_min']*factor**exponent
    def match_span(k):
        return brentq(lambda g:calibration_metrics(columns['OL9'],h9,params('OL9',g,k),pfit)[0]-donor['wet_VIII_um'],0.,12e9)
    # Recover donor low-hold motion from the two prespecified image windows.
    def median_y(lo,hi):
        vals=[]
        for x in range(lo,hi+1):
            idx=np.flatnonzero(a[865:889,x].max(axis=1)<95)
            if len(idx):vals.append(np.median(idx))
        return np.median(vals)
    obs_hold=(median_y(736,740)-median_y(680,684))*800/404.5
    def hres(k):
        g=match_span(k)
        return hold(h9,columns['OL9'].motion(h9,*params('OL9',g,k)))-obs_hold
    k=brentq(hres,0.,1.)
    gf=match_span(k)
    out={'measured_donor_recovery_um':obs_hold,'hold_calibrated_exponent':k,'tangent_gain_Pa':gt,
         'intermediate_gain_Pa':gf,'dry_scale_time':{n:v.tolist() for n,v in ta.items()}}
    rr=cycle(.25)
    tt,pp=np.array([z[:2] for z in rr]).T
    hist=(tt,pp,np.array([z[2]=='load' for z in rr]),np.array([z[2]=='return' for z in rr]))
    xx=np.arange(80.,141.,2.)
    for rule in ('tangent_time','donor_hold_exponent'):
        res={}
        for n in SPEC:
            h=h9 if n=='OL9' else hist
            u=(wet[n].motion(h,*tangent(n,gt)) if rule=='tangent_time' else columns[n].motion(h,*params(n,gf,k)))
            span,width=measures(h[1],u,h[2],h[3])
            res[n]=errors(span,width,dryspan[n],sc['comparisons'][n])
            if n=='OL9':res[n]['recovery_um']=hold(h,u)
            if n=='OL11':res[n].update(aligned(xx,sample(h[1],u,h[2],xx),sample(h[1],u,h[3],xx),paired))
        out[rule]=res
    # Acceptance diagnostic after the independent fits. Boundaries use the
    # previous widths and experimental uncertainties are not inferred here.
    from functools import lru_cache
    @lru_cache(None)
    def evaluation(exponent):
        gain=match_span(exponent)
        rr={}
        for n in ('OL6','OL11'):
            motion=columns[n].motion(hist,*params(n,gain,exponent))
            span,w=measures(hist[1],motion,hist[2],hist[3])
            rr[n]=errors(span,w,dryspan[n],sc['comparisons'][n])
            if n=='OL11':
                rr[n].update(aligned(xx,sample(hist[1],motion,hist[2],xx),sample(hist[1],motion,hist[3],xx),paired))
        return rr
    levels=np.linspace(0.,1.,21)
    audit={}
    for n in ('OL6','OL11'):
        widths=[evaluation(k)[n]['width_um'] for k in levels]
        assert np.all(np.diff(widths)>0)
        ref=sc['comparisons'][n]
        measured=ref['observed_width_um']
        tol=abs(ref['width_error_pct'])/100
        def boundary(threshold):
            if threshold<=widths[0]:return 0.
            if threshold>=widths[-1]:return 1.
            return brentq(lambda z:evaluation(z)[n]['width_um']-threshold,0.,1.,xtol=1e-7)
        audit[n]=[boundary(measured*(1-tol)),boundary(measured*(1+tol))]
    out['diagnostic_width_intervals_conditional_on_monotone_transfer']=audit
    lo=max(v[0] for v in audit.values())
    hi=min(v[1] for v in audit.values())
    if lo<=hi:
        # This is an outcome-derived feasibility test. Never use the midpoint
        # as a proposed model coefficient.
        focus=[evaluation(v) for v in np.linspace(lo,hi,11)]
        out['within_both_width_intervals']={n:{key:[min(r[n][key] for r in focus),max(r[n][key] for r in focus)]
              for key in (['change_error_pct','span_error_pct','width_error_pct','loading_mae_um','unloading_mae_um','width_mae_um']
              if n=='OL11' else ['change_error_pct','span_error_pct','width_error_pct'])} for n in ('OL6','OL11')}
    Path('rate_law_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    for rule in ('tangent_time','donor_hold_exponent'):
        print(rule,[(n,round(out[rule][n]['change_error_pct'],3),round(out[rule][n]['width_error_pct'],3)) for n in ('OL11','OL6')])

if __name__=='__main__':main()
