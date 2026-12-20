"""Calibrate axial series-contact memory using the native OL-9 pressure and hold
from Liu Fig. 3. CLI: Figure-3.jpg cycle_inputs.json OL9-calibration.json.
Writes coefficients sufficient to replay a stress-controlled experiment."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from liu_cycle_inputs import time_limb
from liu_lag_time import advance
from liu_recorded_cycle import record, sample
from ol11_observations import native

FRAME = 1.04  # external piston motion in micrometres per MPa
LEVELS = np.arange(80., 141., 2.)
H9 = .004957


def states(t, p, low, high, tau):
    """Exact exponential pressure filter and a continuous ensemble of relays."""
    q = np.empty(len(t))
    switched = np.empty(len(t))
    q[0], switched[0] = p[0], 1.
    normalized = (p-low)/(high-low)
    lower_bound = np.clip(4*normalized-3, 0., 1.)
    upper_bound = np.clip(4*normalized, 0., 1.)
    for i in range(1, len(t)):
        q[i] = advance(q[i-1], p[i-1], p[i], t[i]-t[i-1], tau)
        switched[i] = min(upper_bound[i], max(lower_bound[i], switched[i-1]))
    return q-p, switched


def nominal(wet, step=1, dwell=10.):
    high, low = (240., 3.7) if wet else (250., 3.4)
    levels = np.unique(np.r_[low, high, LEVELS, np.arange(np.ceil(low), high, step)])
    ramps = [levels[::-1], levels[1:], levels[-2::-1]]
    t, p, labels = [0.], [high], [0]
    for i, ramp in enumerate(ramps):
        if i == 1 and dwell > 0:
            t.append(t[-1]+dwell)
            p.append(low)
            labels.append(0)
        for v in (ramp[1:] if i == 0 else ramp):
            t.append(t[-1]+abs(v-p[-1])/25.)
            p.append(v)
            labels.append(i)
    labels = np.array(labels)
    return np.array(t), np.array(p), labels == 1, labels == 2, low, high


def span_gap(p, u, up, down):
    d = sample(p,u,down,LEVELS)
    l = sample(p,u,up,LEVELS)
    return d[-1]-d[0], np.median(d-l)


def elastic_and_stroke(span, width, fraction, p, up, down, filtered):
    offset_span, offset_gap = span_gap(p,filtered,up,down)
    compliance = (span-60*FRAME)/(60+fraction*offset_span)
    stroke = width-fraction*compliance*offset_gap
    return compliance, stroke


def donor(a, wet, span, width, trim):
    t,p,up,down,summary,x = record(a,wet)
    low = summary['total_lower_MPa']-(10 if wet else 0)
    high = summary['total_upper_MPa']-(10 if wet else 0)
    ix = (x >= (678 if wet else 663)+trim) & (x <= (741 if wet else 699)-trim)
    ymin,ymax,scale = (856,898,800/404.5) if wet else (244,276,800/402)
    observed=[]
    for col in x[ix]:
        ys=np.flatnonzero(a[ymin:ymax,col].max(axis=1)<95)
        assert len(ys)
        observed.append(-np.median(ys)*scale)
    obs=np.array(observed)
    def solve(z):
        tau, fraction=z
        filtered, relays=states(t,p,low,high,tau)
        c, stroke=elastic_and_stroke(span,width,fraction,p,up,down,filtered)
        pred=(FRAME+c)*p+fraction*c*filtered+stroke*relays
        return c,stroke,pred
    def residual(z):
        residuals=solve(z)[2][ix]-obs
        return residuals-residuals.mean()
    # Separated starts check for a distinct low-hold optimum.
    fits=[least_squares(residual,[start,.45],bounds=([.05,0],[30.,1.]))
          for start in (.4,2.,10.)]
    best=min(fits,key=lambda k:k.cost)
    assert best.success
    tau,fraction=best.x
    c,stroke,pred=solve(best.x)
    assert min(c,stroke)>0
    # A separate flank-width check beyond the central calibration band, only
    # where both time-aligned black displacement and stress traces are readable.
    raw_up,raw_down=[time_limb(a,wet,loading,95) for loading in (True, False)]
    check={}
    for lo,hi in [(45,75),(145,175)]:
        grid=np.arange(lo,hi+1.,2)
        grid=grid[(grid>=max(raw_up[0].min(),raw_down[0].min()))&
                  (grid<=min(raw_up[0].max(),raw_down[0].max()))]
        if len(grid)>2:
            actual=np.interp(grid,*raw_down)-np.interp(grid,*raw_up)
            modeled=sample(p,pred,down,grid)-sample(p,pred,up,grid)
            check[str(lo)]=dict(points=len(grid),observed_um=np.median(actual),
                                predicted_um=np.median(modeled),mae_um=np.mean(abs(modeled-actual)))
    return dict(tau_min=tau,delayed_fraction=fraction,compliance_um_MPa=c,
                stroke_um=stroke,hold_rmse_um=np.sqrt(np.mean(residual(best.x)**2)),
                starts_cost_range=[min(k.cost for k in fits),max(k.cost for k in fits)],
                flank_widths=check)


def transfer(inp, dry9, wet9, dry_span9):
    dry9_c=dry9['compliance_um_MPa']
    wet9_c=wet9['compliance_um_MPa']
    donor_gain=H9*1e12*(1/wet9_c-1/dry9_c)
    length_ratio=(wet9['stroke_um']/wet9_c)/(dry9['stroke_um']/dry9_c)
    dry_t,dry_p,up,down,low,high=nominal(False)
    filtered,_=states(dry_t,dry_p,low,high,dry9['tau_min'])
    out={}
    # These mineral-only wet spans are archived equilibrium MOOSE outputs:
    # OL-6: donor_history.json, OL-11: ol11_history.json zero-gain case.
    def mineral_gain(h,raw_dry,raw_wet):
        return h*60e12*(1/(raw_wet-60*FRAME)-1/(raw_dry-60*FRAME))
    correction9=mineral_gain(H9,dry_span9,84.205371778129)
    for name,h,dryspan,raw_wet,baseline in [
            ('OL6',.005883,94.43,94.00951647805101,83.01363982342),
            ('OL11',.0049,87.0113493064,86.661913862535,78.67176783692)]:
        c,stroke=elastic_and_stroke(dryspan,inp[name]['width_um'],dry9['delayed_fraction'],
                                   dry_p,up,down,filtered)
        e=h*1e12/c+donor_gain+mineral_gain(h,dryspan,raw_wet)-correction9
        wet_c=h*1e12/e
        assert min(e,c,stroke)>0
        out[name]=dict(height_m=h,dry_span_um=dryspan,baseline_wet_span_um=baseline,
                       base_scale=e/(h*60e12/(baseline-60*FRAME)),
                       wet_compliance_um_MPa=wet_c,delay_um_MPa=wet9['delayed_fraction']*wet_c,
                       tau_min=wet9['tau_min'],stroke_um=stroke*length_ratio*wet_c/c,
                       dry_stroke_um=stroke)
    return out


if __name__=='__main__':
    a=np.asarray(native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'))
    inp,cal=[json.loads(Path(f).read_text()) for f in sys.argv[2:4]]
    checks={}
    for trim in (0,2,4):
        dry=donor(a,False,cal['dry_II_um'],inp['OL9']['dry'],trim)
        wet=donor(a,True,cal['wet_VIII_um'],inp['OL9']['wet'],trim)
        checks[str(trim)]=dict(dry= dry,wet=wet,
                              transfer=transfer(inp,dry,wet,cal['dry_II_um']))
    Path('contact_memory_calibration.json').write_text(json.dumps(checks,indent=2)+'\n')
