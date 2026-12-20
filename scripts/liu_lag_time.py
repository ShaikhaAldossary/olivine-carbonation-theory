"""Dry width to effective relaxation time under a controlled stress ramp.
Stress in MPa, time in min, motion in micrometres."""
import math
from statistics import median

RATE=25.


def advance(y, p, q, dt, tau):
    velocity=(q-p)/dt
    return q-velocity*tau+(y-p+velocity*tau)*math.exp(-dt/tau)


def width(p, high, low, tau, compliance, dwell=10):
    ramp=(high-low)/RATE
    low_end=advance(high,high,low,ramp,tau)
    start=advance(low_end,low,low,dwell,tau) if dwell else low_end
    peak=advance(start,low,high,ramp,tau)
    up=advance(start,low,p,(p-low)/RATE,tau)
    down=advance(peak,high,p,(high-p)/RATE,tau)
    return compliance*(down-up)


def estimate(dry_span, dry_width):
    comp=(dry_span-62.4)/60
    def error(tau):
        return median(width(p,250.,3.4,tau,comp) for p in range(80,141))-dry_width
    lo=.001
    for i in range(1,1501):
        hi=.001*math.exp(i*.008)
        if error(hi)>=0:
            break
        lo=hi
    else:
        raise ValueError('The observed dry width exceeds the one-time-constant model.')
    for _ in range(50):
        mid=(hi+lo)/2
        if error(mid)>0:hi=mid
        else:lo=mid
    return (hi+lo)/2
