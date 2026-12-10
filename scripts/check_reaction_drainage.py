"""Phase-mass pulse in the linear limit of the confined-column equations."""
import argparse
import csv
import json
import math
from pathlib import Path

from check_consolidation import H, biot, capacity, constrained, fraction, storage, time_scale, water_bulk

GRAIN, FLUID = 3300., 1000.
DURATION = 4.
GAIN = 0.001  # kg of solid per reference m3 at the end of the full pulse
TIMES = (1., 2., 4., 8., 16., 32.)
P_SCALE = GAIN * (1/FLUID - 1/GRAIN) / capacity
U_SCALE = H * biot * P_SCALE / constrained
M_SCALE = H * GAIN


def theory(t, sealed, amplitude, modes=512):
    elapsed = min(t, DURATION)
    mass = GAIN * amplitude * elapsed/DURATION
    if sealed:
        mid = bottom = mean = -P_SCALE * amplitude * elapsed/DURATION
    else:
        mid, bottom, mean = 0., 0., 0.
        for n in range(modes):
            w = (n+.5)*math.pi
            decay = w*w/time_scale
            weight = (-2*P_SCALE*amplitude/(w*DURATION) * math.exp(-decay*(t-elapsed))
                      * -math.expm1(-decay*elapsed)/decay)
            mid += weight*math.sin(w/2)
            bottom += weight*(-1)**n
            mean += weight/w
    strain = biot*mean/constrained
    pore_change = H*(biot*strain + (storage-(1-fraction)/water_bulk)*mean - mass/GRAIN)
    return {'mid_Pa': mid, 'bottom_Pa': bottom, 'top_u_m': H*strain,
            'pore_change_m3': pore_change, 'solid_gain_kg': H*mass}


def check(path, sealed, amplitude):
    with path.open() as stream:
        rows = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
    if not rows or any(not math.isfinite(v) for r in rows for v in r.values()):
        raise ValueError('Missing or nonfinite solver output')
    rows = [r for r in rows if r['time'] >= -1e-9]
    if not rows or abs(rows[0]['time'])>1e-8:
        raise ValueError('Missing loaded reference state')
    first = rows[0]
    errors = dict(pressure=0., displacement=0., pore_volume=0., solid_gain=0., mixture_mass=0.)
    out = 0.
    samples = []
    for i,r in enumerate(rows):
        t = r['time']
        if i:
            dt = t-rows[i-1]['time']
            if dt <= 0:
                raise ValueError('Times must increase')
            if not sealed:
                out -= dt*r['top_water_residual_kg_s']
        solid = r['solid_mass_kg']-first['solid_mass_kg']
        fluid = r['water_mass_kg']-first['water_mass_kg']
        errors['mixture_mass'] = max(errors['mixture_mass'], abs(solid+fluid+out)/M_SCALE)
        if not any(abs(t-target)<1e-7 for target in TIMES):
            continue
        ref = theory(t,sealed,amplitude)
        pore = r['pore_volume_m3']-first['pore_volume_m3']
        for key in ('bottom_Pa','mid_Pa'):
            errors['pressure'] = max(errors['pressure'],abs(r[key]-ref[key])/P_SCALE)
        errors['displacement'] = max(errors['displacement'],abs(r['top_u_m']-ref['top_u_m'])/U_SCALE)
        errors['pore_volume'] = max(errors['pore_volume'],abs(pore-ref['pore_change_m3'])/(M_SCALE/GRAIN))
        errors['solid_gain'] = max(errors['solid_gain'],abs(solid-ref['solid_gain_kg'])/M_SCALE)
        samples.append(dict(time_s=t, bottom_Pa=r['bottom_Pa'],mid_Pa=r['mid_Pa'],
                            top_u_m=r['top_u_m'],pore_change_m3=pore,
                            solid_gain_kg=solid, net_outward_kg=out, reference=ref))
    if len(samples)!=len(TIMES):
        raise ValueError('Missing comparison times')
    limits=dict(pressure=.01,displacement=.01,pore_volume=.01,solid_gain=.001,mixture_mass=.001)
    factor = abs(amplitude) or 1.
    errors = {k:v/factor for k,v in errors.items()}
    return dict(sealed=sealed,amplitude=amplitude,samples=samples,normalized_errors=errors,
                limits=limits,passed=all(errors[k]<=limits[k] for k in errors))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv',type=Path)
    parser.add_argument('--sealed',action='store_true')
    parser.add_argument('--amplitude',type=float,default=1.)
    args=parser.parse_args()
    result=check(args.csv,args.sealed,args.amplitude)
    print(json.dumps(result,indent=2))
    raise SystemExit(0 if result['passed'] else 1)
