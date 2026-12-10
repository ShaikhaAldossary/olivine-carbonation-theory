"""Recover the constrained modulus and Biot coefficient from independent load paths."""
import csv
import json
import math
import sys
from pathlib import Path

HEIGHT = 0.1
AREA = 1.
REFERENCE_SOLID_FRACTION = .75
SOLID_DENSITY = 3300.
ALLOCATED_BULK, GRAIN_BULK, PHASE_SHEAR = 6e9, 60e9, 4e9
GAINS = {'unreacted': 0., 'pulse': .001, 'sensitivity': 33.}


def recover(path, gain):
    with path.open() as stream:
        rows = [{k: float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
    if any(not math.isfinite(v) for r in rows for v in r.values()):
        raise ValueError('Nonfinite solver history')
    at = {r['time']: r for r in rows}
    fraction = REFERENCE_SOLID_FRACTION + gain / SOLID_DENSITY
    phase_bulk = ALLOCATED_BULK / REFERENCE_SOLID_FRACTION
    exact_D = fraction*(phase_bulk + 4*PHASE_SHEAR/3)
    exact_B = 1 - fraction*phase_bulk/GRAIN_BULK
    measured = []
    for size, plus, minus, pp, pm in [(100000.,6,7,11,12),(50000.,8,9,13,14)]:
        strain_span = (at[plus]['top_u_m']-at[minus]['top_u_m'])/HEIGHT
        D = 2*size/strain_span
        pressure_strain = (at[pp]['top_u_m']-at[pm]['top_u_m'])/HEIGHT
        B = D*pressure_strain/(2*size)
        measured.append(dict(increment_Pa=size, modulus_Pa=D, biot_from_displacement=B))
    target_mass = (SOLID_DENSITY*REFERENCE_SOLID_FRACTION+gain)*AREA*HEIGHT
    frozen = [r for r in rows if r['time']>=4.]
    mass_error=max(abs(r['solid_mass_kg']-target_mass) for r in frozen)
    force_error=max(abs(at[t]['bottom_reaction_N']+q*AREA)
                    for t,q in [(6,1e5),(7,-1e5),(8,5e4),(9,-5e4),(11,0),(12,0)])
    checks = dict(mass_error_kg=mass_error, force_error_N=force_error,
                  unloaded_displacement_m=max(abs(at[t]['top_u_m']) for t in [5,10,15,16]),
                  reported_biot_error=abs(at[5]['mean_biot']-exact_B),
                  modulus_relative_error=max(abs(m['modulus_Pa']/exact_D-1) for m in measured),
                  biot_absolute_error=max(abs(m['biot_from_displacement']-exact_B) for m in measured))
    limits = dict(mass_error_kg=1e-8, force_error_N=.01, unloaded_displacement_m=1e-11,
                  reported_biot_error=1e-8,modulus_relative_error=1e-5,biot_absolute_error=1e-5)
    return dict(gain_kg_m3=gain, expected_D_Pa=exact_D, expected_B=exact_B, measured=measured,
                diagnostics=checks,limits=limits,passed=all(checks[k]<=v for k,v in limits.items()))


def main(directory):
    cases = {name:recover(directory/(name+'.csv'),gain) for name,gain in GAINS.items()}
    contrasts = {}
    for name in ('pulse','sensitivity'):
        base, loaded = cases['unreacted'],cases[name]
        for label,key,refkey in [('stiffness','modulus_Pa','expected_D_Pa'),
                                 ('pressure_coupling','biot_from_displacement','expected_B')]:
            exact = loaded[refkey]-base[refkey]
            observed = [b[key]-a[key] for a,b in zip(base['measured'],loaded['measured'])]
            # Agreement of both independent perturbation sizes at signal scale.
            error = max(abs(x/exact-1) for x in observed)
            limit = .10 if name=='pulse' else .001
            contrasts[name+'_'+label] = dict(expected=exact,observed=observed,
                                              relative_error=error,limit=limit,resolved=error<=limit)
    passed=all(c['passed'] for c in cases.values()) and all(c['resolved'] for c in contrasts.values())
    result=dict(cases=cases,contrasts=contrasts,passed=passed)
    (directory/'stiffness-checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
    return passed


if __name__=='__main__':
    raise SystemExit(0 if main(Path(sys.argv[1])) else 1)
