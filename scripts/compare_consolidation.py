"""Evaluate one actual MOOSE consolidation CSV against the analytical checkpoints."""
import argparse
import csv
import json
import math
from pathlib import Path

from check_consolidation import H, capacity, initial_pressure, load, state, time_scale


def evaluate(rows):
    required = ('time', 'bottom_Pa', 'mid_Pa', 'top_u_m', 'solid_mass_kg', 'water_mass_kg',
                'top_water_residual_kg_s', 'bottom_reaction_N')
    rows = [{k: float(r[k]) for k in required} for r in rows]
    if not rows or any(not math.isfinite(x) for r in rows for x in r.values()):
        raise ValueError('Missing or nonfinite solver output')
    if any(b['time'] <= a['time'] for a, b in zip(rows, rows[1:])):
        raise ValueError('Nonmonotone solver times')
    sealed = min(rows, key=lambda r: abs(r['time']))
    if abs(sealed['time']) > 1e-8:
        raise ValueError('Missing sealed load at t=0')
    expellable = 1000 * H * capacity * initial_pressure  # kg per unit reference area
    drained_increment_um = state(100)['shortening_um']-state(0)['shortening_um']
    norms = dict(pressure=0., shortening=0., outflow=0., mass_balance=0., force=0., solid_mass=0.)
    cumulative = 0.
    prior = sealed
    for row in rows:
        if row['time'] < sealed['time']:
            continue
        cumulative -= (row['time']-prior['time'])*row['top_water_residual_kg_s']
        stored_loss = sealed['water_mass_kg']-row['water_mass_kg']
        norms['mass_balance'] = max(norms['mass_balance'], abs(stored_loss-cumulative)/expellable)
        norms['solid_mass'] = max(norms['solid_mass'],
                                  abs(sealed['solid_mass_kg']-row['solid_mass_kg'])/expellable)
        norms['force'] = max(norms['force'], abs(row['bottom_reaction_N']/load-1))
        prior = row
    for T in (0., 0.05, 0.2, 1., 3.):
        ref = state(T)
        row = min(rows, key=lambda r: abs(r['time']-ref['drainage_s']))
        if abs(row['time']-ref['drainage_s']) > 1e-6:
            raise ValueError(f'Missing checkpoint T={T}')
        for key in ('mid_Pa', 'bottom_Pa'):
            norms['pressure'] = max(norms['pressure'], abs(row[key]-ref[key])/initial_pressure)
        norms['shortening'] = max(norms['shortening'],
                                  abs(-1e6*row['top_u_m']-ref['shortening_um'])/drained_increment_um)
        loss = sealed['water_mass_kg']-row['water_mass_kg']
        norms['outflow'] = max(norms['outflow'], abs(loss-1000*ref['expelled_m3_per_m2'])/expellable)
    limits = dict(pressure=.01, shortening=.01, outflow=.01, mass_balance=.001,
                  force=.001, solid_mass=.001)
    return dict(normalized_max_errors=norms, limits=limits,
                passed=all(norms[k] <= limit for k,limit in limits.items()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solver_csv', type=Path)
    args = parser.parse_args()
    with args.solver_csv.open() as stream:
        result = evaluate(csv.DictReader(stream))
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result['passed'] else 1)
