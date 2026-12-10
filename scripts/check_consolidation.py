"""Single-drainage reference for a nonreacting column. SI units throughout."""
import argparse
import csv
import json
import math
from pathlib import Path

# Synthetic one-mineral state, Draft 4 Appendix A, equations 8–11 and 13–17.
H, load = 0.1, 1.0e4
fraction, grain_bulk, branch_bulk, grain_shear = 0.75, 60e9, 6e9, 4e9
water_bulk, permeability, viscosity = 2e9, 1e-16, 1e-3
constrained = branch_bulk + 4 * fraction * grain_shear / 3
biot = 1 - branch_bulk / grain_bulk
storage = (1 - fraction) / water_bulk + (fraction - branch_bulk / grain_bulk) / grain_bulk
capacity = storage + biot**2 / constrained
initial_pressure = biot * load / (constrained * capacity)
time_scale = H**2 * viscosity * capacity / permeability


def ratios(time_factor, terms):
    """Mid-depth, sealed-end and depth-mean pressure divided by initial pressure."""
    if time_factor == 0:
        return (1.0, 1.0, 1.0)  # Immediately before opening the drainage boundary
    mid, bottom, mean = [], [], []
    for n in range(terms):
        wave = (n + 0.5) * math.pi
        coefficient = 2 * math.exp(-wave**2 * time_factor) / wave
        mid.append(coefficient * math.sin(wave / 2))
        bottom.append(coefficient * (-1)**n)
        mean.append(coefficient / wave)
    return tuple(map(math.fsum, (mid, bottom, mean)))


def state(time_factor):
    mid, bottom, mean = ratios(time_factor, 256)
    return dict(time_factor=time_factor, drainage_s=time_factor*time_scale,
                mid_Pa=mid*initial_pressure, bottom_Pa=bottom*initial_pressure,
                mean_Pa=mean*initial_pressure,
                shortening_um=1e6*H*(load-biot*mean*initial_pressure)/constrained,
                expelled_m3_per_m2=H*capacity*initial_pressure*(1-mean))


def finite_volume_check():
    """Separate conservative cell-centered backward-Euler discretization."""
    import numpy as np
    from scipy.linalg import solve_banded
    checks = []
    for cells, dt in [(40, 0.001), (80, 0.00025), (160, 0.0000625)]:
        r = dt * cells**2
        matrix = np.zeros((3, cells))
        matrix[0, 1:] = matrix[2, :-1] = -r
        matrix[1] = 1 + 2*r
        matrix[1, 0], matrix[1, -1] = 1+3*r, 1+r
        p = np.ones(cells)
        out = 0.0
        max_error = mass_error = 0.0
        for target in (0.05, 0.2, 1, 3):
            start = {0.05: 0, 0.2: 0.05, 1: 0.2, 3: 1}[target]
            for _ in range(round((target-start)/dt)):
                p = solve_banded((1, 1), matrix, p)
                out += 2*cells*p[0]*dt
            numerical = (p[cells//2-1:cells//2+1].mean(), p[-1], p.mean())
            max_error = max(max_error, *(abs(a-b) for a,b in zip(numerical, ratios(target, 256))))
            mass_error = max(mass_error, abs(1-p.mean()-out))
        checks.append(dict(cells=cells, dimensionless_dt=dt,
                           max_pressure_or_settlement_fraction_error=max_error,
                           normalized_mass_defect=mass_error))
    errors = [x['max_pressure_or_settlement_fraction_error'] for x in checks]
    if not (errors[2] < errors[1] < errors[0] and errors[2] < 0.001
            and max(x['normalized_mass_defect'] for x in checks) < 1e-8):
        raise ArithmeticError(checks)
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    times = sorted({0, 0.05, 0.2, 1, 3, *(10**(-3+i/80) for i in range(321))})
    rows = [state(t) for t in times]
    endpoints = (initial_pressure, rows[0]['shortening_um'], H*load/constrained*1e6)
    for value, expected in zip(endpoints, (4150.65334, 0.06264412, 0.1)):
        if not math.isclose(value, expected, rel_tol=1e-7):
            raise ArithmeticError((value, expected))
    cutoff = max(abs(a-b) for t in times for a,b in zip(ratios(t,128), ratios(t,256)))
    if cutoff >= 1e-8:
        raise ArithmeticError(cutoff)
    checks = finite_volume_check()
    with (args.output/'reference.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    results = dict(application_base='8ebdcc8ed1287898a06b92e7ea896de2072e8d55',
                   calculation='Analytical and independent finite-volume reference',
                   initial_pressure_Pa=endpoints[0], initial_shortening_um=endpoints[1],
                   drained_shortening_um=endpoints[2], time_scale_s=time_scale,
                   max_series_cutoff_difference=cutoff, finite_volume=checks)
    report = json.dumps(results, indent=2)
    (args.output/'reference-checks.json').write_text(report+'\n')
    print(report)


if __name__ == '__main__':
    main()
