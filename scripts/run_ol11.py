"""Compare Liu et al. (2024), Figure 3d, on a common effective-stress interval.

One homogeneous elastic solid represents the aggregate. Net dry mass change
(Table 1) conditions the post-reaction state. No phase-specific inference.
"""
import csv
import json
import math
import subprocess
import sys
from pathlib import Path

APP, INPUT = sys.argv[1:3]
HEIGHT = 0.004900
AREA = math.pi * 0.0193**2 / 4
GAIN = (3.742 - 3.559) * 0.001 / (AREA * HEIGHT)
FRAME = 1.04  # assumed linear micrometres/MPa, 260 micrometres / 250 MPa
SPAN = 60
PRE = 1.4501891551071897 * SPAN


def simulate(name, scale, gain, pore):
    # Time is a continuation parameter. Reach the 250 MPa total peak,
    # then sample unloading at 140 and 80 MPa effective axial stress.
    total = [0, 0, 250e6, 140e6 + pore, 80e6 + pore]
    args = {
        'Mesh/xmax': HEIGHT,
        'Postprocessors/top_u_m/point': f'{HEIGHT} 0 0',
        'Postprocessors/top_water_residual_kg_s/point': f'{HEIGHT} 0 0',
        'Postprocessors/mid_Pa/point': f'{HEIGHT/2} 0 0',
        'Variables/phi/initial_condition': 0.748,
        'Materials/mineral/reference_fractions': 0.748,
        'Materials/mineral/reference_densities': 3320,
        'Materials/mineral/allocated_bulk_moduli': 6e9 * scale,
        'Materials/mineral/shear_moduli': 4e9 * scale,
        'Functions/extent/symbol_values': gain / 0.001,
        'Functions/traction_probe/x': '0 4 6 7 8',
        'Functions/traction_probe/y': ' '.join(str(-v) for v in total),
        'Functions/pressure_probe/x': '0 4 6 8',
        'Functions/pressure_probe/y': f'0 0 {pore} {pore}',
        'Executioner/start_time': -0.25, 'Executioner/end_time': 8,
        'Executioner/dt': 0.25, 'Outputs/file_base': name,
        'Executioner/nl_abs_tol': 1e-5,
    }
    with open(name + '.log', 'w') as out:
        subprocess.run([APP, '-i', INPUT, *(f'{k}={v}' for k,v in args.items())],
                       stdout=out, stderr=subprocess.STDOUT, check=True)
    with open(name+'.csv') as stream:
        rows = {float(r['time']): r for r in csv.DictReader(stream)}
    for t, stress in [(7, total[3]), (8, total[4])]:
        row = rows[t]
        assert abs(float(row['bottom_reaction_N']) - stress) < 10  # unit area
        assert abs(float(row['mid_Pa']) - pore) < 1
        assert abs(float(row['solid_mass_kg'])/HEIGHT - (.748*3320 + gain)) < 1e-4
    sample = (float(rows[8]['top_u_m']) - float(rows[7]['top_u_m'])) * 1e6
    return sample + FRAME * SPAN


# Fit a single common elastic scale using only Step II.
s0, s1 = 1.0, 1.25
d0 = simulate('fit0', s0, 0, 0)
for i in range(1, 12):
    d1 = simulate('fit'+str(i), s1, 0, 0)
    if abs(d1 - PRE) < 0.005:
        break
    s0, s1, d0 = s1, s1 - (d1-PRE)*(s1-s0)/(d1-d0), d1
else:
    raise RuntimeError('Step II fit failed')
control = simulate('pressure_only', s1, 0, 1e7)
prediction = simulate('mass_conditioned', s1, GAIN, 1e7)
observed = 1.3040798718106745 * SPAN
result = dict(pre_observed_um=PRE, pre_model_um=d1, elastic_scale=s1,
              gain_kg_per_m3=GAIN, pressure_only_um=control,
              post_model_um=prediction, post_observed_um=observed,
              error_um=prediction-observed, relative_error_pct=100*(prediction/observed-1))
Path('comparison.json').write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2), flush=True)
