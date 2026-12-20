"""Liu carbonating flow with finite contact settlement. Run after
liu_load_bearing_product.py, using the same app and column arguments."""
import csv
import json
import math
import re
import subprocess
from pathlib import Path

from contact_transfer import AREA, fit
from liu_fixed_state_diagnosis import HOST, MG, stretch
from liu_load_bearing_product import APP, function_schedule
from ol11_flow import FO, MAG

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data/liu-contact-transfer'
FRAME = 1.04  # um/MPa in the reported external unloading curves
DRY11 = 87.0113493064
HEIGHT = .004900


def load_json(path):
    return json.loads(path.read_text())


def rows(path):
    with open(path) as f:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]


def fraction(time, tau):
    return -math.expm1(-max(0., time) / tau)


def elastic_um(height, porosity, initial_g, carbonate_g, dry_um, effective_MPa, dp_end, frame):
    # Equilibrium reduction of the same 1D compressible, two-mineral column.
    # Reference masses per initial volume. Carbonate has zero initial volume.
    rho = initial_g * .001 / (AREA * height * (1 - porosity))
    factor = fit(dry_um, (height, porosity, 0., rho, 0.), frame)
    mag_density = carbonate_g * .001 / (AREA * height)
    reacted = {'matrix': 1-porosity-mag_density*FO/(2*MAG*rho), 'mag': mag_density/3000}
    phases = {'matrix': (rho, *HOST), 'mag': (3000, *MG)}
    def displacement(fractions, gradient):
        return sum(w * stretch((fractions, phases), factor, (10+effective_MPa)*1e6,
                               10e6+x*math.sqrt(3/5)*gradient/2)
                   for x, w in [(-1, 5/18), (0, 4/9), (1, 5/18)])
    return height*1e6*(displacement({'matrix': 1-porosity}, 4e4) -
                       displacement(reacted, dp_end))


def calibrate(tau, frame, span5):
    elastic = elastic_um(.004928, .268, 3.502, 3.673*.1244, span5, 15, 1e6, frame)
    # OL-5 flow ends near 90 h in Figure 4. Its Table 2 increment is 0.15%.
    measured = 4928*.0015
    max5 = (measured - elastic) / fraction(90., tau)
    amplitude_11 = max5*(DRY11-60*frame)/(span5-60*frame)
    return elastic, max5, amplitude_11


def main():
    clock = load_json(DATA/'ol8_clock.json')
    dry5 = load_json(ROOT/'data/ol11-flow/ol5_dry.json')
    tau = clock['nominal']['tau_h']
    span5 = dry5['nominal']['span_um']
    elastic5, max5, max11 = calibrate(tau, FRAME, span5)
    old = rows('reactive_active.csv')
    times = [r['time'] for r in old if r['time'] <= 218]
    block = function_schedule('contact_position', times,
                              [-max11*1e-6*fraction(t, tau) for t in times])
    deck, n = re.subn(r'  \[contact_position\]\n.*?\n  \[\]', block,
                      Path('reactive_active.i').read_text(), count=1, flags=re.S)
    assert n == 1
    name = 'finite_contact'
    Path(name+'.i').write_text(deck)
    with open(name+'.log', 'w') as log:
        proc = subprocess.run([APP, '-i', name+'.i', 'Outputs/file_base='+name],
                              stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(Path(name+'.log').read_text()[-5000:], flush=True)
        proc.check_returncode()
    new = rows(name+'.csv')
    assert len(old) == len(new)
    for a, b in zip(old, new):
        assert abs(a['time']-b['time']) < 1e-9
        assert abs((a['top_u']-a['bottom_u'])-(b['top_u']-b['bottom_u'])) < 1e-10
        for key, tol in [('pressure_check', .2), ('force', 10), ('mag_mean', 1e-4), ('outlet', .1)]:
            assert abs(a[key]-b[key]) < tol, (key, a, b)
        expected_bottom = -max11*1e-6*fraction(min(218., b['time']), tau)
        assert abs(b['bottom_u']-expected_bottom) < 1e-10
    r = {x['time']: x for x in new}
    top = (r[0.]['top_u']-r[218.]['top_u'])*1e6
    bottom = (r[0.]['bottom_u']-r[218.]['bottom_u'])*1e6
    span = (r[226.]['top_u']-r[225.]['top_u'])*1e6+60*FRAME
    k = -r[218.]['outlet']*3.1e-17*HEIGHT/5.6e5
    checks = {}
    span7 = load_json(DATA/'ol7_dry.json')['nominal']['span_um']
    for label, h, por, m0, carb, dry, stress, dp, duration in [
            ('OL6', .005883, .261, 4.225, 4.368*.0919, 94.43, 15., 1e6, 166.),
            ('OL7', .004910, .257, 3.545, 3.691*.1357, span7, 1., 1.03e6, 67.)]:
        elastic = elastic_um(h, por, m0, carb, dry, stress, dp, FRAME)
        contact = max5*(dry-60*FRAME)/(span5-60*FRAME)*stress/15*fraction(duration, tau)
        checks[label] = dict(continuum_um=elastic, contact_um=contact, shortening_um=elastic+contact)
    # Quadrature and field result should agree without apparatus or support travel.
    mass = r[218.]['mag_mean']*AREA*HEIGHT*1e3
    direct = elastic_um(HEIGHT, .252, 3.559, mass, DRY11, 15, 5.6e5, FRAME)
    assert abs(direct-(top-bottom)) < .002
    sensitivity = []
    for frame in (.94, FRAME, 1.14):
        for t in clock['sensitivity_tau_h']:
            for d in (dry5['min_span_um'], dry5['max_span_um']):
                _, _, amp = calibrate(t, frame, d)
                el = elastic_um(HEIGHT, .252, 3.559, mass, DRY11, 15, 5.6e5, frame)
                sensitivity.append(amp*fraction(218., t)+el)
    result = dict(tau_h=tau, OL5_elastic_um=elastic5, OL5_contact_capacity_um=max5,
                  shortening_um=top, contact_um=bottom, continuum_um=top-bottom,
                  alternate_input_shortening_range_um=[min(sensitivity), max(sensitivity)],
                  carbonate_g=mass, final_k_m2=k, wet_unloading_span_um=span,
                  wet_minus_dry_um=span-DRY11, conditional_holdouts=checks)
    Path('finite_contact.json').write_text(json.dumps(result, indent=2)+'\n')
    print('FINITE CONTACT', json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
