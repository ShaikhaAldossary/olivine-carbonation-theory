"""Run the OL-9-calibrated contact history in confined MOOSE columns.
Pass the project app and reacted_stiffness.i, running in the evidence folder.
Use --donors for OL-9 and OL-6, then --reactive after liu_finite_contact.py."""
import json
import math
from pathlib import Path
import re
import subprocess
import sys

from contact_transfer import AREA, fit
from liu_finite_contact import DRY11, FRAME, HEIGHT, ROOT, rows
from liu_load_bearing_product import APP, add, block, function_schedule, replace_once
from ol11_flow import FO, MAG
from run_ol11_minerals import PHASES, run

P = 10e6
H9 = .004957
CAL = json.loads((ROOT/'data/liu-hold-history/ol9_history_calibration.json').read_text())


def modulus(frame=FRAME, wet_key='wet_VIII_um'):
    """Inverse specimen compliance difference with H9 in metres and spans in µm."""
    wet = CAL[wet_key]-60*frame
    dry = CAL['dry_II_um']-60*frame
    assert 0 < wet < dry
    return 60e6*H9*1e6*(1/wet-1/dry)


def progress(s):
    tau = CAL['hold']['tau_h']
    return math.log1p(min(1., max(0., s))/tau)/math.log1p(1/tau)


def run_deck(name, deck, args=()):
    Path(name+'.i').write_text(deck)
    with open(name+'.log', 'w') as stream:
        result = subprocess.run([APP, '-i', name+'.i', 'Outputs/file_base='+name, *args],
                                stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        print(Path(name+'.log').read_text()[-6000:], flush=True)
        result.check_returncode()
    return {r['time']:r for r in rows(name+'.csv')}


def replace_function(deck, name, times, values):
    pattern = r'  \['+name+r'\]\n.*?\n  \[\]'
    output, n = re.subn(pattern, function_schedule(name, times, values), deck, count=1, flags=re.S)
    assert n == 1
    return output


def contact(deck, lock, gain, times, origin):
    deck = add(deck, 'Functions', function_schedule('hold_progress', times,
                                                    [progress(t-origin) for t in times]))
    deck = add(deck, 'Materials',
               block('contact_progress', type='ADGenericFunctionMaterial',
                     prop_names='history', prop_values='hold_progress'),
               block('axial_contact', type='ADConfinedContactHistory', base_piola='P',
                     deformation_gradient='solid_reference_F', progress='history', modulus=gain,
                     lock_stretch=lock, output_piola='P_history'))
    begin = deck.index('  [momentum]')
    return deck[:begin]+replace_once(deck[begin:], "stress = 'P'", "stress = 'P_history'")


def hold_length(h):
    return CAL['hold']['full_hold_amplitude_um']*1e-6*h/H9


def donor_case(name, h, por, m0, dry, carbonate_g):
    rho = m0*.001/(AREA*h*(1-por))
    c = fit(dry, (h, por, 0., rho, 0.), FRAME)
    PHASES['matrix'] = (rho, 128.2e9, 80.5e9)
    remaining = m0-carbonate_g*FO/(2*MAG)
    weights = {'matrix':remaining/(remaining+carbonate_g)}
    if carbonate_g:
        weights['magnesite'] = carbonate_g/(remaining+carbonate_g)
    solid = .001*(remaining/rho+carbonate_g/3000)/(AREA*h)
    anchor = name+'_anchor'
    zero = run(anchor, c, 1-solid, h, P, weights)
    original = {r['time']:r for r in rows(anchor+'.csv')}
    ulock = original[6]['top_u']
    deck = Path(anchor+'.i').read_text()
    deck = replace_function(deck, 'load_func', [0,4,6,7,8,9,10,11,12],
                            [0,0,-250e6,-250e6,-13.7e6,-250e6,-150e6,-90e6,-13.7e6])
    times = [6+i/32 for i in range(33)]
    deck = contact(deck, 1+ulock/h, modulus(), times, 6)
    deck = add(deck, 'Functions', function_schedule('series_hold', times,
                                  [-hold_length(h)*progress(t-6) for t in times]))
    deck = replace_once(deck, block('fixed', type='DirichletBC', boundary='left', variable='u', value=0),
                         block('fixed', type='FunctionDirichletBC', boundary='left', variable='u',
                               function='series_hold'))
    r = run_deck(name, deck, ['Executioner/start_time=-0.25','Executioner/end_time=12',
                              'Executioner/dt=0.03125','Executioner/nl_abs_tol=1e-5'])
    for t, tau in [(6,250),(7,250),(8,13.7),(9,250),(10,150),(11,90)]:
        assert abs(r[t]['force']-tau*1e6)<12 and abs(r[t]['pressure_check']-P)<1
    assert abs(r[6]['top_u']-r[7]['top_u']-hold_length(h)) < 2e-9
    return dict(dry_span_um=dry, no_history_wet_span_um=zero,
                wet_span_um=60*FRAME+1e6*(r[11]['top_u']-r[10]['top_u']),
                hold_travel_um=(r[6]['top_u']-r[7]['top_u'])*1e6)


def donors():
    out = {'OL9':donor_case('OL9', H9, .272, 3.507, CAL['dry_II_um'], 0)}
    out['OL6'] = donor_case('OL6', .005883, .261, 4.225, 94.43, 4.368*.0919)
    for key, observed in [('OL9',CAL['wet_VIII_um']), ('OL6',84.91)]:
        out[key]['observed_wet_span_um'] = observed
    Path('donor_history.json').write_text(json.dumps(out, indent=2)+'\n')
    print('DONOR AND HOLDOUT', json.dumps(out), flush=True)


def target(n, gain, name):
    original = {r['time']:r for r in rows('finite_contact.csv')}
    deck = Path('finite_contact.i').read_text()
    o = original[221.]
    lock = 1+(o['top_u']-o['bottom_u'])/HEIGHT
    hold_times = [221+j/n for j in range(n+1)]
    deck = contact(deck, lock, gain, hold_times, 221)
    times = sorted(set(original)|set(hold_times))
    motion = [original[t]['bottom_u'] if t<221 else
              o['bottom_u']-hold_length(HEIGHT)*progress(t-221) for t in times]
    deck = replace_function(deck, 'contact_position', times, motion)
    down = [222+(250-s)/(250-13.7) for s in (150,90)]
    sequence = sorted(set(times+down))
    deck, matches = re.subn(r"time_sequence = '[^']+'",
                            "time_sequence = '"+" ".join(map(str,sequence))+"'",deck)
    assert matches == 1
    r = run_deck(name, deck)
    for t in original:
        if t<=221:
            assert abs(r[t]['top_u']-original[t]['top_u'])<2e-10
            assert abs(r[t]['outlet']-original[t]['outlet'])<.2
        if t>=219:
            assert abs(r[t]['mag_mean']-o['mag_mean'])<1e-6
            assert abs(r[t]['mass_matrix']-o['mass_matrix'])<1e-7
            assert abs(r[t]['pressure_check']-P)<1
    for t in hold_times:
        assert abs(r[t]['force']-250e6)<12
        assert abs(r[t]['top_u']-o['top_u']+hold_length(HEIGHT)*progress(t-221))<2e-10
    for t,s in [(225,150),(226,90)]:
        assert abs(r[t]['force']-s*1e6)<12
    first = [r[min(r,key=lambda z:abs(z-t))] for t in down]
    assert all(abs(x['force']-s*1e6)<12 for x,s in zip(first,(150,90)))
    return dict(added_modulus_GPa=gain/1e9, lock_stretch=lock,
                hold_travel_um=(r[221]['top_u']-r[222]['top_u'])*1e6,
                first_wet_span_um=60*FRAME+1e6*(first[1]['top_u']-first[0]['top_u']),
                wet_span_um=60*FRAME+1e6*(r[226]['top_u']-r[225]['top_u']),
                reactive_shortening_um=1e6*(r[0]['top_u']-r[218]['top_u']),
                final_permeability_m2=-r[218]['outlet']*3.1e-17*HEIGHT/5.6e5,
                final_carbonate_g=r[218]['mag_mean']*AREA*HEIGHT*1000)


def reactive():
    out = {name:target(n, gain, name) for name,n,gain in
           [('zero',8,0.), ('first_unload_gain',8,modulus(wet_key='wet_VII_um')),
            ('coarse',8,modulus()), ('refined',32,modulus())]}
    assert abs(out['refined']['wet_span_um']-out['coarse']['wet_span_um'])<.002
    assert abs(out['zero']['wet_span_um']-86.661913862535)<.002
    Path('ol11_history.json').write_text(json.dumps(out, indent=2)+'\n')
    print('OL11 HISTORY', json.dumps(out), flush=True)


if __name__=='__main__':
    if sys.argv[3]=='--donors':
        donors()
    elif sys.argv[3]=='--reactive':
        reactive()
    else:
        raise ValueError('Expected --donors or --reactive')
