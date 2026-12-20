"""Score untouched OL-11 endpoints and visible Figure 4 columns after solving."""
import bisect
import csv
import json
import math
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))


def interp(x, y, t):
    i = bisect.bisect_right(x, t)
    if i == 0 or i == len(x):
        return y[0] if i == 0 else y[-1]
    weight = (t-x[i-1])/(x[i]-x[i-1])
    return y[i-1]*(1-weight)+y[i]*weight


def score():
    observations = read(ROOT/'docs/ol11-flow/figure4_scoring.csv')
    results = {}
    for name in ('reactive_active', 'finite_contact'):
        flow = [r for r in read(name+'.csv') if 0 <= float(r['time']) <= 218]
        t = [float(r['time']) for r in flow]
        u = [float(r['top_u']) for r in flow]
        strain = [.02 + 100*(u[0]-v)/.0049 for v in u]
        log_k = [math.log10(-float(r['outlet'])*3.1e-17*.0049/(4e4+5.2e5*h/218))
                 for r, h in zip(flow, t)]
        trace = {}
        for label, model in [('cumulative_strain_pct', strain), ('k', log_k)]:
            errors = []
            for r in observations:
                if r['quantity'] != label:
                    continue
                h, obs = float(r['time_h']), float(r['observed'])
                value = math.log10(obs) if label == 'k' else obs
                errors.append((h, interp(t, model, h)-value))
            trace[label] = dict(columns=len(errors), mae=mean(abs(e) for _, e in errors),
                                early_0_20h_mae=mean(abs(e) for h, e in errors if h <= 20),
                                late_after_20h_mae=mean(abs(e) for h, e in errors if h > 20))
        results[name] = trace
    out = json.loads(Path('finite_contact.json').read_text())
    endpoints = {}
    for metric, observed in [('shortening_um', 7.35), ('wet_unloading_span_um', 78.2447923086),
                             ('wet_minus_dry_um', 78.2447923086-87.0113493064),
                             ('carbonate_g', 3.742*.1427), ('final_k_m2', 2e-20)]:
        calculated = out[metric]
        endpoints[metric] = dict(predicted=calculated, observed=observed,
                                 absolute_relative_error_pct=100*abs((calculated-observed)/observed))
    checks = {}
    for name, measured in [('OL6', 5883*.0029), ('OL7', 0.)]:
        model = out['conditional_holdouts'][name]['shortening_um']
        checks[name] = dict(predicted_um=model, observed_um=measured, difference_um=model-measured)
    score = dict(endpoints=endpoints, traces=results, conditional_holdouts=checks,
                 simple_OL5_strain_transfer_um=4900*.0015)
    Path('contact_scores.json').write_text(json.dumps(score, indent=2)+'\n')
    print('TRANSFER SCORES', json.dumps(score), flush=True)


if __name__ == '__main__':
    score()
