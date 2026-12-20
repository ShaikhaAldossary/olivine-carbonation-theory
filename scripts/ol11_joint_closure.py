"""Check joint OL-11 constraints. Run from repo root; uses Python standard library.
The --source option points to docs/ol11-flow for a local reanalysis.
"""
import argparse
import bisect
import csv
import json
import math
import statistics
from pathlib import Path
from zipfile import ZipFile
from io import TextIOWrapper

AREA = math.pi * 0.0193**2 / 4
HEIGHT = 0.004900
CARBON_DIOXIDE = 44.010
MAGNESITE = 84.313
K_INITIAL = 3.1e-17
K_FINAL = 2.0e-20
# Liu, Tables 1–3: starting/final masses (g), final magnesite wt fraction.
MINERALS = {
    'OL-5': (3.502, 3.673, 0.1244), 'OL-6': (4.225, 4.368, 0.0919),
    'OL-7': (3.545, 3.691, 0.1357), 'OL-8': (3.574, 3.641, 0.0634),
    'OL-10': (3.630, 3.463, 0.), 'OL-11': (3.559, 3.742, 0.1427)
}


def mass_budget():
    # Transfer a single *effective net mass deficit* per g of magnesite.
    # This does not assign a chemical species to the exported material.
    start, end, fraction = MINERALS['OL-5']
    factor = (end-start)/(end*fraction)
    co2_ratio = CARBON_DIOXIDE / MAGNESITE
    results = {}
    for sample, (start, end, fraction) in MINERALS.items():
        mag = end*fraction
        gain = end-start
        co2 = mag*co2_ratio
        results[sample] = dict(
            magnesite_g=mag, dry_gain_g=gain, retained_CO2_as_MgCO3_g=co2,
            CO2_equivalent_minus_measured_gain_g=co2-gain,
            conditional_donor_gain_g=mag*factor,
            original_absolute_error_g=abs(co2-gain),
            donor_absolute_error_g=abs(mag*factor-gain))
    tests = [results[key] for key in ('OL-6','OL-7','OL-8','OL-11')]
    return dict(specimens=results, donor_net_gain_g_per_g_magnesite=factor,
                conditional_transfer_MAE_g=statistics.mean(r['donor_absolute_error_g'] for r in tests),
                original_MAE_g=statistics.mean(r['original_absolute_error_g'] for r in tests))


def endpoint_constraint():
    _, mf, frac = MINERALS['OL-11']
    target = mf * frac
    donor_mag = MINERALS['OL-5'][1]*MINERALS['OL-5'][2]
    donor_k0, donor_kf = 8.7e-17, 4.5e-21
    donor_h, donor_por = .004928, .268
    gamma = math.log(donor_k0/donor_kf) * donor_h*donor_por / (donor_mag*HEIGHT*.252)
    resistance = (1/donor_kf - 1/donor_k0)*donor_h/(donor_mag*HEIGHT)
    def exp_k(mass):
        return K_INITIAL*math.exp(-gamma*mass)
    def series_k(mass):
        return 1/(1/K_INITIAL+resistance*mass)
    results = {}
    for name, k, exact_mass in [
        ('exponential', exp_k, math.log(K_INITIAL/K_FINAL)/gamma),
        ('series', series_k, (1/K_FINAL-1/K_INITIAL)/resistance)
    ]:
        # On [exact_mass,target] the two underpredictions cross once:
        # one increases with mass, the other decreases. Outside the interval
        # the worse relative error cannot improve. This is a diagnostic bound.
        assert 0 < exact_mass < target and math.isclose(k(exact_mass),K_FINAL,rel_tol=1e-12)
        left, right = exact_mass, target
        for _ in range(70):
            mid = (left+right)/2
            if mid/target < k(mid)/K_FINAL:
                left = mid
            else:
                right = mid
        assert math.isclose(mid/target,k(mid)/K_FINAL,rel_tol=1e-12)
        results[name] = dict(g_required_at_observed_k=exact_mass,
                             minimum_worst_relative_error_pct=100*(1-mid/target),
                             g_at_bound=mid, k_at_assayed_mass=k(target))
    results['g_required_for_gain_without_export']=(mf-MINERALS['OL-11'][0])*MAGNESITE/CARBON_DIOXIDE
    results['equivalent_whole_disc_wt_pct_for_gain_without_export']=100*results['g_required_for_gain_without_export']/mf
    return results


def paired_history(source):
    with (source/'figure4_scoring.csv').open() as f:
        values = {'k':{},'cumulative_strain_pct':{}}
        for row in csv.DictReader(f):
            values[row['quantity']][float(row['time_h'])]=float(row['observed'])
    paired = sorted(values['k'].keys() & values['cumulative_strain_pct'].keys())
    # The original law makes log-permeability loss proportional to carbonate mass.
    # Recover the actual MOOSE shortening at the same fraction of its own log-k loss.
    with ZipFile(source/'ol11-refined.zip') as archive:
        with TextIOWrapper(archive.open('with_settlement.csv')) as stream:
            rows = [row for row in csv.DictReader(stream) if float(row['time']) >= 0]
    initial_u, final_u = [float(row['top_u']) for row in (rows[0],rows[-1])]
    progress = [float(row['mag_mean'])/float(rows[-1]['mag_mean']) for row in rows]
    strain_progress = [(initial_u-float(row['top_u']))/(initial_u-final_u) for row in rows]
    assert progress[0] == 0 and all(a<b for a,b in zip(progress,progress[1:]))
    bands = []
    for start in range(0, 218, 25):
        selected = [t for t in paired if start<=t<start+25]
        if not selected:
            bands.append(dict(start_h=start,n=0))
            continue
        strain = statistics.median(values['cumulative_strain_pct'][t] for t in selected)
        log_change = statistics.median(math.log(K_INITIAL/values['k'][t]) for t in selected)
        strain_share = (strain-.02)/.15
        k_share = log_change/math.log(K_INITIAL/K_FINAL)
        # Scales from native Figure 4. Move each visible ordinate by two pixels
        # in the direction reducing strain progress and increasing log-k progress.
        adverse_gap = strain_share - 2/(207.5*.15) - k_share - (2/51.9)/math.log10(K_INITIAL/K_FINAL)
        j = bisect.bisect_left(progress,k_share)
        if 0 < j < len(progress):
            w = (k_share-progress[j-1])/(progress[j]-progress[j-1])
            model_share = (1-w)*strain_progress[j-1] + w*strain_progress[j]
        else:
            model_share = None
        bands.append(dict(start_h=start,n=len(selected),strain_share=strain_share,
                          modeled_strain_share_at_same_log_k_progress=model_share,
                          log_permeability_loss_share=k_share, adverse_gap_at_2px=adverse_gap))
    return bands


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=Path('docs/ol11-flow'))
    args=parser.parse_args()
    bounds=endpoint_constraint()
    budget=mass_budget()
    prediction=json.loads((args.source/'prediction.json').read_text())
    runs=prediction['cases']['fine']
    reference_pore_ml=0.25  # Liu Table 8, final OL-11 pore volume
    mag_per_ml=prediction['inlet_mol_m3']*1e-6*MAGNESITE
    extra_mag=budget['specimens']['OL-11']['magnesite_g']-bounds['exponential']['g_required_at_observed_k']
    timing=dict(pore_volume_ml=reference_pore_ml, mag_g_from_one_feed_strength_pore_volume=mag_per_ml*reference_pore_ml,
                missing_mag_g=extra_mag, feed_volume_equivalent_ml=extra_mag/mag_per_ml,
                pore_volume_equivalents=extra_mag/(mag_per_ml*reference_pore_ml))
    mu_start,mu_end=1.85e-4,2.15e-4
    flux_checks = dict(water=8.1e-10*mu_start*HEIGHT/(AREA*8e4),
                       reactive=3.0e-12*mu_end*HEIGHT/(AREA*5.6e5))
    result = dict(hydraulic_bounds=bounds, solid_budget=budget, postflow_inventory_scale=timing,
                  darcy_k_from_table8_m2=flux_checks,
                  model_implied_solid_gain_g=runs['carbonate_g']*CARBON_DIOXIDE/MAGNESITE,
                  matched_25h_windows=paired_history(args.source))
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
