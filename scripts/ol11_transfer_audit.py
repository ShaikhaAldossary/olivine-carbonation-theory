"""Reproduce OL-11 transfer, carbon-delivery and mineral-inventory diagnostics.
Run with the path to the repository's docs/ol11-flow directory as argument.
The final two models share the original OL-5 inputs; no OL-11 outcome is fitted.
"""
import csv
import json
import math
import sys
from pathlib import Path
import numpy as np

AREA=math.pi*.0193**2/4
# Tables 1, 2, 3 and 8: id, H* mm, porosity fraction, initial/final mass g,
# magnesite/olivine/serpentine mass fractions after testing, kV and kVI (m2).
DATA=[
    (5,4.928,.268,3.502,3.673,.1244,.4954,.2107,8.7e-17,4.5e-21),
    (6,5.883,.261,4.225,4.368,.0919,.5266,.2118,9.4e-17,1.3e-20),
    (7,4.910,.257,3.545,3.691,.1357,.4995,.2008,2.4e-16,2.4e-21),
    (8,4.953,.257,3.574,3.641,.0634,.5623,.2080,7.5e-17,2.4e-20),
    (11,4.900,.252,3.559,3.742,.1427,.5067,.2149,3.1e-17,2e-20)]
MAG=.084313
FO=.140689
MU=2.15e-4
DP0,DPF=4e4,5.6e5
H=.0049
K0=3.1e-17


def specimen_checks():
    results={}
    for i,h,por,m0,mf,mag,ol,serp,ki,kf in DATA:
        height=h*1e-3
        mag_g=mf*mag
        vol=mag_g/3e6
        fill=vol/(AREA*height*por)
        if i==5:
            b=math.log(ki/kf)/fill
            alpha=AREA*height*(1/kf-1/ki)/vol
        expo=ki*math.exp(-b*fill)
        series=height/(height/ki+alpha*vol/AREA)
        results[str(i)]=dict(target_k=kf,gross_fill=fill,exponential_k=expo,series_k=series,
            exponential_log10_error=math.log10(expo/kf),series_log10_error=math.log10(series/kf),
            posttest_mag_g=mag_g,apparent_olivine_loss_g=m0*.8759-mf*ol,
            reaction_only_olivine_loss_at_observed_mag_g=.5*FO/MAG*mag_g,
            serpentine_gain_g=mf*serp-m0*.0359)
    # Table 7 serpentine endmember approximation. Mg-balanced alternative
    # allows a net SiO2-equivalent aqueous export; Fe and other phases are omitted.
    donor=results['5']
    serp_g_per_mag=donor['serpentine_gain_g']/donor['posttest_mag_g']
    serp_moles_per_mag=serp_g_per_mag*84.313/277.11
    for row in results.values():
        row['donor_partition_serp_gain_at_observed_mag_g']=serp_g_per_mag*row['posttest_mag_g']
        row['donor_partition_olivine_loss_at_observed_mag_g']=(
            (1+3*serp_moles_per_mag)*.5*FO/MAG*row['posttest_mag_g'])
    for key in ('exponential','series'):
        es=[abs(results[i][key+'_log10_error']) for i in ['6','7']]
        results['OL6_OL7_mean_abs_log10_'+key]=sum(es)/len(es)
    return results


def curve_audit(root):
    run=json.loads((root/'prediction.json').read_text())
    b=run['clogging_coefficient']
    concentration=run['inlet_mol_m3']
    a=b/(3000*.252)*3600*MAG*concentration*K0/(MU*H**2)
    with (root/'figure4_scoring.csv').open() as stream:
        pairs=[(float(r['time_h']),float(r['observed'])) for r in csv.DictReader(stream) if r['quantity']=='k']
    t,k=np.array(pairs).T
    required=(K0/k-1)/(a*t)
    # Conservative perturbation for the largest plausible required pressure:
    # lower the picked k by 2 px; shift each read toward t=0 by 2 px.
    ix=(t>=25)&(t<50)
    dt=2/1.552
    ratio=10**(2/51.9)
    conservative=1.1*(K0/(k[ix]/ratio)-1)/(a*(t[ix]-dt))
    time=np.r_[0,t,218.]
    permeability=np.r_[K0,k,2e-20]
    mass_obs=.003742*.1427
    scenarios={}
    for label,dp in [('minimum',DP0),('ramp',DP0+(DPF-DP0)*time/218),('maximum',DPF)]:
        q=AREA*permeability*dp/(MU*H)
        vol=float(np.sum((q[:-1]+q[1:])/2*np.diff(time)*3600))
        equivalent=vol*concentration*MAG
        scenarios[label]=dict(pumped_ml=vol*1e6,complete_capture_mag_g=equivalent*1e3,
                              fraction_required_for_observed_mag=mass_obs/equivalent)
    return dict(n_visible=len(t),below_nominal_pressure_rows=int(np.sum(required<DP0)),
                equivalent_ramp_capture_25_50_median=float(np.median(required[ix]/(DP0+(DPF-DP0)*t[ix]/(2*218)))),
                equivalent_ramp_capture_at_table_endpoint=float((K0/2e-20-1)/(a*218*((DP0+DPF)/2))),
                band_rows=int(ix.sum()),band_median_required_mpa=float(np.median(required[ix])*1e-6),
                band_max_after_pixel_time_viscosity_perturbation_mpa=float(max(conservative)*1e-6),
                flow_integral_diagnostic=scenarios,
                closed_form_k_ramp=K0/(1+a*(DP0+DPF)*218/2),
                mesh_k=run['cases']['fine']['k_m2'])


def main():
    root=Path(sys.argv[1])
    s=specimen_checks()
    result=dict(specimens=s,temporal=curve_audit(root))
    Path('audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
