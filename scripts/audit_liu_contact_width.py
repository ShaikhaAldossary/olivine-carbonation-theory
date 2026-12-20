"""Re-score on exactly the readable experimental pressures. Calculate the
specimen-specific contact strokes implied by wet widths as diagnostics only.
Args: Figure-3.jpg observed-OL11-branches.csv calibration.json prior-dir."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from ol11_observations import native
from liu_cycle_inputs import band,WET6
from check_liu_contact_memory import result
from run_liu_contact_memory import FRAME
from check_history_equilibrium import predict


def compare(p, actual, branches, stroke):
    grid=np.arange(80.,141.,2)
    pred=np.interp(p,grid,branches[:,1]-branches[:,0])
    # In the central band one pressure limb has all contacts switched while
    # the other has none, so the stroke adds linearly to each predicted gap.
    obs=np.median(actual)
    model=np.median(pred)
    delayed=model-stroke
    return dict(n=len(p),pressure_range_MPa=[min(p),max(p)],obs_median_um=obs,
                model_median_um=model,error_pct=100*(model/obs-1),
                gap_mae_um=np.mean(abs(pred-actual)),delayed_um=delayed,contact_um=stroke,
                implied_contact_um=obs-delayed,implied_stroke_factor=(obs-delayed)/stroke,
                factor_for_width_within_ten_pct=[(.9*obs-delayed)/stroke,(1.1*obs-delayed)/stroke])


if __name__=='__main__':
    a=np.asarray(native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'),dtype=float)[525:1139,1050:2155]
    med=json.loads(Path(sys.argv[3]).read_text())['0']['transfer']
    prior=Path(sys.argv[4]);output={}
    for name,par in med.items():
        _,branches=result(name,par,prior)
        if name=='OL6':
            arms=[band(a,[255,0,0],g) for g in WET6]
            levels=np.arange(80.,141.)
            for p,x in arms:
                levels=levels[np.array([min(abs(p-q))<2.5 and min(p)<=q<=max(p) for q in levels])]
            obs=(np.interp(levels,*arms[1])-np.interp(levels,*arms[0]))/1.22
        else:
            with open(sys.argv[2]) as f:
                paired=[r for r in csv.DictReader(f) if 80<=float(r['effective_MPa'])<=140 and r['observed_loading_um']]
            levels=np.array([float(r['effective_MPa']) for r in paired])
            obs=np.array([float(r['observed_return_um'])-float(r['observed_loading_um']) for r in paired])
        output[name]=compare(levels,obs,branches,par['stroke_um'])
    # OL-9 had an XRD magnesite assay but no final whole-specimen mass.
    # Isolate the size/sign of the mineral-only correction in the transfer.
    # Stoichiometric mass closure assumes only olivine removal and magnesite addition.
    w=.0716;ratio=(2*.084313+.060083-2*.044010)/(2*.084313)
    m9=3.507*w/(1-w*(1-ratio))
    span9=84.20700237132095
    spec=(.004957,.272,3.507,m9,span9)
    # Equal donor slopes switches off the extra contact modulus in predict().
    eq=predict(spec,FRAME,span9,span9,[80.,140.])
    corrected=eq[-1]-eq[0]
    added_gain=.004957*60e12*(1/(corrected-60*FRAME)-1/(84.205371778129-60*FRAME))
    sample={}
    for name,par in med.items():
        new=dict(par)
        e=par['height_m']*1e12/par['wet_compliance_um_MPa']
        scale=(e-added_gain)/e
        new['base_scale']*=scale
        for k in ('wet_compliance_um_MPa','delay_um_MPa','stroke_um'):
            new[k]/=scale
        r,_=result(name,new,prior)
        sample[name]=r
    output['OL9_inventory_sensitivity']=dict(assumed_magnesite_g=m9,minerals_only_span_um=corrected,
                extra_mineral_gain_GPa=added_gain/1e9,predictions=sample)
    Path('contact_width_audit.json').write_text(json.dumps(output,indent=2)+'\n')
