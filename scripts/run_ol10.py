"""OL-10 fixed-state comparison, Liu et al. 2024, Tables 1, 3, 8 and Fig. 3d.

Reuse the OL-11 homogeneous matrix model (one fitted frame contact factor,
1.04 micrometres/MPa apparatus compliance, laboratory pore pressure).
Separate fits to the pre-reaction limbs diagnose sensitivity to hysteresis.
The primary limb is the right-hand one previously selected for OL-11.
The elastic law is path-independent; neither fit predicts hysteresis.
"""
import json
from pathlib import Path
from run_ol11_minerals import run

def compare(limb, before):
    def solve(name,c,porosity,height,pressure):
        return run(limb+'_'+name,c,porosity,height,pressure,{'matrix':1.0})
    c0,c1=.065,.09
    d0=solve('fit0',c0,.257,.005030,0)
    for i in range(1,12):
        d1=solve('fit'+str(i),c1,.257,.005030,0)
        if abs(d1-before)<.002:
            break
        c0,c1,d0=c1,c1-(d1-before)*(c1-c0)/(d1-d0),d1
    else:
        raise RuntimeError('Step II fit failed')
    post=solve('post',c1,.264,.005025,1e7)
    return dict(contact=c1,pre_target_um=before,pre_fit_um=d1,post_model_um=post)

results={limb:compare(limb,before) for limb,before in
         [('right',80.77868852459017),('left',82.79815573770493)]}
for limb,observed in [('right',78.64491184658218),('left',89.86629098360658)]:
    r=results[limb]
    r['post_observed_um']=observed
    r['post_error_um']=r['post_model_um']-observed
    r['model_change_um']=r['post_model_um']-r['pre_fit_um']
    r['observed_change_um']=observed-r['pre_target_um']
Path('ol10_comparison.json').write_text(json.dumps(results,indent=2))
print(json.dumps(results,indent=2),flush=True)
