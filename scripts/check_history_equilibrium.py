"""Independent scalar equilibrium check and joint frame sensitivity for the
confined tests. Run in the solver artifact directory with paths to the
OL-9 calibration and independent panel-d reading as arguments."""
import json
import math
from pathlib import Path
import sys

from contact_transfer import AREA, fit, root


def mineral_stress(j, p, fraction, contact, bulk, shear):
    # Factor Jgrain is solved independently and cancels from phi/Jgrain.
    lg = contact*math.log(j)
    for _ in range(8):
        term = (1-contact)*p*math.exp(lg)/bulk
        lg -= (lg+term-contact*math.log(j))/(1+term)
    return fraction*contact/j*(shear*(j*j-1)*j**(-2/3)*2/3+bulk*(math.log(j)-lg)/(1-contact))


def predict(spec, frame, dry9, wet9, stress_grid=None):
    h, por, m0, carbonate, dry = spec
    rho = m0*.001/(AREA*h*(1-por))
    contact = fit(dry,(h,por,0.,rho,0.),frame)
    # Stoichiometric forsterite per gram of magnesite.
    host_mass = m0-carbonate*(2*.084313+.060083-2*.044010)/(2*.084313)
    host = host_mass*.001/(AREA*h*rho)
    mag = carbonate*.001/(AREA*h*3000)
    p = 10e6
    def skeleton(j):
        return (mineral_stress(j,p,host,contact,128.2e9,80.5e9)
                +mineral_stress(j,p,mag,contact,114.7e9,69.9e9)-p)
    lock = root(lambda j:skeleton(j)+250e6,.85,1.02)
    gain = 60e6*.004957*1e6*(1/(wet9-60*frame)-1/(dry9-60*frame))
    def at(load):
        return root(lambda j:skeleton(j)+gain*(j-lock)+load,.85,1.02)
    if stress_grid is not None:
        return [frame*stress+1e6*h*(1-at((stress+10)*1e6)) for stress in stress_grid]
    # Could a compression-only population give the same tangent? At the hold
    # split the applied effective load in proportion to the two tangent moduli.
    # A balancing offset in the host keeps total stress continuous.
    eps = 1e-6
    tangent = (skeleton(lock+eps)-skeleton(lock-eps))/(2*eps)
    preload = 240e6*gain/(tangent+gain)
    def unilateral(load, q):
        return root(lambda j:skeleton(j)+q+min(0.,gain*(j-lock)-q)+load,.85,1.02)
    def unilateral_span(q):
        return 60*frame+1e6*h*(unilateral(90e6,q)-unilateral(150e6,q))
    budget = {}
    for eff in (240, 140, 80, 3.7):
        increment = gain*(at((eff+10)*1e6)-lock)
        budget[str(eff)] = dict(stress_increment_MPa=increment/1e6,
                                compression_remaining_MPa=max(preload-increment,0.)/1e6)
    return dict(wet_span_um=60*frame+1e6*h*(at(90e6)-at(150e6)),
                lock_stretch=lock, added_modulus_GPa=gain/1e9,
                admissibility=dict(preload_MPa=preload/1e6,host_tangent_GPa=tangent/1e9,
                                   zero_preload_span_um=unilateral_span(0.),
                                   shared_preload_span_um=unilateral_span(preload),
                                   axial_stress_budget=budget))


def main():
    source, panel = [json.loads(Path(p).read_text()) for p in sys.argv[1:3]]
    test = json.loads(Path('ol11_history.json').read_text())
    others = json.loads(Path('donor_history.json').read_text())
    samples={'OL9':(.004957,.272,3.507,0.,source['dry_II_um']),
             'OL6':(.005883,.261,4.225,4.368*.0919,94.43),
             'OL11':(.0049,.252,3.559,test['refined']['final_carbonate_g'],87.0113493064)}
    out = {}
    for name,spec in samples.items():
        def calc(frame,dry,wet):
            return predict(spec,frame,dry,wet)
        reference = calc(1.04,source['dry_II_um'],source['wet_VIII_um'])
        actual = test['refined'] if name=='OL11' else others[name]
        assert abs(reference['wet_span_um']-actual['wet_span_um'])<.006,(name,reference,actual)
        sensitivity={str(frame):calc(frame,source['dry_II_um'],source['wet_VIII_um'])
                     for frame in (.94,1.04,1.14)}
        panel_result=calc(1.04,panel['dry']['span_um'],panel['reacted']['span_um'])
        out[name]=dict(independent=reference, joint_frame_sensitivity=sensitivity,
                       alternate_panel_d=panel_result)
    first=predict(samples['OL11'],1.04,source['dry_II_um'],source['wet_VII_um'])
    assert abs(first['wet_span_um']-test['first_unload_gain']['wet_span_um'])<.006
    Path('equilibrium_check.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
