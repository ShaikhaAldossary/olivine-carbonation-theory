"""Check reconstructed specimen mass against Liu Table 8 on fixed-state probes.
Use the previously fitted contacts exactly. The residual matrix density is
implied by the observed total dry mass, proxy geometry and phase weights.
Changing it adjusts only density and mass-to-volume conversion, not elasticity.
"""
import csv
import json
import math
from pathlib import Path
from run_ol11_minerals import PHASES, run

area = math.pi * .0193**2 / 4
mag = .1427
sil = mag * 60.083/(2*84.313)
specimens = [
    ('ol11_matrix', .06610957888309232,.004892,.173,3.742,{'matrix':1}),
    ('ol11_mag', .06610957888309232,.004892,.173,3.742,{'matrix':1-mag,'magnesite':mag}),
    ('ol11_sil', .06610957888309232,.004892,.173,3.742,{'matrix':1-mag-sil,'magnesite':mag,'silica':sil}),
    ('ol10_right', .09213513097455528,.005025,.264,3.463,{'matrix':1}),
    ('ol10_left', .08284710804385624,.005025,.264,3.463,{'matrix':1}),
]
results={}
for name,c,h,por,mass,weights in specimens:
    rho_bulk_solid=mass*.001/(area*h*(1-por))
    other_volume=sum(w/PHASES[s][0] for s,w in weights.items() if s!='matrix')
    matrix_density=weights['matrix']/(1/rho_bulk_solid-other_volume)
    _,bulk,shear=PHASES['matrix']
    PHASES['matrix']=(matrix_density,bulk,shear)
    prediction=run(name,c,por,h,1e7,weights)
    with open(name+'.csv') as f:
        rows=[r for r in csv.DictReader(f) if float(r['time']) in (7,8)]
    assert len(rows)==2
    for row in rows:
        mass_g=area*1000*sum(float(row['mass_'+s]) for s in weights)
        assert abs(mass_g-mass)<1e-5
    results[name]=dict(matrix_density_kg_m3=matrix_density,specimen_g=mass_g,post_um=prediction)
Path('mass_audit.json').write_text(json.dumps(results,indent=2))
print(json.dumps(results,indent=2),flush=True)
