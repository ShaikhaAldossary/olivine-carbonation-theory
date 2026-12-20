"""Test a reaction-zone resistance in series with the original OL-11 column.
The added resistance per carbonate volume per area is fixed solely by OL-5.
Run with the same arguments as ol11_flow.py, followed by ol11_contact_flow.py.
"""
import json
import math
from pathlib import Path

from contact_transfer import AREA, fit
from ol11_flow import C_IN, DONOR_MAG, H, K0, M0, MAG, MU, POR, RHO_MAG, solve
from run_ol11_minerals import PHASES, run

ALPHA = AREA * .004928 * (1/4.5e-21 - 1/8.7e-17) / (DONOR_MAG/RHO_MAG)
LAMBDA = K0 * ALPHA / RHO_MAG


def exact_series(retention, pressure_integral):
    # k = k0/(1 + lambda*m), with m in kg magnesite/m3 reference volume.
    # m + lambda*m^2/2 equals the unclogged total advected carbon dose
    # converted to carbonate mass per reference volume.
    dose = 3600*MAG*retention*C_IN*K0*pressure_integral/(MU*H**2)
    ratio = math.sqrt(1+2*LAMBDA*dose)
    return 2*dose/(1+ratio), K0/ratio


def main():
    rho=M0/(AREA*H*(1-POR))
    contact=fit(87.0113493064,(H,POR,0.,rho,0.),1.04)
    PHASES['matrix']=(rho,128.2e9,80.5e9)
    run('initial_column',contact,POR,H,0.,{'matrix':1.})
    template=Path('initial_column.i').read_text()
    cases={}
    for name,n,steps,ret in [('coarse',2,128,1.),('primary',4,256,1.),
                             ('fine',8,512,1.),('no_reaction',4,128,0.)]:
        cases[name]=solve(template,name,n,steps,ret,
                          relative_k_expression=f'1/(1+{LAMBDA}*mag)',
                          exact_solution=exact_series)
    assert abs(cases['fine']['terminal_relative_numerical_error'])<.02
    assert abs(cases['fine']['strain_pct']-cases['primary']['strain_pct'])<.0003
    result=dict(added_resistance_coefficient_per_m2=ALPHA,contact=contact,cases=cases)
    Path('series_prediction.json').write_text(json.dumps(result,indent=2)+'\n')
    print('OL-11 SERIES RESISTANCE', json.dumps(result), flush=True)


if __name__=='__main__':
    main()
