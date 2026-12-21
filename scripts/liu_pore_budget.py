"""OL-5-calibrated pore-volume retention proxy (Liu Tables 3, 4 and 8).
The final mass is unavailable for OL-14 and OL-15; use initial mass consistently.
"""
from liu_assay_calibration import MAGNESITE

def pore_budget():
    mass={'OL5':3.502,'OL6':4.225,'OL7':3.545,'OL14':3.549,'OL15':3.582}
    pore={'OL5':.39,'OL6':.45,'OL7':.37,'OL14':.42,'OL15':.32}
    x=dict(MAGNESITE,OL5=.1244,OL7=.1357)
    alpha=(.39-.26)/(mass['OL5']*x['OL5'])
    frac={name:1-alpha*mass[name]*x[name]/pore[name] for name in mass}
    assert all(0<f<1 for f in frac.values())
    return dict(cm3_per_gram_index=alpha,remaining=frac,
                observed_check={'OL6':.30/.45,'OL7':.26/.37})
