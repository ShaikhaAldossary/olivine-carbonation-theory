"""Apparent cyclic specimen modulus increments per assayed magnesite mass fraction."""
import json
from pathlib import Path
import sys

HEIGHT={'OL14':.005087,'OL15':.004797,'OL6':.005883}
MAGNESITE={'OL14':.0413,'OL15':.0411,'OL6':.0919}
FRAME_TRAVEL=62.4


def stiffness(h,span):
    return 60e3*h/(span-FRAME_TRAVEL)  # GPa


def solve(donor,check,dry6):
    h=HEIGHT['OL14']
    wd=donor['dry']['span_um'];ww=donor['wet']['span_um']
    gain=(stiffness(h,ww)-stiffness(h,wd))/MAGNESITE['OL14']
    ratio14=(ww-FRAME_TRAVEL)/(wd-FRAME_TRAVEL)
    out={}
    for name,dry in [('OL6',dry6),('OL15',check['dry']['span_um'])]:
        k=stiffness(HEIGHT[name],dry)
        wet=FRAME_TRAVEL+60e3*HEIGHT[name]/(k+gain*MAGNESITE[name])
        ratio=(wet-FRAME_TRAVEL)/(dry-FRAME_TRAVEL)
        out[name]=dict(dry_um=dry,wet_span_um=wet,travel_change_um=dry-wet,wet_to_dry_compliance=ratio,
                       brine_multiplier=(ratio/ratio14)**2)
    return dict(donor_gain_GPa_per_unit_fraction=gain,OL14_ratio=ratio14,samples=out)


if __name__=='__main__':
    raw=json.loads(Path(sys.argv[1]).read_text())
    dry6=json.loads(Path(sys.argv[2]).read_text())['OL6']['dry_span_um']
    out=solve(raw['OL14'],raw['OL15'],dry6)
    Path(sys.argv[3]).write_text(json.dumps(out,indent=2)+'\n')
