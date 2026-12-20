"""Inverse diagnostic only: separately require each observable and compare
the corresponding contact factors. No derived coefficient enters a forward run.
Supply the same command-line placeholders as liu_fixed_state_diagnosis.py.
"""
import json
from liu_fixed_state_diagnosis import (
    AREA, FRAME, HYD, SAMPLES, high_span, low_displacement, mixture, root
)


def diagnose(sample,hyd,frame):
    h,mi,mf,por,rhof,ol,mag,serp,dp,dry_obs,wet_obs,react_pct=SAMPLES[sample]
    explicit=hyd in HYD
    start=mixture(1-por,mi,h,0,.0359 if explicit else 0,hyd)
    end=mixture(mf/(rhof*AREA*h),mf,h,mag,serp if explicit else 0,hyd)
    c0=root(lambda c:high_span(start,h,c,0,frame)-dry_obs,.012,.85)
    u0=low_displacement(start,h,c0,4e4)
    observed=react_pct/100*h*1e6
    def shortening(c):
        return u0-low_displacement(end,h,c,dp)
    # Confirm monotone displacement responses over the actual inversion bracket.
    grid=[.012*(.85/.012)**(i/24) for i in range(25)]
    shorts=[shortening(c) for c in grid]
    spans=[high_span(end,h,c,1e7,frame) for c in grid]
    assert all(a>b for a,b in zip(shorts,shorts[1:]))
    assert all(a>b for a,b in zip(spans,spans[1:]))
    short_c=root(lambda c:shortening(c)-observed,.012,.85)
    slope_c=root(lambda c:high_span(end,h,c,1e7,frame)-wet_obs,.012,.85)
    return dict(dry_contact=c0, contact_from_shortening=short_c,contact_from_unloading=slope_c,
                span_if_shortening_matched_um=high_span(end,h,short_c,1e7,frame),
                short_if_unloading_matched_um=shortening(slope_c),
                implied_missing_shortening_um=observed-shortening(slope_c))


if __name__=='__main__':
    print(json.dumps({sample:{str(frame):{scenario:diagnose(sample,scenario,frame)
        for scenario in ('all_host_proxy','soft','stiff')} for frame in (.94,FRAME,1.14)}
        for sample in SAMPLES},indent=2))
