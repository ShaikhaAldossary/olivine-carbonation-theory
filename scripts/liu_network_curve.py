"""Combine measured contact and calculated column tangent profiles in parallel."""
import math
from run_liu_brine import interp,rows,function_knots

def network_curve(prior,curv,six,c6):
    stem='OL6_cycle'
    ts,_=function_knots((prior/(stem+'.i')).read_text(),'load_func')
    raw=rows(prior/(stem+'.csv'))
    pairs=sorted((r['force']/1e6-10,-1e6*r['top_u']+c6*(r['force']/1e6-250))
                 for t,r in raw.items() if ts[-2]-1e-9<=t<=ts[-1]+1e-9)
    x,y=zip(*pairs)
    share=six['wet_to_dry_compliance']
    ps=curv['closure_MPa']
    floor=curv['min_MPa'];cap=curv['max_MPa']
    def donor(p):
        return curv['permanent_compliance']*(p-110)-curv['excess_compliance_at_110']*ps*math.expm1(-(p-110)/ps)
    cs=(six['wet_span_um']-62.4)/60
    scale=60*cs/(donor(140)-donor(80))
    grid=[floor+i*.5 for i in range(1+round((cap-floor)/.5))]
    disp=[0.]
    for a,b in zip(grid,grid[1:]):
        contact=scale*(donor(b)-donor(a))/(b-a)
        continuum=(interp(x,y,b)-interp(x,y,a))/(b-a)
        assert min(contact,continuum)>0
        comp=1/(share/contact+(1-share)/continuum)
        disp.append(disp[-1]+comp*(b-a))
    # Preserve the separately predicted, assay-conditioned secant modulus.
    factor=60*cs/(interp(grid,disp,140)-interp(grid,disp,80))
    def correction(p):
        p=max(floor,min(cap,p))
        return interp(x,y,p)-factor*interp(grid,disp,p)
    end=correction(240.)
    return lambda p:correction(p)-end
