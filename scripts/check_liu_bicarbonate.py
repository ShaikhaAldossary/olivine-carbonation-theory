"""Out-of-fluid check of the dry contact-release rule on OL-9 bicarbonate.
Condition on the OL-9 wet central width and return slope, then score its upper limb.
"""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import least_squares
from liu_cycle_inputs import time_limb
from liu_brine_figure import SHA,native
from liu_recorded_cycle import record
from liu_pore_budget import pore_budget

def main():
    fig,prior,out=map(Path,sys.argv[1:])
    a=np.asarray(native(fig,SHA),float)
    def fit(wet):
        _,_,_,_,endpoints,_=record(a,wet)
        pore=10. if wet else 0.
        high=endpoints['total_upper_MPa']-pore;low=endpoints['total_lower_MPa']-pore;mid=(high+low)/2
        l,d=[time_limb(a,wet,x,95) for x in (True,False)]
        center=np.arange(80,141,2)
        amp=np.median(np.interp(center,*d)-np.interp(center,*l))
        q=np.arange(np.ceil(high-60),np.floor(high-5)+1)
        q=q[(q>=max(min(l[0]),min(d[0])))&(q<=min(max(l[0]),max(d[0])))]
        gap=np.interp(q,*d)-np.interp(q,*l)
        def curve(scale,shape):
            return amp*np.expm1(-((high-q)/scale)**shape)/np.expm1(-((high-mid)/scale)**shape)
        loss=lambda x:curve(*np.exp(x))-gap
        fit=least_squares(loss,np.log([30.,1.]),loss='soft_l1',f_scale=2,bounds=(np.log([2,.15]),np.log([160.,4.])))
        scale,shape=np.exp(fit.x)
        return scale,shape,endpoints['measured_up_MPa_per_min'],gap,curve
    d,shape,rd,_,_=fit(False);w,_,rw,obs,curve=fit(True)
    h=json.loads((prior/'donor_history.json').read_text())['OL9']
    compliance=(h['observed_wet_span_um']-62.4)/(h['dry_span_um']-62.4)
    mobile=1-pore_budget()['cm3_per_gram_index']*3.507*.0716/.39
    pred=d*compliance*mobile*rw/rd
    result=dict(sample='OL9',fluid='NaHCO3 solution',dry_scale_MPa=d,observed_wet_scale_MPa=w,
                transferred_scale_MPa=pred,observed_rows=len(obs),conditional_upper_width_mae_um=np.mean(abs(curve(pred,shape)-obs)))
    out.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
