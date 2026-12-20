"""Audit interpolation at the dry 3.4 MPa floor using the frozen dry fit.

The pressure-controlled column has no dependence on support translation.
Check the original support history against archived MOOSE values; then replace
only interpolation of the closure envelopes with evaluation of the same beta CDFs.
"""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.special import betainc
from score_ol10_unloading import curve


def support(lower, upper):
    last=0.
    values=[]
    for a,b in zip(lower,upper):
        last=min(max(last,a),b)
        values.append(last)
    return np.array(values)


def main():
    data=Path(sys.argv[1])/'data/ol10-history'
    par=json.loads((data/'dry_parameters.json').read_text())['parameters']
    amp,a,b,da,db=par[2:]
    grid,lo,up=np.loadtxt(data/'dry_envelopes.csv',delimiter=',',skiprows=1).T
    result={'tabulated_dry_floor_um':[float(np.interp(3.4,grid,v)*1e6) for v in (lo,up)],
            'exact_dry_floor_um':[0.,0.]}
    for case,floor,peak,factor in [('dry',3.4,250,1.),('aperture',3.7,240,(8.2/3)**(1/3))]:
        stage=list(range(15,236))
        prep=[0,3.4,250,250,3.4,250,3.4] if case=='dry' else [0,15,240,240,3.7]
        p=prep+stage+[peak]+stage[::-1]+[floor]
        frac=np.clip((np.asarray(p)-3.4)/(250-3.4),0,1)
        tab=factor*1e6*support(np.interp(p,grid,lo),np.interp(p,grid,up))
        exact=factor*amp*support(betainc(a+da,b,frac),betainc(a,b+db,frac))
        indices=list(range(len(prep),len(prep)+len(stage)))+list(range(len(prep)+len(stage)+1,len(p)-1))
        subset=np.asarray(p)[indices]
        recorded=curve(case)
        archived=np.r_[recorded['load'][2],recorded['unload'][2][::-1]]
        assert np.max(abs(archived-tab[indices]))<1e-6
        delta=exact[indices]-tab[indices]
        result[case]=dict(max_abs_change_at_exported_stresses_um=float(max(abs(delta))),
                          max_abs_change_80_225_um=float(max(abs(delta[(subset>=80)&(subset<=225)]))))
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
