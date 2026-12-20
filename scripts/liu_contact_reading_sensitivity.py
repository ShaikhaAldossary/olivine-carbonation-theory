"""Propagate paired OL-9 Figure 3 slope readings through the unaltered law.
Usage: native Figure-3 JPEG, cycle inputs JSON, prior MOOSE evidence folder."""
import json
from pathlib import Path
import sys
import numpy as np
from liu_ol9_history import calibration
from liu_contact_memory import donor,transfer
from ol11_observations import native
from check_liu_contact_memory import result
from check_history_equilibrium import predict

if __name__=='__main__':
    image=np.asarray(native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'))
    inp=json.loads(Path(sys.argv[2]).read_text())
    out=[]
    for threshold in (75,95,115):
        for low in (80,82,84):
            d=calibration(image,threshold,(low,220-low))
            dry=donor(image,False,d['dry_II_um'],inp['OL9']['dry'],0)
            wet=donor(image,True,d['wet_VIII_um'],inp['OL9']['wet'],0)
            cfg=transfer(inp,dry,wet,d['dry_II_um'])
            pred={name:result(name,params,Path(sys.argv[3]))[0] for name,params in cfg.items()}
            equilibrium = predict((.0049,.252,3.559,.36751318436127,87.0113493064),
                                  1.04,d['dry_II_um'],d['wet_VIII_um'],[80.,140.])
            primary_change=87.0113493064-(equilibrium[-1]-equilibrium[0])
            out.append(dict(primary_OL11_change_um=primary_change,threshold=threshold,low_MPa=low,dry_slope_span_um=d['dry_II_um'],
                            wet_slope_span_um=d['wet_VIII_um'],predictions=pred))
    Path('donor_reading_sensitivity.json').write_text(json.dumps(out,indent=2)+'\n')
