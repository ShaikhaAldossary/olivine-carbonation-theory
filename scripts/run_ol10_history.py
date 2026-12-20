"""Execute the same dry-calibrated MOOSE element in the dry and wet cycles."""
import csv
import json
import subprocess
import sys
from pathlib import Path

from contact_transfer import AREA, SAMPLES, state
from run_ol11_minerals import PHASES, block, run

DATA=Path(__file__).resolve().parents[1]/"data"/"ol10-history"
PAR=json.loads((DATA/"dry_parameters.json").read_text())["parameters"]
with (DATA/"dry_envelopes.csv").open() as f:
    TABLE=list(csv.DictReader(f))
GRID=[float(r["effective_mpa"]) for r in TABLE]
LOW=[float(r["lower_m"]) for r in TABLE]
HIGH=[float(r["upper_m"]) for r in TABLE]

def vector(values):
    return " ".join(str(v) for v in values)

def cycle(wet, pore_capacity=False, *, closure_multiplier=1.0, output_prefix=None, peak_total_mpa=250):
    prefix = output_prefix or ("wet_pore_capacity" if pore_capacity else "wet" if wet else "dry")
    s=SAMPLES["OL10R"]
    height,por,fluid,density,_=state(s,wet)
    # One sensitivity motivated by the measured pore volume: keep the maximum
    # mobilizable fraction of pore-column height fixed from the dry fit.
    scale = height*por/(s.initial_h*s.initial_por) if pore_capacity else 1.0
    if closure_multiplier <= 0:
        raise ValueError("Closure multiplier must be positive")
    scale *= closure_multiplier
    lower = [v*scale for v in LOW]
    upper = [v*scale for v in HIGH]
    PHASES["matrix"]=(density,128.2e9,80.5e9)
    run(prefix+"_ref",PAR[0],por,height,fluid,{"matrix":1.0})
    deck=Path(prefix+"_ref.i").read_text()
    floor=13.7 if wet else 3.4
    prep=[0,25 if wet else 3.4,peak_total_mpa,peak_total_mpa,floor]
    if not wet:prep.extend([250,floor])
    # Score on the stress range supported by the digitization. Add a full reversal.
    grid=list(range(15,236,1))
    stage=[q+fluid/1e6 for q in grid]
    loads=prep+stage+[peak_total_mpa]+stage[::-1]+[floor]
    times=list(range(len(loads)))
    pp=[0]+[fluid/1e6]*(len(loads)-1)
    functions=[block("load_func",type="PiecewiseLinear",x=vector(times),y=vector(-q*1e6 for q in loads)),
               block("p_func",type="PiecewiseLinear",x=vector(times),y=vector(q*1e6 for q in pp)),
               block("effective",type="PiecewiseLinear",x=vector(times),y=vector(q-p for q,p in zip(loads,pp))),
               block("loading_bound",type="PiecewiseLinear",x=vector(GRID),y=vector(lower)),
               block("unloading_bound",type="PiecewiseLinear",x=vector(GRID),y=vector(upper))]
    start=deck.index("[Functions]")
    end=deck.index("[Materials]",start)
    deck=deck[:start]+"[Functions]\n"+"\n".join(functions)+"\n[]\n"+deck[end:]
    fixed=block("fixed",type="DirichletBC",boundary="left",variable="u",value=0)
    if deck.count(fixed)!=1:raise ValueError("Base deck fixed support changed")
    updated=block("fixed",type="OL10ContactClosureBC",boundary="left",variable="u",
                  effective_mpa="effective",lower="loading_bound",upper="unloading_bound",support="support_u")
    deck=deck.replace(fixed,updated)
    deck=deck.replace("[Postprocessors]","[Postprocessors]\n"+block("support_u",type="PointValue",
                           variable="u",point="0 0 0",execute_on="INITIAL TIMESTEP_END"))
    target=Path(prefix+"_cycle.i")
    target.write_text(deck)
    with open(prefix+"_cycle.log","w") as log:
        done=subprocess.run([sys.argv[1],"-i",str(target),"Executioner/start_time=-1",
            f"Executioner/end_time={times[-1]}","Executioner/dt=1","Executioner/nl_abs_tol=1e-5",
            "Outputs/file_base="+prefix+"_cycle"],stdout=log,stderr=subprocess.STDOUT)
    if done.returncode:
        print(Path(prefix+"_cycle.log").read_text()[-3000:]);done.check_returncode()
    with open(prefix+"_cycle.csv") as f: rows={float(r["time"]):r for r in csv.DictReader(f)}
    from bisect import bisect_right
    def interpolate(p,values):
        j=min(max(1,bisect_right(GRID,p)),len(GRID)-1)
        a,b=GRID[j-1:j+1]
        w=min(1,max(0,(p-a)/(b-a)))
        return values[j-1]*(1-w)+values[j]*w
    closure=0
    maxdiff=0
    output=[]
    for t,(q,pore) in enumerate(zip(loads,pp)):
        eff=q-pore
        closure=min(max(closure,interpolate(eff,lower)),interpolate(eff,upper))
        r=rows[t]
        maxdiff=max(maxdiff,abs(closure+float(r["support_u"])))
        assert abs(float(r["force"])-1e6*q)<12
        assert abs(float(r["pressure_check"])-1e6*pore)<1
        mass=1000*AREA*float(r["mass_matrix"])
        assert abs(mass-(s.dry_g if wet else 3.630))<.0001
        if len(prep)<=t<len(prep)+len(stage):
            side="load"
        elif len(prep)+len(stage)<t<len(loads)-1:
            side="unload"
        else:continue
        output.append([eff,side,-1e6*float(r["top_u"])+1.04*eff,1e6*closure])
    assert maxdiff<1e-9
    with open(prefix+"_prediction.csv","w") as f:
        w=csv.writer(f);w.writerow(["stress_mpa","side","external_um","closure_um"]);w.writerows(output)
    print(prefix,"maximum support discrepancy (m)",maxdiff,flush=True)

if __name__=="__main__":
    cycle(False)
    cycle(True)
    cycle(True, pore_capacity=True)
