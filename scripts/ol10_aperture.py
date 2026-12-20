"""OL-10 hydraulic inputs and prospective scoring rule for this retrospective test.
Only the prediction phase imports the MOOSE deck builder. Wet target data are
opened after *all* numerical simulations finish, in the independent score phase.
"""
import json
import sys
from pathlib import Path
from statistics import median

# Liu et al. (2024), Tables 2 and 8. Q in m3/s, pressure differences in bar.
K_RATIO = 8.2e-17 / 3.0e-17
CONDUCTANCE_RATIO = (8.6e-10 / .39) / (8.0e-10 / .86)
CASES = {"frozen": (1.,250.), "peak_only": (1.,260.),
         "aperture": (K_RATIO**(1/3),250.),
         "flow_check": (CONDUCTANCE_RATIO**(1/3),250.)}


def solve():
    from run_ol10_history import cycle
    cycle(False)
    for name,(factor,peak) in CASES.items():
        cycle(True,closure_multiplier=factor,output_prefix=name,peak_total_mpa=peak)


def score():
    from score_ol10_history import ROOT, DATA, read, interpolate, robust_span
    obs=json.loads((ROOT/"docs/ol10-cycle-audit/loop_data.json").read_text())["nominal"]
    widths={}
    spans={}
    for name in ["dry",*CASES]:
        rows=read(Path(name+"_prediction.csv"))
        curves={side:{float(r["stress_mpa"]):float(r["external_um"]) for r in rows if r["side"]==side}
                for side in ("load","unload")}
        widths[name]=[interpolate(curves["unload"],p)-interpolate(curves["load"],p) for p in obs["rows"]]
        if name=="dry": continue
        spans[name]={}
        for side,limb in [("load","left"),("unload","right")]:
            data=read(DATA/("post_"+limb+".csv"))
            p=[float(r["effective_MPa"]) for r in data]
            observed=robust_span(p,[1000*float(r["displacement_mm"]) for r in data])
            predicted=robust_span(p,[interpolate(curves[side],q) for q in p])
            spans[name][side]=dict(observed=observed,predicted=predicted,
                                   error_pct=100*(predicted/observed-1))
    result={}
    for lo,hi in [(100,110),(125,135)]:
        idx=[i for i,p in enumerate(obs['rows']) if lo<=p<=hi]
        target=median(obs["post"][i] for i in idx)
        change=median(obs["post"][i]-obs["pre"][i] for i in idx)
        stats={}
        for name in CASES:
            w=median(widths[name][i] for i in idx)
            d=median(widths[name][i]-widths["dry"][i] for i in idx)
            stats[name]=dict(wet_width_um=w,wet_error_pct=100*(w/target-1),paired_change_um=d,
                             change_error_um=d-change)
        result[f"{lo}-{hi}"]=dict(n=len(idx),dry_observed_um=median(obs["pre"][i] for i in idx),
                                   dry_predicted_um=median(widths["dry"][i] for i in idx),
                                   wet_observed_um=target,paired_observed_um=change,cases=stats)
    # The force-controlled play update is homogeneous in closure capacity.
    # This check detects an unintended change in stress thresholds or peak.
    for name in ("aperture","flow_check"):
        factor=CASES[name][0]
        assert max(abs(v-factor*w) for v,w in zip(widths[name],widths["frozen"]))<1e-5
    out=dict(hydraulic_ratio=K_RATIO,conductance_ratio=CONDUCTANCE_RATIO,
             closure_factors={n:pair[0] for n,pair in CASES.items()},
             bands=result,wet_branch_spans_um=spans)
    txt=json.dumps(out,indent=2)
    Path("aperture_scores.json").write_text(txt+"\n")
    print("BEGIN APERTURE SCORES\n"+txt+"\nEND APERTURE SCORES",flush=True)

if __name__=="__main__":
    if sys.argv[1:]==["--score"]:score()
    elif len(sys.argv)==3:solve()
    else:raise SystemExit("Usage: ol10_aperture.py APP INPUT, or ol10_aperture.py --score")
