"""Plot observed OL-10 branch locations and widths after running trace_audit.py."""
import csv
import json
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["svg.hashsalt"] = "ol10-cycle"

with open("loop_data.json") as f:
    d = json.load(f)["nominal"]
fig, (a,b) = plt.subplots(1,2,figsize=(9.4,3.9), layout="constrained",
                          gridspec_kw={"width_ratios":[1.15,1]})
for stage, label, color in [("pre","Vacuum, before reaction","#30578a"),
                            ("post","Wet, after reaction","#ae4a14")]:
    for side,marker in [("left","o"),("right","x")]:
        with open(stage+"_"+side+".csv") as f:
            rows = list(csv.DictReader(f))
        a.scatter([1000*float(r["displacement_mm"]) for r in rows],
                  [float(r["effective_MPa"]) for r in rows], s=9,c=color,
                  marker=marker,linewidths=.75,label=label if side=="left" else None)
    b.scatter(d["rows"], d[stage],color=color,marker="o" if stage=="pre" else "s",
              s=14,label=label)
a.legend(loc="lower right",frameon=True,fontsize=8)
a.set(xlabel="External displacement (µm)",ylabel="Effective axial stress (MPa)",
      title="Published OL-10 trace picks")
b.axhline(0,color="black",linestyle="--",linewidth=1.1,label="Reversible model")
b.set(xlabel="Effective axial stress (MPa)",ylabel="Right minus left displacement (µm)",
      title="Width at the same stress",ylim=(-4,73))
b.legend(fontsize=8,loc="lower left",frameon=False)
for ax in (a,b):
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.2)
fig.savefig("ol10-loop.svg",metadata={"Date":None})
