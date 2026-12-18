"""Controlled quasi-static dry and reacted OL-10 cycle. Run as APP INPUT."""
import csv
import json
import subprocess
import sys
from pathlib import Path

from contact_transfer import AREA, SAMPLES, fit, span, state
from run_ol11_minerals import PHASES, run

FRAME = 1.04
SAMPLE = SAMPLES["OL10R"]
CONTACT = fit(SAMPLE.before, state(SAMPLE, False), FRAME)


def cycle(post):
    prefix = "wet" if post else "dry"
    h, por, p, density, _ = state(SAMPLE, post)
    PHASES["matrix"] = (density, 128.2e9, 80.5e9)
    baseline = run(prefix+"_base", CONTACT, por, h, p, {"matrix": 1})
    floor = 13.7 if post else 3.4
    # Total axial stresses in MPa. Holds/reversals retain their order.
    # Quasistatic pseudo-time; durations do not represent experimental kinetics.
    prep = [0, 25 if post else 3.4, 250, 250, floor]
    if not post:
        prep += [250, floor]  # first of the two vacuum cycles
    low, high = 80+p/1e6, 140+p/1e6
    loads = prep + [low, high, 250, high, low, floor]
    times = " ".join(map(str, range(len(loads))))
    tractions = " ".join(str(-v*1e6) for v in loads)
    # Start with zero pressure and reach the stage pressure before preloading.
    deck = Path(prefix+"_base.i").read_text()
    for name, xs, ys in [("load_func", times, tractions),
                          ("p_func", "0 1 "+str(len(loads)-1), f"0 {p} {p}")]:
        start = deck.index("  ["+name+"]")
        end = deck.index("  []", start)
        lines = deck[start:end].splitlines()
        for i,line in enumerate(lines):
            if line.strip().startswith("x ="): lines[i] = f"    x = '{xs}'"
            if line.strip().startswith("y ="): lines[i] = f"    y = '{ys}'"
        deck = deck[:start]+"\n".join(lines)+"\n"+deck[end:]
    path = Path(prefix+"_cycle.i")
    path.write_text(deck)
    with open(prefix+"_cycle.log", "w") as log:
        subprocess.run([sys.argv[1], "-i", str(path), "Executioner/start_time=-0.25",
                        f"Executioner/end_time={len(loads)-1}", "Executioner/dt=0.25",
                        "Executioner/nl_abs_tol=1e-5","Outputs/file_base="+prefix+"_cycle"],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    with open(prefix+"_cycle.csv") as stream:
        rows = {float(r["time"]):r for r in csv.DictReader(stream)}
    stages = [len(prep)+i for i in (0,1,3,4)]
    movements = []
    for idx in stages:
        row = rows[idx]
        assert abs(float(row["force"])-loads[idx]*1e6)<10
        assert abs(float(row["pressure_check"])-p)<1
        movements.append(-1e6*float(row["top_u"]))
    load_span = movements[1]-movements[0]+60*FRAME
    unload_span = movements[2]-movements[3]+60*FRAME
    mass = AREA*1000*float(rows[stages[-1]]["mass_matrix"])
    if post:
        assert abs(mass-SAMPLE.dry_g)<1e-5
    exact = span(CONTACT,state(SAMPLE,post),FRAME)
    assert max(abs(v-exact) for v in [baseline,load_span,unload_span])<.002
    return dict(contact=CONTACT,mass_g=mass,load_um=load_span,unload_um=unload_span,
                width_80_um=movements[3]-movements[0],width_140_um=movements[2]-movements[1],
                equilibrium_um=exact)


results = {name:cycle(post) for name, post in [("vacuum",False),("reacted",True)]}
Path("cycle_result.json").write_text(json.dumps(results,indent=2)+"\n")
print(json.dumps(results,indent=2),flush=True)
