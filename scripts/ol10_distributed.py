"""Dry-envelope contact population. Run with the same MOOSE executable and column as the aperture test."""
import bisect
import csv
import math
from array import array
from pathlib import Path
import re
import subprocess
import sys


def interp(x, grid, values):
    j = bisect.bisect_left(grid, x)
    if j == 0:
        return values[0]
    if j == len(grid):
        return values[-1]
    t = (x - grid[j-1]) / (grid[j] - grid[j-1])
    return values[j-1] + t * (values[j] - values[j-1])


def population(pressures, table, multiplier, bin_width):
    # Bin edges include every visited pressure and every reversal.
    grid = sorted({0., 250., *pressures, *(i*bin_width for i in range(round(250/bin_width)+1))})
    dry = list(zip(*table))
    lower = [multiplier*interp(q, dry[0], dry[1]) for q in grid]
    upper = [multiplier*interp(q, dry[0], dry[2]) for q in grid]
    available = [max(0, b-a) for a,b in zip([0.]+upper, upper)]
    rows = []
    assigned = [0.]*len(grid)
    for j, (prev, val) in enumerate(zip([0.]+lower, lower)):
        eligible = sum(available[:j+1])
        required = val-prev
        if required < -1e-14 or required > eligible+1e-14:
            raise ValueError("Incompatible major-loop marginals")
        fraction = min(1., required/eligible) if eligible else 0.
        cumul = array('d')
        total = 0.
        for i in range(j+1):
            take = fraction*available[i]
            available[i] -= take
            assigned[i] += take
            total += take
            cumul.append(total)
        assert abs(total-required) < 1e-14
        rows.append(cumul)
    assert max(abs(a-(b-c)) for a,b,c in zip(assigned,upper,[0.]+upper)) < 1e-14
    # For each closing group, remember the lowest pressure since activation.
    # A virgin group contributes no motion until it first closes.
    cutoff = [-1]*len(grid)
    output = []
    for q in pressures:
        level = bisect.bisect_left(grid,q)
        total = 0.
        for j,row in enumerate(rows):
            cutoff[j] = j if j <= level else min(level,cutoff[j])
            if cutoff[j] >= 0:
                total += row[cutoff[j]]
        output.append(total)
    return output


def get_function(deck, name):
    marker = f"  [{name}]"
    part = deck.split(marker,1)[1].split("  []",1)[0]
    return [[float(x) for x in re.search(rf"    {axis} = '([^']+)'",part)[1].split()] for axis in ('x','y')]


def solve_case(prefix, multiplier):
    from run_ol11_minerals import block
    from run_ol10_history import GRID, LOW, HIGH
    deck = Path(prefix+"_cycle.i").read_text()
    t, pressure = get_function(deck, 'effective')
    table = list(zip(GRID,LOW,HIGH))
    closure = population(pressure, table, multiplier, .25)
    coarse = population(pressure, table, multiplier, .5)
    refinement = 1e6*max(abs(a-b) for a,b in zip(closure,coarse))
    assert refinement < .15, refinement
    start = deck.index("  [fixed]", deck.index("[BCs]"))
    end = deck.index("  []", start)+len("  []")
    bc = block("fixed", type="FunctionDirichletBC", boundary="left", variable="u", function="switching")
    deck = deck[:start]+bc+deck[end:]
    support = block("switching", type="PiecewiseLinear",x=" ".join(map(str,t)),y=" ".join(str(-v) for v in closure))
    deck = deck.replace("[Functions]", "[Functions]\n"+support, 1)
    tag = prefix+"_distributed"
    input_path = Path(tag+".i")
    input_path.write_text(deck)
    with open(tag+".log","w") as log:
        subprocess.run([sys.argv[1],"-i",str(input_path),"Executioner/start_time=-1",
            f"Executioner/end_time={t[-1]}","Executioner/dt=1","Executioner/nl_abs_tol=1e-5",
            "Outputs/file_base="+tag],stdout=log,stderr=subprocess.STDOUT,check=True)
    def read(path):
        with open(path) as f:
            return list(csv.DictReader(f))
    old={float(r["time"]):r for r in read(prefix+"_cycle.csv")}
    new={float(r["time"]):r for r in read(tag+".csv")}
    out=[]
    for k,(q,state) in enumerate(zip(pressure,closure)):
        a,b=old[t[k]],new[t[k]]
        assert abs(float(b['support_u'])+state) < 1e-9
        for name, tol in [('force',15),('pressure_check',1),('mass_matrix',1e-7)]:
            assert abs(float(a[name])-float(b[name])) < tol
        def column(row):
            return float(row['top_u'])-float(row['support_u'])
        assert abs(column(a)-column(b))<1e-9
        prep=5 if prefix=='aperture' else 7
        if prep<=k<prep+221:side='load'
        elif prep+221<k<len(t)-1:side='unload'
        else:continue
        out.append([q,side,-1e6*float(b['top_u'])+1.04*q,1e6*state])
    assert len(out)==442
    with open(tag+"_prediction.csv",'w') as f:
        w=csv.writer(f);w.writerow(['stress_mpa','side','external_um','closure_um']);w.writerows(out)
    print(f"{prefix} maximum change on refining the threshold grid (µm): {refinement:.6f}",flush=True)


if __name__=='__main__':
    from ol10_aperture import K_RATIO
    from run_ol10_history import cycle
    factor=K_RATIO**(1/3)
    cycle(False)
    cycle(True,closure_multiplier=factor,output_prefix='aperture')
    solve_case('dry',1.)
    solve_case('aperture',factor)
