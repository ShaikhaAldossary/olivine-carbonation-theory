"""Plot OL-10 MOOSE run outputs at common Figure 3d raster stresses.

Run in the extracted solver artifact directory with the repository's
docs/ol10-cycle-audit/loop_data.json supplied as the only argument.
"""
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def loop_width(name, pressures):
    with Path(f"{name}_prediction.csv").open() as source:
        rows = list(csv.DictReader(source))
    displacement = {}
    for limb in ("load", "unload"):
        pairs = sorted((float(r["stress_mpa"]), float(r["external_um"]))
                       for r in rows if r["side"] == limb)
        grid, values = zip(*pairs)
        if pressures.min() < grid[0] or pressures.max() > grid[-1]:
            raise ValueError("Observed stresses extend outside the solver grid")
        displacement[limb] = np.interp(pressures, grid, values)
    return displacement["unload"] - displacement["load"]


def main():
    data = json.loads(Path(sys.argv[1]).read_text())["nominal"]
    p = np.asarray(data["rows"])
    observed = np.asarray(data["post"])
    observed_change = observed - data["pre"]
    dry = loop_width("dry", p)
    fig, axes = plt.subplots(2, 1, figsize=(7.3, 6.1), sharex=True,
                             layout="constrained")
    cases = [("frozen", "Dry closure capacity", "#796344", "--"),
             ("aperture", "Permeability-scaled capacity", "#006883", "-")]
    metrics = {}
    for case, label, color, style in cases:
        w = loop_width(case, p)
        paired = w - dry
        for ax, y in zip(axes, (w, paired)):
            ax.plot(p, y, style, color=color, label=label, linewidth=2.1)
        metrics[case] = {
            "wet_width_mae_um": float(np.mean(abs(w - observed))),
            "wet_width_mape_pct": float(100*np.mean(abs(w - observed)/observed)),
            "paired_change_mae_um": float(np.mean(abs(paired - observed_change)))}
    for ax, values, label in zip(axes, (observed, observed_change),
                                 ("Wet loop width (µm)", "Wet − dry width (µm)")):
        ax.scatter(p, values, color="#23272a", zorder=3, s=21,
                   label="Liu et al., Fig. 3d")
        ax.set_ylabel(label)
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", alpha=.22)
    axes[0].legend(frameon=False, fontsize=9, ncol=2)
    axes[1].axhline(0, color="gray", lw=.8)
    axes[1].set_xlabel("Effective axial stress (MPa)")
    axes[0].set_title("OL-10  |  Matched stress rows", loc="left", weight="bold")
    fig.savefig("ol10-aperture.svg", format="svg", metadata={"Date": None})
    print(json.dumps(dict(rows=len(p), errors=metrics), indent=2))


if __name__ == "__main__":
    main()
