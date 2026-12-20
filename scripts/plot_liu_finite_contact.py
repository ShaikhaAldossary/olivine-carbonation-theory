"""Create the OL-11 result figure from the solver artifact and scoring CSV.
Usage: python plot_liu_finite_contact.py finite_contact.csv figure4_scoring.csv"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


rows = [r for r in read(sys.argv[1]) if 0 <= float(r['time']) <= 218]
t, u, flux = np.array([[float(r[k]) for k in ('time', 'top_u', 'outlet')] for r in rows]).T
strain = 100*(u[0]-u)/.0049
k = -flux*3.1e-17*.0049/(4e4+5.2e5*t/218)
obs = read(sys.argv[2])
plt.rcParams.update({'svg.fonttype':'none', 'axes.spines.top':False, 'axes.spines.right':False,
                     'font.size':9, 'svg.hashsalt':'OL11finitecontact'})
fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.55), layout='constrained')
for ax, name, curve, observed, title, ylabel in [
        (axes[0], 'cumulative_strain_pct', strain, .15, 'Reactive axial shortening', 'Step VI strain (%)'),
        (axes[1], 'k', k, 2e-20, 'Apparent permeability', 'Permeability (m²)')]:
    values = [(float(r['time_h']), float(r['observed'])) for r in obs if r['quantity'] == name]
    ox, oy = np.array(values).T
    if name == 'k':
        ax.set_yscale('log')
    else:
        oy -= .02  # published Step V baseline is already included in Figure 4
    ax.scatter(ox[::3], oy[::3], color='#424953', alpha=.60, s=6, linewidths=0,
               label='Liu, visible trace (every third point)')
    ax.plot(t, curve, color='#007b77', linewidth=2, label='MOOSE, transferred contact law')
    ax.plot(218, observed, marker='D', ms=5, color='#803e17', linestyle='none', label='Liu, Table 2 endpoint')
    ax.set(title=title, xlabel='Reactive flow (hours)', ylabel=ylabel, xlim=(-3, 227))
    ax.grid(alpha=.15)
    ax.set_axisbelow(True)
axes[0].legend(frameon=False, fontsize=7.7, loc='lower right')
fig.savefig('ol11_finite_contact.svg', metadata={'Date':None})
