"""Plot the OL-11 laboratory branches and the selected time-dependent solution.
Run from the evidence folder with the published-observation CSV and case name."""
import csv
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def data(path):
    with open(path) as f:return list(csv.DictReader(f))


obs=[r for r in data(sys.argv[1]) if 80<=float(r['effective_MPa'])<=140 and r['observed_loading_um']]
p,up,down=np.array([[float(r[k]) for k in ('effective_MPa','observed_loading_um','observed_return_um')] for r in obs]).T
s,u,d=np.array([[float(r[k]) for k in ('effective_MPa','loading_um','return_um')]
                for r in data(sys.argv[2]+'_branches.csv')]).T
anchor=(p>=98)&(p<=102)
origin=np.median(down[anchor])
shift=np.median(down[anchor]-np.interp(p[anchor],s,d))
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'liu-cycle-transfer','axes.spines.top':False,
                     'axes.spines.right':False,'font.size':9})
fig,axes=plt.subplots(1,2,figsize=(8.4,3.35),layout='constrained')
ax=axes[0]
ax.scatter(up[::2]-origin,p[::2],s=9,color='#a96e3b',label='Liu loading')
ax.scatter(down[::2]-origin,p[::2],s=9,color='#394454',label='Liu unloading')
ax.plot(u+shift-origin,s,'--',color='#00766b',label='MOOSE loading')
ax.plot(d+shift-origin,s,color='#00766b',label='MOOSE unloading')
ax.set(xlabel='Piston travel (µm, common origin)',ylabel='Effective axial stress (MPa)',title='OL-11 reacted cycle')
ax=axes[1]
ax.scatter(p[::2],(down-up)[::2],s=9,color='#394454',label='Liu')
ax.plot(s,d-u,color='#00766b',label='MOOSE')
ax.set(xlabel='Effective axial stress (MPa)',ylabel='Unloading minus loading travel (µm)',title='Branch separation')
for ax in axes:
    ax.legend(frameon=False,fontsize=8)
    ax.grid(alpha=.18)
fig.savefig('ol11_cycle.svg',metadata={'Date':None})
