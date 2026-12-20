"""Compare the two wet loops on common numerical grids. Args: native Fig. 3
JPEG, measured OL-11 CSV and current MOOSE evidence directory."""
import csv
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from liu_cycle_inputs import band,WET6
from ol11_observations import native


def rows(path):
    with open(path) as f:return list(csv.DictReader(f))


a=np.asarray(native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226'),dtype=float)[525:1139,1050:2155]
arms=[band(a,[255,0,0],guides) for guides in WET6]
levels=np.arange(80.,141.)
for p,x in arms:
    levels=levels[np.array([min(p)<=s<=max(p) and min(abs(p-s))<2.5 for s in levels])]
w6=(np.interp(levels,*arms[1])-np.interp(levels,*arms[0]))/1.22
obs=rows(sys.argv[2])
paired=np.array([[float(r['effective_MPa']),float(r['observed_return_um'])-float(r['observed_loading_um'])]
                 for r in obs if 80<=float(r['effective_MPa'])<=140 and r['observed_loading_um']]).T
fig,axes=plt.subplots(1,2,figsize=(8.3,3.5),sharex=True,layout='constrained')
for ax,name,(p,w) in zip(axes,['OL11','OL6'],[paired,(levels,w6)]):
    ax.scatter(p,w,s=12,color='#434c58',label='Liu, digitized',zorder=3)
    for method,label,color,style in [('original_same_grid','Retained cyclic model','#247b79','--'),
                                     ('fixed_time','Recalibrated fixed-time model','#a45520','-')]:
        data=rows(Path(sys.argv[3])/(name+'_'+method+'_0.25_branches.csv'))
        ax.plot([float(r['effective_MPa']) for r in data],[float(r['width_um']) for r in data],
                style,color=color,lw=1.75,label=label)
    ax.set_title(name.replace('OL','OL-'))
    ax.set_xlabel('Effective axial stress (MPa)')
    ax.spines[['right','top']].set_visible(False)
    ax.grid(alpha=.18)
axes[0].set_ylabel('Wet unloading minus loading travel (µm)')
axes[1].legend(fontsize=8,frameon=False)
plt.rcParams['svg.fonttype']='none'
fig.savefig('wet_width_comparison.svg',metadata={'Date':None})
