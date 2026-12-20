"""Plot the digitized widths and MOOSE closure on unloading.

Run in the extracted prediction directory with the wet_width_rows.csv path.
"""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from score_ol10_unloading import read, curve, limb

rows=[r for r in read(sys.argv[1]) if r['tolerance']=='55' and r['radius_px']=='3']
p=np.array([float(r['effective_mpa']) for r in rows])
w=np.array([float(r['width_um']) for r in rows])
fig,axes=plt.subplots(2,1,figsize=(7.3,6.0),layout='constrained',sharex=True)
axes[0].scatter(p,w,s=13,color='#20262b',label='Liu et al., Figure 3d',zorder=3)
p=np.arange(80,226)
for case,label,color,style in [('aperture','Single contact state','#266b8d','-'),
                               ('aperture_distributed','Distributed reopening','#a24f2f','--')]:
    m=curve(case)
    axes[0].plot(p,limb(m,'unload',p)-limb(m,'load',p),style,color=color,label=label)
    axes[1].plot(p,limb(m,'unload',p,2),style,color=color)
for ax,title,y in zip(axes,['Wet loop width','Contact closure during unloading'],['Width (µm)','Closure (µm)']):
    ax.set_title(title,loc='left',size=12,weight='bold')
    ax.set_ylabel(y)
    ax.grid(axis='y',alpha=.2)
    ax.spines[['top','right']].set_visible(False)
axes[0].legend(frameon=False,fontsize=9)
axes[1].set_xlabel('Effective axial stress (MPa)')
fig.savefig('ol10-unloading.svg',metadata={'Date':None})
