"""Plot and evaluate both unaltered runs. Arguments: old results dir with extracted
with_settlement.csv, then new series artifact directory. Write to current directory."""
import csv
import json
import math
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def model_rows(folder):
    with (folder/'with_settlement.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if float(r['time'])>=0]
    t,u,gradient,mag=np.array([[float(r[k]) for k in ('time','top_u','outlet','mag_mean')] for r in rows]).T
    strain=100*(u[0]-u)/.0049
    k=-gradient*3.1e-17*.0049/(40000+520000*t/218)
    return t,strain,k,mag[-1]*math.pi*(.0193**2)/4*.0049*1000


def main():
    old,new=map(Path,sys.argv[1:3])
    with (old/'figure4_scoring.csv').open() as f:obs=list(csv.DictReader(f))
    fig,axes=plt.subplots(2,1,figsize=(7.1,6.0),layout='constrained',sharex=True)
    result={}
    for ax,key in zip(axes,['cumulative_strain_pct','k']):
        data=np.array([(float(r['time_h']),float(r['observed'])) for r in obs if r['quantity']==key])
        ax.scatter(*data.T,s=7,alpha=.5,color='#222222',label='Liu, Figure 4',zorder=3)
        ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='y',alpha=.24)
    for key,label,folder,color,style in [('original','Original clogging law',old,'#216687','-'),
                                         ('series','Resistance in series',new,'#b3522c','--')]:
        t,strain,k,mag=model_rows(folder)
        axes[0].plot(t,strain+.02,style,color=color,label=label,lw=1.8)
        axes[1].plot(t,k,style,color=color,lw=1.8)
        summary=dict(shortening_um=strain[-1]*49,strain_pct=strain[-1],strain_error_pp=strain[-1]-.15,
                     strain_error_pct=100*(strain[-1]/.15-1),k_m2=k[-1],k_error_pct=100*(k[-1]/2e-20-1),
                     k_log10_error=math.log10(k[-1]/2e-20),mag_g=mag,mag_error_pct=100*(mag/(3.742*.1427)-1))
        for name,curve in [('k',np.log10(k)),('cumulative_strain_pct',strain+.02)]:
            x,y=np.array([(float(r['time_h']),float(r['observed'])) for r in obs if r['quantity']==name]).T
            if name=='k':y=np.log10(y)
            summary[name+'_curve_mae']=float(np.mean(abs(np.interp(x,t,curve)-y)))
        result[key]=summary
    axes[0].scatter([218],[.17],marker='D',color='black',s=22)
    axes[1].scatter([218],[2e-20],marker='D',color='black',s=22)
    axes[0].legend(frameon=False,fontsize=9)
    axes[0].set_title('OL-11  |  Reactive flow',loc='left',weight='bold')
    axes[0].set_ylabel('Cumulative axial strain (%)')
    axes[1].set_ylabel('Permeability (m²)')
    axes[1].set_yscale('log')
    axes[1].set_xlabel('Hours after reactive inflow')
    fig.savefig('comparison.png',dpi=165)
    Path('forward_scores.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
