"""Plot independent wet predictions and the dry check from the CI artifact directory."""
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'ol10-history'
def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))

def plot():
    plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'ol10-history','font.size':9})
    fig, axes = plt.subplots(1,2,figsize=(9.4,3.8),layout='constrained')
    ax,b=axes
    dry=read(Path('dry_prediction.csv'))
    obs=read(DATA/'dry_observations.csv')
    offset=json.loads((DATA/'dry_parameters.json').read_text())['parameters'][1]
    for side,color,title in [('load','#1e5a83','Loading'),('unload','#b34f2a','Unloading')]:
        values=[r for r in dry if r['side']==side]
        ax.plot([float(r['external_um'])+offset for r in values],[float(r['stress_mpa']) for r in values],
                color=color,label=title+' prediction',linewidth=1.6)
    for key,color,marker,label in [('True','#526169','.', 'Dry fitting rows'),('False','#191a1b','x','Reserved dry rows')]:
        rows=[r for r in obs if r['training']==key]
        ax.scatter([float(r['external_um']) for r in rows],[float(r['stress_mpa']) for r in rows],
                   color=color,marker=marker,s=9,linewidth=.7,alpha=.8,label=label)
    ax.set(title='Dry cycle',xlabel='External axial displacement (µm)',ylabel='Effective axial stress (MPa)')
    ax.legend(frameon=False,fontsize=8)
    scores=json.loads(Path('history_scores.json').read_text())['band_widths']
    positions=np.arange(4);w=.34
    keys=['dry_100_110','dry_125_135','wet_100_110','wet_125_135']
    b.bar(positions-w/2,[scores[k]['observed_um'] for k in keys],w,color='#455863',label='Published figure')
    b.bar(positions+w/2,[scores[k]['prediction_um'] for k in keys],w,color='#c36a3d',label='MOOSE')
    b.set_xticks(positions,['Dry\n100–110','Dry\n125–135','Wet\n100–110','Wet\n125–135'])
    b.set(title='Loop width at common stress',xlabel='Stage and effective stress band (MPa)',ylabel='Branch separation (µm)',ylim=(0,74))
    b.legend(frameon=False,fontsize=8)
    for axis in axes:
        axis.spines[['top','right']].set_visible(False)
        axis.grid(axis='y',alpha=.17)
    fig.savefig('ol10-history.svg',metadata={'Date':None})

if __name__=='__main__':plot()
