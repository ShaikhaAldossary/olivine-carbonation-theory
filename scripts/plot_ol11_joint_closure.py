"""Plot the matched progress windows from ol11_joint_closure.py."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

data = json.loads(Path('joint-closure.json').read_text())
# Suppress windows having fewer than three shared columns.
bands = [b for b in data['matched_25h_windows'] if b['n'] >= 3]
x = [b['start_h'] + 12.5 for b in bands]
fig, ax = plt.subplots(figsize=(6.9, 3.8), layout='constrained')
for key, label, color, marker in [
        ('strain_share', 'Measured shortening', '#1f594b', 'o'),
        ('log_permeability_loss_share','Measured log permeability loss', '#804719', 's')]:
    ax.plot(x,[100*b[key] for b in bands],marker=marker,color=color,label=label,lw=1.8)
ax.axhline(100,color='#777777',lw=.8,ls=':')
ax.set(xlabel='Hours after reactive flow began (25-hour windows)',
       ylabel='Share of total observed change (%)',ylim=(0,112),
       title='OL-11 shortening approaches its endpoint before permeability does')
ax.spines[['top','right']].set_visible(False)
ax.grid(axis='y',alpha=.2)
ax.legend(loc='lower right',frameon=False)
plt.rcParams['svg.fonttype']='none'
plt.rcParams['svg.hashsalt']='ol11-matched-windows'
fig.savefig('joint-progress.svg',metadata={'Date':None})
