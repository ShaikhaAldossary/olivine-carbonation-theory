"""From the solver evidence directory, plot the OL-9 calibration and OL-11
branch-shape check. Supply the two donor files as command-line arguments."""
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


cal=json.loads(Path(sys.argv[1]).read_text())
hold=read(sys.argv[2])
time=np.array([float(r['time_h']) for r in hold])
travel=np.array([float(r['travel_relative_to_first_readable_um']) for r in hold])
h=cal['hold']
fit=h['full_hold_amplitude_um']*np.log1p(time/h['tau_h'])/np.log1p(1/h['tau_h'])
fit+=np.mean(travel-fit)
shape=read('wet_return_shape.csv')
s=np.array([float(r['effective_MPa']) for r in shape])
ret=np.array([float(r['observed_return_um']) for r in shape])
pred=np.array([float(r['aligned_model_return_um']) for r in shape])
base=np.median(ret[(s>=98)&(s<=102)])
known=[r for r in shape if r['observed_loading_um']]
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'liu-hold-v1','axes.spines.top':False,
                     'axes.spines.right':False,'font.size':9})
fig,axes=plt.subplots(1,2,figsize=(9,3.5),layout='constrained')
ax=axes[0]
ax.scatter(60*time[::6],travel[::6],s=7,color='#474f59',alpha=.7,label='Liu OL-9')
ax.plot(60*time,fit,color='#007772',lw=2,label='Fitted creep')
ax.set(title='OL-9 calibration at 250 MPa',xlabel='Time during hold (minutes)',ylabel='Piston travel (µm, relative origin)')
ax=axes[1]
ax.scatter(ret[::3]-base,s[::3],s=8,color='#414955',label='Liu unloading')
ax.scatter([float(r['observed_loading_um'])-base for r in known[::3]],
           [float(r['effective_MPa']) for r in known[::3]],s=8,color='#bc8051',label='Liu loading')
ax.plot(pred-base,s,color='#007772',lw=2,label='Simulated loading and unloading')
ax.set(title='OL-11 after the high-load hold',xlabel='Piston travel (µm, aligned near 100 MPa)',ylabel='Effective axial stress (MPa)')
for ax in axes:
    ax.legend(frameon=False,fontsize=8)
    ax.grid(alpha=.16)
fig.savefig('hold_and_return.svg',metadata={'Date':None})
