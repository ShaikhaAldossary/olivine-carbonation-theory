"""Run in solver artifact directory with the Figure 4 scoring CSV as argument.
All laboratory OL-11 outcomes first enter the evaluation here.
"""
import csv
import json
import math
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

H, K0, DP0, DPF, HOURS = .0049, 3.1e-17, 40000., 560000., 218.
TARGET_STRAIN,TARGET_K,WATER_STRAIN=.15,2e-20,.02


def read(path):
    with open(path) as f:return list(csv.DictReader(f))


def main():
    observed=read(sys.argv[1])
    solve=json.loads(Path('prediction.json').read_text())
    contact=json.loads(Path('contact_prediction.json').read_text())
    grid={}
    fig,(ax1,ax2)=plt.subplots(2,1,figsize=(7.5,6.5),layout='constrained',sharex=True)
    for name,source,color,style in [('free_pore','fine.csv','#30788b','--'),
                                    ('contact','with_settlement.csv','#93432c','-')]:
        rows=[r for r in read(source) if float(r['time'])>=0]
        t,disp,flux=np.array([[float(r[x]) for x in ('time','top_u','outlet')] for r in rows]).T
        cumulative=WATER_STRAIN+(disp[0]-disp)/H*100
        k=-flux*K0*H/(DP0+(DPF-DP0)*t/HOURS)
        grid[name]=(t,cumulative,k)
        ax1.plot(t,cumulative,style,color=color,label='Free-pore model' if name=='free_pore' else 'With contact settlement')
        if name=='contact':ax2.plot(t,k,color=color,label='Shared permeability model')
    result={}
    for name,(t,y,k) in grid.items():
        delta=y[-1]-WATER_STRAIN
        e=delta-TARGET_STRAIN
        result[name]=dict(strain_pct=delta,strain_error_pp=e,strain_relative_error_pct=100*e/TARGET_STRAIN,
            k_m2=float(k[-1]),k_relative_error_pct=100*(k[-1]/TARGET_K-1),
            k_log10_error=math.log10(k[-1]/TARGET_K),observed_to_predicted_k=TARGET_K/k[-1])
        for quantity,model in [('cumulative_strain_pct',y),('k',np.log10(k))]:
            obs=[(float(r['time_h']),float(r['observed'])) for r in observed if r['quantity']==quantity]
            ot,oy=np.array(obs).T
            if quantity=='k':oy=np.log10(oy)
            fit=np.interp(ot,t,model)
            result[name][quantity+'_trace']=dict(visible_columns=len(ot),mae=float(np.mean(abs(oy-fit))))
    for qt,ax in [('cumulative_strain_pct',ax1),('k',ax2)]:
        dots=np.array([(float(r['time_h']),float(r['observed'])) for r in observed if r['quantity']==qt])
        ax.scatter(*dots.T,color='#242826',s=7,alpha=.48,label='Liu Fig. 4, visible trace',zorder=2)
        ax.scatter([HOURS],[TARGET_K if qt=='k' else WATER_STRAIN+TARGET_STRAIN],color='#141513',marker='D',s=24,label='Liu Table 2 endpoint',zorder=3)
        ax.legend(frameon=False,fontsize=8,ncol=2)
        ax.spines[['top','right']].set_visible(False)
        ax.grid(alpha=.18)
    ax1.set_title('OL-11  |  Reactive flow at 15 MPa effective axial stress',loc='left',weight='bold')
    ax1.set_ylabel('Cumulative axial strain (%)')
    ax2.set_yscale('log');ax2.set_ylabel('Apparent permeability (m²)')
    ax2.set_xlabel('Time since reactive inflow (hours)')
    fig.savefig('ol11-flow.svg',metadata={'Date':None})
    measured_mag_kg=.003742*.1427
    ref_pore=math.pi*(.0193**2)/4*H*.252
    fraction=measured_mag_kg/(3000*ref_pore)
    result['mineral_audit']=dict(observed_mag_g=1000*measured_mag_kg,model_mag_g=solve['cases']['fine']['carbonate_g'],
        donor_coefficient=solve['clogging_coefficient'],implied_ol11_coefficient=math.log(K0/TARGET_K)/fraction,
        k_if_measured_inventory_is_inserted=K0*math.exp(-solve['clogging_coefficient']*fraction))
    assert abs(result['contact']['strain_pct']-contact['predicted_strain_pct'])<1e-10
    Path('scores.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
