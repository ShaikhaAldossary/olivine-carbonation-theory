"""Draw final paired observations and MOOSE branch curves and profile donor reading sensitivity.
Usage: python summarize_liu_curves.py figure3.jpg wet_return_shape.csv prior new pressure.json output_dir
"""
import csv
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from score_liu_brine import SHA, native, red, rows, branches, score

def main():
    figfile,water,prior,new,pressure,out=map(Path,sys.argv[1:])
    out.mkdir(exist_ok=True)
    law=json.loads(pressure.read_text())
    a=np.asarray(native(figfile,SHA),dtype=float)[525:1139,1050:2155]
    observations={'OL6':red(a),'OL11':np.array([[float(r[k]) for k in ('effective_MPa','observed_loading_um','observed_return_um')]
        for r in rows(water) if r['observed_loading_um'] and 80<=float(r['effective_MPa'])<=140]).T}
    with open(out/'observed_branches.csv','w') as obsf,open(out/'predicted_branches.csv','w') as predf:
        ow=csv.writer(obsf);pw=csv.writer(predf)
        ow.writerow(['sample','effective_MPa','observed_loading_um','observed_return_um'])
        pw.writerow(['sample','effective_MPa','MOOSE_external_loading_um','MOOSE_external_return_um','MOOSE_width_um'])
        with plt.rc_context({'font.family':'DejaVu Sans','font.size':10,'svg.hashsalt':'liu-curves'}):
            fig,axes=plt.subplots(1,2,figsize=(8.4,3.55),sharex=True)
            for ax,name in zip(axes,['OL11','OL6']):
                grid,up,down=branches(name,new,False)
                p,y,z=observations[name]
                off=np.median((z-np.interp(p,grid,down))[(p>=98)&(p<=102)])
                ow.writerows([name,*line] for line in zip(p,y,z))
                pw.writerows([name,*line] for line in zip(grid,up,down,down-up))
                ax.plot(grid,up+off,color='#0072B2',label='MOOSE loading')
                ax.plot(grid,down+off,color='#B34C00',label='MOOSE unloading')
                ax.scatter(p,y,s=14,marker='o',facecolors='none',edgecolors='#0072B2',linewidths=.8,label='Liu loading')
                ax.scatter(p,z,s=14,marker='^',facecolors='none',edgecolors='#B34C00',linewidths=.8,label='Liu unloading')
                ax.set_title('OL-11 · CO₂-saturated water' if name=='OL11' else 'OL-6 · CO₂-saturated brine')
                ax.set_xlabel('Effective axial stress (MPa)')
                ax.spines[['top','right']].set_visible(False)
                ax.grid(axis='y',alpha=.2)
            axes[0].set_ylabel('External piston displacement (µm)')
            fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False)
            fig.tight_layout(rect=(0,.12,1,1))
            fig.savefig(out/'wet_cyclic_branches.svg',metadata={'Date':None})
            plt.close(fig)
    x,u,d=branches('OL6',prior,True)
    span=json.loads((new/'series_compliance.json').read_text())['samples']['OL6']['wet_series_compliance_um_per_MPa']
    ds=span*(x-240)
    outcases=[]
    for v in law['sensitivity']:
        amp=law['OL6_dry_width_um']*v['OL6_multiplier']*(v['coefficient_at_reference']+v['slope_per_MPa']*(x-110))
        outcases.append(score((x,u+ds-amp,d+ds),observations['OL6'],84.91,94.43))
    (out/'reading_sensitivity.json').write_text(json.dumps(outcases,indent=2)+'\n')
if __name__=='__main__':
    main()
