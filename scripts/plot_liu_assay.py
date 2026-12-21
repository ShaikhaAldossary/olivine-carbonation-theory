"""Plot both measured wet limbs with one alignment on the final unloading curve.
Usage: python plot_liu_assay.py figure3.jpg ol11_wet_observations.csv solver_output output_dir
"""
import csv
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from score_liu_brine import SHA,native,rows,red
from run_liu_brine import function_knots


def curves(folder,name):
    ts,_=function_knots((folder/(name+'.i')).read_text(),'load_func')
    data=rows(folder/(name+'.csv'))
    result=[]
    for start,end in [(ts[-3],ts[-2]),(ts[-2],ts[-1])]:
        pts=[]
        for r in data:
            if start-1e-8<=float(r['time'])<=end+1e-8:
                p=float(r['force'])/1e6-10
                pts.append((p,-1e6*float(r['top_u'])+1.04*p))
        result.append(np.array(sorted(pts)).T)
    return result


def main():
    figfile,water,folder,out=map(Path,sys.argv[1:])
    out.mkdir(exist_ok=True)
    a=np.asarray(native(figfile,SHA),float)[525:1139,1050:2155]
    red_obs=red(a)
    # Use the readable paired rows from the two independent shoulder checks.
    mask=np.linalg.norm(a-[255,0,0],axis=2)<75
    ps=[60,65,70,75,80,95,110,125,140,145,150,155,160,165]
    guides=[[288,301,311,322,333,362,391,419,446,455,465,473,483,491],
            [348,359,369,378,388,414,441,466,490,498,504,512,521,529]]
    extra=[]
    for row in range(285,420):
        p=(500.5-row)/1.314
        if not (65<=p<=78 or 143<=p<=158):continue
        point=[]
        for g in guides:
            x=round(np.interp(p,ps,g));h=np.flatnonzero(mask[row,x-4:x+5])+x-4
            if len(h) and np.ptp(h)<=6 and (len(h)==1 or max(np.diff(h))<=2):
                point.append((np.median(h)-141)/1.22)
        if len(point)==2:extra.append([p,*point])
    six=np.vstack((red_obs.T,extra))
    water_obs=np.array([[float(r[k]) for k in ('effective_MPa','observed_loading_um','observed_return_um')]
                        for r in rows(water) if r['observed_loading_um']])
    with plt.rc_context({'svg.fonttype':'none','svg.hashsalt':'liu-assay','font.size':10}):
        fig,ax=plt.subplots(2,2,figsize=(9,5.7),sharex='col',gridspec_kw={'height_ratios':[2,1]})
        with open(out/'paired_curves.csv','w') as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow(['specimen','effective_MPa','observed_load_um','observed_return_um',
                             'aligned_MOOSE_load_um','aligned_MOOSE_return_um'])
            for j,(name,obs,title) in enumerate([('OL6',six,'OL-6 · CO₂-saturated brine'),('OL11',water_obs,'OL-11 · CO₂-saturated water')]):
                obs=obs[np.argsort(obs[:,0])];p,y,z=obs.T
                l,d=curves(folder,name)
                pred_l=np.interp(p,*l);pred_d=np.interp(p,*d)
                offset=np.median((z-pred_d)[(p>=98)&(p<=102)])
                writer.writerows([[name,*v] for v in zip(p,y,z,pred_l+offset,pred_d+offset)])
                top,bot=ax[:,j]
                top.set_title(title)
                for line,color,label,measured,symbol in [(l,'#12669a','Loading',y,'o'),(d,'#b5540b','Unloading',z,'^')]:
                    ir=(line[0]>=min(p))&(line[0]<=max(p))
                    top.plot(line[0,ir],line[1,ir]+offset,color=color,label='MOOSE '+label.lower())
                    top.scatter(p,measured,s=12,facecolors='none',edgecolors=color,marker=symbol,linewidth=.8,label='Liu '+label.lower())
                bot.axhline(0,lw=.9,color='#545b64')
                bot.scatter(p,pred_l+offset-y,s=10,marker='o',color='#12669a')
                bot.scatter(p,pred_d+offset-z,s=11,marker='^',color='#b5540b')
                for axy in (top,bot):
                    axy.axvspan(80,140,color='#9ba5ad',alpha=.12,zorder=-1)
                    axy.spines[['right','top']].set_visible(False)
                bot.set_xlabel('Effective axial stress (MPa)')
            ax[0,0].set_ylabel('Piston displacement (µm)');ax[1,0].set_ylabel('MOOSE − Liu (µm)')
            fig.legend(*ax[0,0].get_legend_handles_labels(),loc='lower center',ncol=4,frameon=False)
            fig.tight_layout(rect=[0,.06,1,1])
            fig.savefig(out/'wet_cyclic_comparison.svg',metadata={'Date':None})
            plt.close(fig)

if __name__=='__main__':
    main()
