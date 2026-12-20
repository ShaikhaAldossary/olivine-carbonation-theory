"""Extract an OL-5 dry stiffness input and separate OL-11 validation traces.
Usage: python ol11_observations.py figure3.jpg figure4.jpg
"""
import csv
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from PIL import Image
from scipy.stats import theilslopes


def native(path,expected):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==expected
    return Image.open(path).convert('RGB')


def donor(image,radius,level):
    panel=np.asarray(image.crop((1050,525,2155,1139)),dtype=float)
    mask=(panel.max(axis=2)<level)&(np.ptp(panel,axis=2)<35)
    stress=[];disp=[]
    for y in range(316,397):
        p=(500.5-y)/1.314
        if not 80<=p<=140:continue
        x=round(np.interp(p,[80,90,100,110,120,130,140],[415.5,435,454,472.5,489.5,505,519]))
        xs=np.flatnonzero(mask[y,x-radius:x+radius+1])+x-radius
        if len(xs) and max(xs)-min(xs)<=6:
            stress.append(p);disp.append((np.median(xs)-141)/1.22)
    return dict(rows=len(stress),span_um=60*float(theilslopes(disp,stress).slope))


def target(image):
    a=np.asarray(image,dtype=float)
    d=np.linalg.norm(a-[129,130,5],axis=2)
    # Approximate hand guides from the published olive trace. Gaps caused by
    # overlap stay empty. Each column contributes at most one value per panel.
    anchors=[347,355,365,377,392,410,420,450,500,550,600,650,685]
    paths=[('k', [505,560,571,575,579,583,579,601,613,628,647,664,671],8),
           ('cumulative_strain_pct',[201,192,188,184,178,177,173,175,174,171,170,171,171],8)]
    with open('figure4_scoring.csv','w') as f:
        w=csv.writer(f);w.writerow(['time_h','quantity','observed'])
        for name,guide,radius in paths:
            for x in range(347,685):
                y=round(np.interp(x,anchors,guide));ys=np.flatnonzero(d[y-radius:y+radius+1,x]<45)+y-radius
                if len(ys)<2 or max(ys)-min(ys)>12 or np.max(np.diff(ys))>2:continue
                ordinate=np.median(ys)
                v=10**(-15+(426.5-ordinate)/51.9) if name=='k' else (205.5-ordinate)/207.5
                w.writerow([(x-346.5)/1.552,name,v])


if __name__=='__main__':
    fig3=native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226')
    estimates=[donor(fig3,r,l)['span_um'] for r in (3,4,5) for l in (45,65,85)]
    report=dict(nominal=donor(fig3,4,65),min_span_um=min(estimates),max_span_um=max(estimates))
    Path('ol5_dry.json').write_text(json.dumps(report,indent=2)+'\n')
    fig4=native(sys.argv[2],'6b05f697da13d3fe58d8fc176ca72105e86e32eebd90ae3e91b178d7cb9a5426')
    target(fig4)
