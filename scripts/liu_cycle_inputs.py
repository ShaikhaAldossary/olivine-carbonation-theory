"""Extract just the specimen dry inputs and OL-9 calibration for cycle transfer."""
import json
from pathlib import Path
import sys
import numpy as np
from ol11_observations import native
from liu_ol9_history import centers


def time_limb(a, wet, loading, threshold):
    if wet:
        xs = range(745,816) if loading else range(818,885)
        blue=(666,956)
        black=(720,897)
        y0,ys,pore,scale=1059.5,1.6,10.,800/404.5
    else:
        xs=range(706,768) if loading else range(772,835)
        blue=(120,431)
        black=(63,273)
        y0,ys,pore,scale=503.5,462/300,0.,800/402
    pts=[]
    for x in xs:
        p=centers(a,*blue,x,threshold,True)
        u=centers(a,*black,x,threshold,False)
        if p is not None and u is not None:
            pts.append(((y0-p)/ys-pore,-u*scale))
    return np.array(sorted(pts)).T


def donor(a,threshold):
    bands={}
    for wet in (False, True):
        up=time_limb(a,wet,True,threshold)
        down=time_limb(a,wet,False,threshold)
        grid=np.arange(80.,141.,2)
        assert all(min(p)<80 and max(p)>140 for p,v in (up,down))
        width=np.interp(grid,*down)-np.interp(grid,*up)
        bands['wet' if wet else 'dry']=float(np.median(width))
    return bands


def band(a,color,guides,rad=4,level=75,gray=False):
    d=np.linalg.norm(a-color,axis=2)
    mask=(d<level)&((np.ptp(a,axis=2)<24) if gray else True)
    points=[]
    for y in range(316,397):
        p=(500.5-y)/1.314
        if 80<=p<=140:
            x=round(np.interp(p,[80,95,110,125,140],guides))
            pix=np.flatnonzero(mask[y,x-rad:x+rad+1])
            if len(pix) and np.ptp(pix)<=6 and (len(pix)==1 or max(np.diff(pix))<=2):
                points.append((p,x-rad+np.median(pix)))
    return np.array(sorted(points)).T


def panel(a,name,guides,rad=4,level=None):
    gray=name=='OL11'
    spans=[band(a,193 if gray else [255,0,0],g,rad,level or (42 if gray else 75),gray)
           for g in guides]
    # Intersect pressure ranges and avoid interpolation across long occlusions.
    grid=np.arange(80.,140.1,1.)
    for p,x in spans:
        grid=grid[np.array([min(abs(p-q))<2.5 for q in grid])]
        grid=grid[(grid>=min(p))&(grid<=max(p))]
    assert len(grid)>=10
    w=(np.interp(grid,*spans[1])-np.interp(grid,*spans[0]))/1.22
    return dict(width_um=float(np.median(w)),grid_points=len(grid),pressure_extent=[min(grid),max(grid)])


DRY={'OL11':[[277,308,338,367,391],[325,351,378,405,430]],
     'OL6':[[373,402,432,460,488],[430,459,488,515,539]]}
WET6=[[333,362,391,419,446],[388,414,441,466,490]]


if __name__=='__main__':
    a=np.asarray(native(sys.argv[1],'fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226')).astype(float)
    crop=a[525:1139,1050:2155]
    out={'OL9':donor(a,95)}
    out['OL9_mask_sensitivity']=[donor(a,t) for t in (75,115)]
    for name,guides in DRY.items():
        out[name]=panel(crop,name,guides)
        gray=name=='OL11'
        cases=[panel(crop,name,guides,r,l)['width_um'] for r in (3,4,5) for l in ((32,52) if gray else (65,85))]
        out[name]['width_sensitivity_um']=[min(cases),max(cases)]
    Path('cycle_inputs.json').write_text(json.dumps(out,indent=2)+'\n')
