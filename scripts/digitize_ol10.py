"""OL-10, native 2155x1139 figure 3 image extracted via pdfimages -f 8 -l 8 -j.
Run with the original figure JPEG as argv[1]. Coordinates below use a cropped
panel. Center lines use the olive color from the legend and a visually traced
guide, to separate branches where other specimens occlude the curve.
"""
import csv,sys
import numpy as np
from PIL import Image
from scipy.stats import theilslopes
panel=np.array(Image.open(sys.argv[1]).convert('RGB').crop((1050,525,2155,1139)),dtype=float)
distance=np.linalg.norm(panel-[129,130,5],axis=2)
# Major tick centers: x = 141,263,385,507,629 (0 to 0.4 mm);
# y = 500.5, 434.8,369.1,303.4,237.7,172.0 (0 to 250 MPa).
levels=[75,85,95,105,115,125,135,145]
guides={'pre_right':[296,315,333,348,364,381,396,411],
        'post_right':[383,402,418,435,450,465,479,493],
        'pre_left':[241,261,279,295,311,328,343,362],
        'post_left':[301,322,340,358,376,394,412,430]}
def extract(branch,tolerance,radius,low,high):
    picks=[]
    for y in range(300,405):
        p=(500.5-y)/1.314
        if low<=p<=high:
            center=np.interp(p,levels,guides[branch])
            x=np.arange(round(center)-radius,round(center)+radius+1)
            hits=x[distance[y,x]<=tolerance]
            if len(hits):
                picks.append((p,(np.median(hits)-141)/1220))
    slope=theilslopes([d for p,d in picks],[p for p,d in picks]).slope
    return picks,slope*60*1000
for b in guides:
    picks,d=extract(b,55,3,80,140)
    with open(b+'.csv','w') as f:
        wr=csv.writer(f);wr.writerow(['effective_MPa','displacement_mm']);wr.writerows(picks)
    vals=[extract(b,t,r,80,140)[1] for t in (35,55,75) for r in (2,3,4)]
    print(b,len(picks),d,min(vals),max(vals))
