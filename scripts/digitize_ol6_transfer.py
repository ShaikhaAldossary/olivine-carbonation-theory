"""Independent Fig. 3d extraction. Native JPEG obtained using pdfimages -f 8 -l 8 -j.
Pixel guides identify curves. Each retained position is measured from visible ink.
"""
import csv,sys
import numpy as np
from PIL import Image
from scipy.stats import theilslopes
a=np.asarray(Image.open(sys.argv[1]).convert('RGB').crop((1050,525,2155,1139)),float)
# Native ticks: 0..0.4 mm, 0..250 MPa. Fit axes independently by linear regression.
xp,x0=np.polyfit([0,.1,.2,.3,.4],[141,263,385,507,629],1)
yp,y0=np.polyfit([0,50,100,150,200,250],[501,435,369,303,238,172],1)
colors={'6':[241,6,5],'10':[129,130,5],'11':[193]*3}
# Ordered anchors at 80,95,110,125,140 MPa; broader color/slope/strip sensitivity below.
g={'6_pre':[431,460,488,516,543],'6_post':[388,414,440,465,490],
   '11_pre':[325,353,380,404,430],'11_post':[285,310,333,358,380],
   '10_pre':[305,333,355,381,403],'10_post':[392,418,442,465,486],
   '10L_pre':[249,279,303,328,351],'10L_post':[312,340,367,394,422]}
picks=[];summary=[]
for branch,guide in g.items():
 n=branch.split('_')[0].strip('L')
 dist=np.linalg.norm(a-colors[n],axis=2)
 for tol,radius in [(40,3),(60,5),(80,6)]:
    m=dist<tol
    if n=='11': m &= np.ptp(a,axis=2)<12
    pts=[]
    for y in range(310,400):
        s=(y-y0)/yp
        if not 80<=s<=140:continue
        # Exclude intersection of solid red right limb with dashed left limb.
        if branch=='6_post' and 101<=s<=131:continue
        if branch in ('10_pre','10L_post') and s<90:continue
        x=int(round(np.interp(s,[80,95,110,125,140],guide)))
        xx=np.arange(x-radius,x+radius+1);hits=xx[m[y,xx]]
        if len(hits):
            pts.append((s,(np.median(hits)-x0)*1000/xp))
    s,d=np.array(pts).T
    ts=theilslopes(d,s).slope*60
    med=[(np.median(s[idx]),np.median(d[idx])) for low in range(80,140,5) if np.sum(idx:=(s>=low)&(s<low+5))>=2]
    b,yb=np.array(med).T
    binfit=np.polyfit(b,yb,1)[0]*60
    summary.append([branch,tol,radius,len(pts),min(s),max(s),ts,binfit])
    if tol==60:picks.extend([[branch,*pt] for pt in pts])
with open('trace_check.csv','w') as f:
 w=csv.writer(f);w.writerow(['curve','threshold','radius','rows','min_MPa','max_MPa','robust_um','binned_ols_um']);w.writerows(summary)
with open('visible_points.csv','w') as f:
 w=csv.writer(f);w.writerow(['curve','MPa','um']);w.writerows(picks)
for row in summary:print(row[0],row[1],row[3],round(row[6],2),round(row[7],2))
