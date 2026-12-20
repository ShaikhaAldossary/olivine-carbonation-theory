"""Extract resolvable OL-10 wet widths from the native Liu Figure 3d JPEG.

Run with the JPEG path. The manually traced guides locate the solid olive limbs
and screen the dashed dry limbs of the same colour. No predictions are read.
"""
import csv
import hashlib
from itertools import product
from pathlib import Path
import sys

import numpy as np
from PIL import Image

PRESSURE = [75,85,95,105,115,125,135,145,155,165,175,185,195,205,215,225,230]
GUIDES = {
    "wet_left":[301,322,340,358,376,394,412,430,447,464,481,499,517,535,552,570,579],
    "wet_right":[383,402,418,435,450,465,479,493,506,518,529,541,553,565,577,588,594],
    "dry_left":[242,258,276,293,311,327,343,360,379,396,411,427,445,461,475,492,501],
    "dry_right":[296,315,333,348,364,381,396,411,427,442,455,468,478,490,504,514,521]}


def observe(distance, tolerance, radius):
    rows=[]
    for y in range(distance.shape[0]):
        p=(500.5-y)/1.314
        if not (80<=p<=140 or 145<=p<=225):
            continue
        centers={k:np.interp(p,PRESSURE,x) for k,x in GUIDES.items()}
        left,right=centers["wet_left"],centers["wet_right"]
        if min(right-left, *(abs(w-centers[d]) for w in (left,right)
                              for d in ("dry_left","dry_right"))) <= 2*radius+1:
            continue
        found=[]
        for center in (left,right):
            x0=round(center)
            xs=np.arange(x0-radius,x0+radius+1)
            hits=xs[distance[y,xs]<=tolerance]
            if len(hits)==0 or np.any(np.diff(hits)>2):
                break
            found.append(float(np.median(hits)))
        if len(found)==2:
            rows.append([tolerance,radius,y,p,*found,(found[1]-found[0])/1.22])
    return rows


def main():
    src=Path(sys.argv[1])
    if hashlib.sha256(src.read_bytes()).hexdigest()!="fcd01fd36a6780c8362c8952c45ada324ca758589489119465a752be7e09e226":
        raise ValueError("Expected the native Figure 3 JPEG from the Utrecht paper")
    panel=np.asarray(Image.open(src).crop((1050,525,2155,1139)),dtype=float)
    distance=np.linalg.norm(panel-[129,130,5],axis=2)
    with open('wet_width_rows.csv','w') as f:
        w=csv.writer(f);w.writerow(['tolerance','radius_px','pixel_y','effective_mpa','left_px','right_px','width_um'])
        for tolerance,radius in product((35,55,75),(2,3,4)):
            w.writerows(observe(distance,tolerance,radius))


if __name__=='__main__':
    main()
