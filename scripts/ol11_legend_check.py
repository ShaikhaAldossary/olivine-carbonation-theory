"""Check the 75–100 h paired result directly from the native Figure 4 JPEG.
Use pdfimages -f 8 -l 8 -j LIU_PDF native and pass native-001.jpg.
"""
import hashlib
import json
import math
import sys
import numpy as np
from PIL import Image
from pathlib import Path

path = Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest() == '6b05f697da13d3fe58d8fc176ca72105e86e32eebd90ae3e91b178d7cb9a5426'
pixels = np.asarray(Image.open(path).convert('RGB'), dtype=float)
ink = np.median(pixels[365:367,540:579,:],axis=(0,1))
dist = np.linalg.norm(pixels-ink,axis=2)
results = []
for threshold in (25,40,55):
    paired = []
    for x in range(463,502):
        time = (x-346.5)/1.552
        if not 75 <= time < 100:
            continue
        # Search the full positive strain and permeability scale, without a
        # trace guide. The legend is outside both searched ordinate ranges.
        picks = []
        for top,bottom in ((38,206),(426,739)):
            y = np.flatnonzero(dist[top:bottom,x] <= threshold) + top
            if len(y)<2 or y[-1]-y[0]>14 or np.any(np.diff(y)>2):
                break
            picks.append(float(np.median(y)))
        if len(picks)==2:
            strain = (205.5-picks[0])/207.5
            logk = -15+(426.5-picks[1])/51.9
            paired.append([(strain-.02)/.15,(math.log10(3.1e-17)-logk)/math.log10(1550)])
    assert len(paired)>20
    strain, logk = np.median(paired,axis=0)
    results.append(dict(rgb_distance=threshold,paired_columns=len(paired),
                        shortening_share=strain,log_permeability_loss_share=logk))
print(json.dumps(results,indent=2))
