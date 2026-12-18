# figs2.png for the SI update of 2026-12-15, from figs2_new.png (fig_reorg_20261214).
# Pixel edits only (the composite has no plotting script):
#  (1) panel (c): cell (alpha=0.8, beta=1.3) filled with the pale 'no resolved yield stress' colour of
#      main Fig. 2(d) (234,245,230); its sigma_Y,L HB fit fails the 5% relative-RMS criterion (relrms_L=0.0505).
#  (2) panels (e,f): absolute-value bars removed from the y label and from the two partial-stress legend entries.
from PIL import Image
import numpy as np
import os
_H=os.path.dirname(os.path.abspath(__file__)); src=os.path.join(_H,'..','regen','figs2_new.png')
A=np.asarray(Image.open(src).convert('RGB')).copy()
A[494:553,2466:2575]=(234,245,230); A[494,2465]=A[494,2462]
A[1194:1202,1150:1213]=255; A[1327:1335,1150:1213]=255
for x0,xl,xr in ((1868,1862,1915),(2688,2682,2735)):
    for y0,y1 in ((1468,1514),(1520,1566)):
        blk=A[y0:y1,x0:x0+40].copy(); A[y0:y1,xl:xr]=255
        # keep the right bar erased, paste sigma shifted left by 10 px
        A[y0:y1,x0-10:x0+30]=np.where(blk[:, :40]<255, blk[:, :40], 255)
Image.fromarray(A).save(os.path.join(_H,'..','regen','figs2.png'),dpi=(400,400))
