# Trim SI Fig. S5: drop old panels (a,b) (moved to main-text Fig. 6(a,b));
# keep old (c,d,e,f) pixel-identical and re-letter them (a,b,c,d) in 2x2 layout.
import os, numpy as np, matplotlib; matplotlib.use('Agg')
_H=os.path.dirname(os.path.abspath(__file__)); _O=os.path.join(_H,'output'); os.makedirs(_O,exist_ok=True)
import matplotlib.pyplot as plt
from PIL import Image
src=Image.open(os.path.join(_O,'figs5_original_6panel.png')).convert('RGB')
A=np.array(src)
SP={'c':(3831,5083,268,1476),'d':(413,1665,2019,3227),'e':(2122,3374,2019,3227),'f':(3831,5083,2019,3227)}
# original panel letters: (a) and (b) top row, (d),(e),(f) bottom row. letter boxes measured:
LET_TOP=(90,245); LET_BOT=(1840,1995)
def tile(k):
    L,R,T,B=SP[k]
    y0,y1=(80,1785) if k in 'c' else (1800,3560)
    return (L,R,T,B,y0,y1)
# left extent per column: include y labels; right extent includes right spine + pad
def letter_box(k):
    L=SP[k][0]; yr=LET_TOP if k=='c' else LET_BOT
    return (L-260,L+5,yr[0],yr[1])
# erase old letters
for k in 'cdef':
    x0,x1,y0,y1=letter_box(k); A[y0:y1,x0:x1]=255
# content extents (after erasing letters)
dark=(A.sum(2)<600)
def ext(k):
    L,R,T,B=SP[k]
    y0,y1=(80,1785) if k=='c' else (1800,3560)
    # restrict x search to this column: midpoints between columns
    cols={'c':(3420,5184),'d':(0,1710),'e':(1710,3420),'f':(3420,5184)}[k]
    s=dark[y0:y1,cols[0]:cols[1]]; ys,xs=np.nonzero(s)
    return cols[0]+xs.min(), cols[0]+xs.max(), y0+ys.min(), y0+ys.max()
E={k:ext(k) for k in 'cdef'}
for k in 'cdef': print(k,E[k])
PAD=40
TOPPAD=170
# column widths and row heights in offsets relative to left/top spine
def loff(k): return SP[k][0]-E[k][0]
def roff(k): return E[k][1]-SP[k][0]
def toff(k): return SP[k][2]-E[k][2]
def boff(k): return E[k][3]-SP[k][2]
layout=[['c','d'],['e','f']]
colL=[max(loff(r[0]) for r in layout) for r in range(2)]
colR=[max(roff(r[0]) for r in layout) for r in range(2)]
rowT=[max(toff(k) for k in row) for row in layout]
rowB=[max(boff(k) for k in row) for row in layout]
GAPX=120; GAPY=90
colW=[colL[i]+colR[i]+1 for i in range(2)]
rowH=[rowT[i]+rowB[i]+1 for i in range(2)]
W=2*PAD+sum(colW)+GAPX; H=2*PAD+TOPPAD+sum(rowH)+GAPY
out=np.full((H,W,3),255,np.uint8)
newlab={}
for i,row in enumerate(layout):
    for j,k in enumerate(row):
        L,R,T,B=SP[k]
        x0=E[k][0]; y0=E[k][2]
        ox=PAD+(colW[0]+GAPX if j else 0)+colL[j]-loff(k)
        oy=PAD+TOPPAD+(rowH[0]+GAPY if i else 0)+rowT[i]-toff(k)
        xe=E[k][1]; ye=E[k][3]
        out[oy:oy+ye-y0+1, ox:ox+xe-x0+1]=A[y0:ye+1,x0:xe+1]
        # new letter position: right edge aligned to left spine minus gap as original (~33 px), baseline
        newlab[k]=(ox+(L-x0), oy+(T-y0), oy)
Image.fromarray(out).save(os.path.join(_O,'base.png'))
# draw new letters with matplotlib, matching original letter style (bold serif, ~13.5pt*... )
S=720  # source dpi
fig=plt.figure(figsize=(W/S,H/S),dpi=S)
labels={'c':'(a)','d':'(b)','e':'(c)','f':'(d)'}
for k,(xl,yt,oy) in newlab.items():
    fig.text((xl-33-(25 if k=='c' else 0))/W, 1-(yt+8)/H, labels[k], fontsize=13.5*7.2*72/510, fontname='cmb10', va='bottom', ha='right', color='k')
fig.figimage(out, xo=0, yo=0)
fig.savefig(os.path.join(_O,'figs5.png'),dpi=S)
fig.savefig(os.path.join(_O,'figs5.pdf'))
print('size',W,H)
