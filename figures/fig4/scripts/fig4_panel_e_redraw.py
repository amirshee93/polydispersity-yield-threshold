import os as _os
# Panel (e) (sigma_Y vs Lambda) is redrawn with the data points only, as in the submitted figure.
_H=_os.path.dirname(_os.path.abspath(__file__))
_WSD=_os.path.normpath(_os.path.join(_H,'..','..','..','data','shared','ws'))
_O=_os.path.normpath(_os.path.join(_H,'..','regen')); _os.makedirs(_O,exist_ok=True)
# v53 (2026-12-10 EST): redraw the interior of main-text Fig. 3(e) (sigma_Y vs Lambda) with the v53 Eq. (2) curves.
# Frame, ticks and labels of the uploaded fig3.png are kept; only the colored content inside the frame is replaced.
import json,numpy as np,pandas as pd,matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
SRC=_WSD+'/overleaf_20261210/fig3.png'; OUT=_O+'/fig4.png'
X0,X1,Y0,Y1=6426,8163,265,1934        # outer frame box (pixels)
XL=(0.3-(6796-6429)/5250,0.5+(8160.5-7846)/5250); YL=(10**(-5-(1931-1621)/594),10**(-3+(433-268)/594))
ath=lambda l:0.6359+0.070*l
q=json.load(open(_WSD+'/fig4_alldata/v53/fit_v3_W_hybtie.json'))['q']; P=dict(zip([0,1,3,5,10,15],range(6)))
def sY(phi,L,pe):
    i=P[pe]; x=phi-ath(L); DG,DJ,a,cJ=q['DG'][i],q['DJ'][i],q['a'][i],q['cJ'][i]
    g=1e-4*np.clip(x-DG,0,None)**a/(np.clip(DJ-x,0,None)**q['d']+q['s']**q['d']); return g+cJ*np.clip(x-DJ,0,None)**1.04
Y=pd.read_csv(_WSD+'/fig4_alldata/v52/yield_v52.csv'); Y=Y[Y.glass&~Y.xgrid]
C={(0,0.64):'#7fb3e0',(0,0.65):'#1f77b4',(10,0.70):'#f08a8a',(10,0.71):'#d62728'}; MK={0.64:'s',0.65:'o',0.70:'s',0.71:'o'}
im=np.array(Image.open(SRC).convert('RGB')).astype(int)
reg=im[Y0+7:Y1-7,X0+7:X1-7]; mx=reg.max(2); mn=reg.min(2)
reg[(mx-mn)>0]=255; im[Y0+7:Y1-7,X0+7:X1-7]=reg
W,H=X1-X0+1,Y1-Y0+1; D=1000
fig=plt.figure(figsize=(W/D,H/D),dpi=D); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_yscale('log'); ax.axis('off')
LL=np.linspace(0.2,0.6,2001)
for (pe,ph),c in C.items():
    d=Y[(Y.Pe==pe)&np.isclose(Y.phi,ph)]
    ax.plot(d.Lam,d.sigmaY,MK[ph],ms=57*72/D,color=c,mec='none',zorder=3,clip_on=True)
    s=sY(ph,LL,pe); s[s<=0]=np.nan
    pass  # submitted version shows the data only
    print(pe,ph,len(d),'Lam range',round(d.Lam.min(),3),round(d.Lam.max(),3),'zero of curve at Lam', round(float(LL[np.where(np.isfinite(s))[0].max()]),3) if np.isfinite(s).any() else None)
fig.savefig(_O+'/_f3e_layer.png',dpi=D,transparent=True)
L=np.array(Image.open(_O+'/_f3e_layer.png').convert('RGBA')).astype(float); print(L.shape,(H,W))
L=L[:H,:W]; a=L[...,3:4]/255; inner=np.zeros((H,W,1)); inner[7:-7,7:-7]=1; a=a*inner
patch=im[Y0:Y1+1,X0:X1+1].astype(float); im[Y0:Y1+1,X0:X1+1]=(patch*(1-a)+L[...,:3]*a).round().astype(int)
Image.fromarray(im.astype(np.uint8)).save(OUT); print('wrote',OUT)
