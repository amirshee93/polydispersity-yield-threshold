"""Yue (Ikeda-Berthier-Sollich) crossover form fitted to the v38 five-rate yield-stress set (preview 2026-11-24 EST).
sigma_Y = kT (phi-phi_G)_+^a / [ (phi_J-phi)_+^d + s^d ] + c_J (phi-phi_J)_+^ap ,  kT=1e-4.
Written in x = phi - phi_J^ath(Lam): onsets DG(Pe), DJ(Pe); optional Lambda slope b (active only, or all Pe).
Same data and hybrid likelihood as the unified-law refit (fitredo_20261122/refit.py, additive_refit.py)."""
import os, numpy as np,pandas as pd,json,warnings;warnings.simplefilter('ignore')
from scipy.optimize import minimize
LREF=0.366;KT=1e-4;PES=(0,1,3,5,10,15);APW=1.04
ath=lambda L:0.6359+0.070*L
def load(Y=None):
    if Y is None: Y=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','fig4_alldata','v52','yield_v52.csv'))
    Y=Y.copy();Y['x']=Y.phi-ath(Y.Lam)
    Y=Y[~((Y.Pe==0)&(Y.phi<=0.595)&Y.glass&(Y.sigmaY/Y.err<1))]
    return Y
def arrays(Y):
    G=Y[Y.glass];return {p:tuple(G[G.Pe==p][c].values.astype(float) for c in ['x','Lam','sigmaY','err']) for p in PES}
def pred(u,DG,DJ,ls,a,d,lc,ap,kT=KT):
    s=np.exp(ls);g=np.clip(u-DG,0,None);j=np.clip(DJ-u,0,None)
    return kT*g**a/(j**d+s**d)+np.exp(lc)*np.clip(u-DJ,0,None)**ap
def res(m,s,e):
    with np.errstate(all='ignore'): return np.where(m>0,(np.log(s)-np.log(np.clip(m,1e-300,None)))/(e/s),s/e)
def shift(p,L,b,bmode):
    if bmode=='none' or (bmode=='active' and p==0): return 0.0
    return b*(L-LREF)
def fit_pe(q,glob,p,bmode,ret=False):
    x,L,s,e=q;ls,a,d,lc,ap,b=glob;u=x-shift(p,L,b,bmode);edge=u.min()
    gG=np.arange(edge-0.045,edge+0.012,0.001);gJ=np.arange(-0.07,0.12,0.002)
    best=(np.inf,None)
    for DG in gG:
        M=pred(u[None,:],DG,gJ[:,None],ls,a,d,lc,ap);c=(res(M,s[None,:],e[None,:])**2).sum(1);i=int(np.argmin(c))
        if c[i]<best[0]: best=(c[i],(DG,gJ[i]))
    f=lambda z:float((res(pred(u,z[0],z[1],ls,a,d,lc,ap),s,e)**2).sum())
    r=minimize(f,best[1],method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-6,maxiter=2000))
    z,c=(r.x,r.fun) if r.fun<best[0] else (np.array(best[1]),best[0])
    if ret: return dict(DG=float(z[0]),DJ=float(z[1]),chi2=float(c),n=len(x),edge=float(edge),gridG=[float(gG[0]),float(gG[-1])],
                        n_below=int((u<=min(z)).sum()),interior=bool(z[0]-gG[0]>0.003 and gG[-1]-z[0]>0.002))
    return c
def unpack(v,cfg):
    v=list(v);ls,a,d,lc=v[:4];k=4
    ap=v[k] if cfg.get('apfree') else APW;k+=cfg.get('apfree',0)
    b=v[k] if cfg['bmode']!='none' else 0.0
    if cfg.get('dfix') is not None: d=cfg['dfix']
    return (ls,a,d,lc,ap,b)
def total(v,Q,cfg,ret=False):
    glob=unpack(v,cfg)
    if glob[1]<=0.05 or glob[2]<=0.05 or glob[1]>8 or glob[2]>8 or glob[4]<0.3 or glob[4]>4: return 1e12
    if ret: return {p:fit_pe(Q[p],glob,p,cfg['bmode'],True) for p in PES}
    return float(sum(fit_pe(Q[p],glob,p,cfg['bmode']) for p in PES))
def fit(Q,cfg,starts=None,maxiter=400):
    if starts is None:
        starts=[[np.log(0.02),1.0,1.0,np.log(0.03)],[np.log(0.05),1.5,1.0,np.log(0.03)],[np.log(0.01),0.7,1.5,np.log(0.03)],[np.log(0.03),2.0,2.0,np.log(0.05)]]
        extra=([APW] if cfg.get('apfree') else [])+([0.029] if cfg['bmode']!='none' else [])
        starts=[s+extra for s in starts]
    best=None
    for s0 in starts:
        r=minimize(total,s0,args=(Q,cfg),method='Nelder-Mead',options=dict(maxiter=maxiter,xatol=1e-4,fatol=1e-3))
        if best is None or r.fun<best.fun: best=r
    r=minimize(total,best.x,args=(Q,cfg),method='Nelder-Mead',options=dict(maxiter=maxiter,xatol=1e-5,fatol=1e-4))
    if r.fun<best.fun: best=r
    glob=unpack(best.x,cfg);per=total(best.x,Q,cfg,True)
    return dict(cfg=cfg,v=[float(t) for t in best.x],s=float(np.exp(glob[0])),alpha=float(glob[1]),delta=float(glob[2]),cJ=float(np.exp(glob[3])),
                alphap=float(glob[4]),b=float(glob[5]),chi2=float(best.fun),Pe={str(p):per[p] for p in PES})
