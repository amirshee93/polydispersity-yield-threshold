"""Per-mixture glass and jamming onset shifts for the 26 mixtures at Pe = 0, 1, 3, 5, 10, 15.
Glass onset: per-mixture phi_Y from ../data/figs9/phiY_per_mixture_allPe.csv
  (main-text Eq. (1) fitted to sigma_Y(phi) of that mixture with phi_Y free and the gap phi_J - phi_G fixed to the joint-fit value).
Jamming onset (Pe <= 5): Eq. (1) fitted to the same states with Delta phi_J free and Delta phi_G fixed at the per-mixture glass onset.
Pe >= 10: single merged onset, Delta phi_J = Delta phi_G.
Error: parametric bootstrap from the Herschel-Bulkley errors (300 draws, seed 11).
Data: yield_v52.csv (VACC-derived, five-rate, N=1000). Shape parameters fixed at the v53 joint fit (fit_v3_W_hybtie.json)."""
import os, json, numpy as np, pandas as pd
D=os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data'))
from scipy.optimize import least_squares
Y=pd.read_csv(os.path.join(D,'shared/ws/fig4_alldata/v52/yield_v52.csv'))
q=json.load(open(os.path.join(D,'shared/ws/fig4_alldata/v53/fit_v3_W_hybtie.json')))['q']
G=pd.read_csv(os.path.join(D,'figs9/phiY_per_mixture_allPe.csv'))
P=dict(zip([0,1,3,5,10,15],range(6))); ath=lambda L:0.6359+0.070*L
def model(pe,x,DG,DJ):
    i=P[pe]; a=q['a'][i]
    if pe>=10: return q['cJ'][i]*np.clip(x-DG,0,None)**a
    g=1e-4*np.clip(x-DG,0,None)**a/(np.clip(DJ-x,0,None)**q['d']+q['s']**q['d'])
    return g+q['cJ'][i]*np.clip(x-DJ,0,None)**1.04
rng=np.random.default_rng(11); rows=[]
for pe in [0,1,3,5,10,15]:
    i=P[pe]; y=Y[(Y.Pe==pe)&~Y.xgrid]
    for (a,b),d in y.groupby(['alpha','beta']):
        L=d.Lam.iloc[0]
        g=d[d.glass&(d.sigmaY>0)&(d.err>0)]
        if pe==0: g=g[~((g.phi<=0.595)&(g.sigmaY/g.err<1))]
        x=g.phi.values-ath(L); s=g.sigmaY.values; e=np.maximum(g.err.values,0.05*s)
        gg=G[(G.Pe==pe)&np.isclose(G.alpha,a)&np.isclose(G.beta,b)].iloc[0]
        DG=gg.phi_Y-ath(L)
        rec=dict(Pe=pe,alpha=a,beta=b,Lambda=L,n_yield=len(g),DG=DG,DG_err=gg.phi_Y_err)
        if pe>=10:
            rec.update(DJ=DG,DJ_err=gg.phi_Y_err)
        else:
            fit=lambda ss: least_squares(lambda p:(model(pe,x,DG,p[0])-ss)/e,[max(q['DJ'][i],DG+1e-3)],bounds=([-0.05],[0.2])).x[0]
            DJ=fit(s); bs=[fit(s+rng.normal(0,1,len(s))*e) for _ in range(300)]
            rec.update(DJ=DJ,DJ_err=float(np.std(bs)))
        rows.append(rec)
R=pd.DataFrame(rows); R.to_csv(os.path.join(D,'figs9/permix_onset_shifts.csv'),index=False)
print(R.groupby('Pe')[['DG','DJ']].agg(['mean','min','max']).round(4).to_string()); print(R.groupby('Pe')[['DG_err','DJ_err']].median().round(4))
