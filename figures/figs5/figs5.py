import os as _os
_H=_os.path.dirname(_os.path.abspath(__file__))
_WSD=_os.path.normpath(_os.path.join(_H,'..','..','data','shared','ws'))
_O=_os.path.normpath(_os.path.join(_H,'output')); _os.makedirs(_O,exist_ok=True)
_os.chdir(_WSD+'/fig4_alldata/v53/figs5')
# v53 (2026-12-10 EST) copy of editor_appeal_20261125/regen/s6/figs6_base_y5.py (current SI Fig. S5): onsets, onset markers, Hill refits, Pe* and Pe_c band from v53.
# Pe* (panel c dotted line): ln-Pe interpolation of <Uc>_Y/k_BT crossing 1 between Pe=3 and 5
# (variant_i Pe_star_interp = 3.9496, labelled 3.9). This is a data crossing, not Pe_c
# (Pec_interp = 4.24 ± 0.19) and not the thermal-contact-form crossing U_eq_kT_at_Pe = 4.23.
# Onset quantities: yue_switch / editor_appeal y5_wiese_summary.json variant_i.
import numpy as np, pandas as pd, json, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({"font.family":"serif","font.serif":["cmr10"],"mathtext.fontset":"cm","axes.formatter.use_mathtext":True,"axes.unicode_minus":True,"font.size":9,"axes.labelsize":11,"xtick.labelsize":8.5,"ytick.labelsize":8.5,
 "axes.linewidth":0.8,"xtick.direction":"in","ytick.direction":"in","xtick.top":True,"ytick.right":True,"xtick.minor.visible":True,"ytick.minor.visible":True,"pdf.fonttype":42})
ST={0:("o","#08519c"),1:("v","#00a6a6"),3:("p","#e7298a"),5:("s","#2ca02c"),10:("D","#a50f15"),15:("^","#ff7f0e")}
_Q=json.load(open(_WSD+'/fig4_alldata/v53/fit_v3_W_hybtie.json'))['q'];DG53=dict(zip((0,1,3,5,10,15),_Q['DG']))
S=pd.read_csv('per_state.csv'); S=S[(S.n>=20)&(S.Pe<=15)]
R=pd.read_csv(_WSD+'/fig4_alldata/v53/onset_wiese_v53/onset_y0_wiese.csv'); H=json.load(open('hill_y0_v53.json')); DY=json.load(open('dyn_arrest_hill.json'))
DS=pd.read_csv('dyn_per_state.csv'); TH=pd.read_csv('dyn_arrest_threshold.csv')
_lo,_hi=json.load(open(_WSD+'/fig4_alldata/v53/derive_v3_W.json'))['hybtie']['band'];PEC,PECE=(_lo+_hi)/2,(_hi-_lo)/2  # Pe_c band as in main-text Fig. 5(f)
import numpy as _np
_U={str(int(p)):v for p,v in R[R.q=='Uc_kT'][['Pe','val']].values};PST=float(3*_np.exp(_np.log(5/3)*(1-_U['3'])/(_U['5']-_U['3'])))
print('PST',PST)
fig,ax=plt.subplots(2,3,figsize=(7.2,5.0)); ax=ax.ravel()
def hill(P,a,b,c): return a+b*P**2/(P**2+c**2)
# (a) Uc/kT vs x
for k,q in [(0,'Uc_kT'),(1,'Z')]:
    a=ax[k]
    for p,(m,c) in ST.items():
        s=S[S.Pe==p]; a.errorbar(s.x,s[q],yerr=s[q+'_se'],fmt=m,ms=4.2,mfc='white',mec=c,mew=0.9,ecolor=c,elinewidth=0.6,ls='-',lw=0.6,color=c,zorder=3)
        r=R[(R.q==q)&(R.Pe==p)].iloc[0]
        # onset point: x_Y = Delta phi(Pe) at Lambda=<Lambda>
        xY=DG53[p]
        a.plot(xY,r.val,marker=m,ms=8.5,mfc=c,mec='k',mew=0.6,ls='none',zorder=5)
    a.axvline(0,color='0.5',lw=0.6,ls=':')
    a.set_xlabel(r'$x=\phi-\phi_J^{\mathrm{ath}}(\Lambda)$')
ax[0].set_yscale('log'); ax[0].set_ylim(0.42,6); ax[0].axhline(1,color='k',lw=0.7,ls='--'); ax[0].set_ylabel(r'$\langle U_c\rangle/k_BT$')
ax[0].axhline(0.5,color='0.6',lw=0.6,ls='-.'); ax[0].text(0.058,0.515,r'$\langle U_c\rangle=k_BT/2$',fontsize=7,color='0.4',va='bottom',ha='right')
ax[0].text(0.003,0.80,'thermal contacts',fontsize=7,va='top',ha='left'); ax[0].text(-0.004,1.25,'compressed contacts',fontsize=7,va='bottom',ha='right')
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
for a_ in ():
    a_.yaxis.set_major_locator(FixedLocator([0.5,1,2,5])); a_.yaxis.set_major_formatter(FixedFormatter(['0.5','1','2','5'])); a_.yaxis.set_minor_formatter(NullFormatter())
ax[1].axhline(6,color='k',lw=0.7,ls='--'); ax[1].text(-0.074,6.1,r'$Z_{\mathrm{iso}}=2d=6$',fontsize=7,va='bottom'); ax[1].set_ylabel(r'$Z$'); ax[1].set_ylim(0.6,7.2)
ax[1].legend(handles=[Line2D([],[],ls='none',marker=m,ms=5,mfc='white',mec=c,mew=0.9,label=rf'$\mathrm{{Pe}}={p}$') for p,(m,c) in ST.items()]+[Line2D([],[],ls='none',marker='o',ms=7,mfc='0.5',mec='k',label=r'onset $\phi=\phi_G$')],fontsize=6.3,frameon=False,loc='upper left',bbox_to_anchor=(0.0,0.79),ncol=2,handletextpad=0.2,columnspacing=0.6,labelspacing=0.25)
# (c) onset Uc vs Pe
pg=np.linspace(0,16,200)
a=ax[2]; r=R[R.q=='Uc_kT']
a.axvspan(PEC-PECE,PEC+PECE,color='#6a3d9a',alpha=0.12,lw=0)
for p,(m,c) in ST.items():
    rr=r[r.Pe==p].iloc[0]; a.errorbar(p,rr.val,yerr=rr.err,fmt=m,ms=5.5,mfc=c if not rr.extrap else 'white',mec=c,mew=1,ecolor=c,capsize=2,zorder=4)
a.axhline(1,color='k',lw=0.7,ls='--'); a.set_yscale('log'); a.set_xlabel(r'$\mathrm{Pe}$'); a.set_ylabel(r'$\langle U_c\rangle_Y/k_BT$')
a.axvline(PST,color='k',lw=0.7,ls=':'); a.text(PST-0.3,3.9,rf'$\mathrm{{Pe}}^\ast={PST:.1f}$',fontsize=7,ha='right')
a.text(5.9,0.47,r'$\mathrm{Pe}_c$',fontsize=7,color='#6a3d9a',ha='left')
a.set_ylim(0.42,5)
# (d) Z_Y/6 and contact-free fraction n0 vs Pe
a=ax[3]; a.axvspan(PEC-PECE,PEC+PECE,color='#6a3d9a',alpha=0.12,lw=0)
for q,sc,mk,col,lab in [('Z',1/6,'o','#08519c',r'$Z_Y/Z_{\mathrm{iso}}$'),('zero_contact_frac',1,'s','#a50f15',r'$n_{0,Y}$')]:
    r=R[R.q==q]; a.errorbar(r.Pe,r.val*sc,yerr=r.err*sc,fmt=mk,ms=5,mfc=col,mec=col,ecolor=col,capsize=2,ls='none',label=lab,zorder=4)
    h=H[q]; a.plot(pg,hill(pg,h['Q0'],h['Q1'],h['Pec'])*sc,color=col,lw=1.1)
    a.text(15.5,hill(15,h['Q0'],h['Q1'],h['Pec'])*sc+(-0.12 if q=='Z' else 0.05),rf"$\mathrm{{Pe}}_c'={h['Pec']:.1f}$",color=col,fontsize=7,ha='right')
a.set_xlabel(r'$\mathrm{Pe}$'); a.set_ylim(0,1.05); a.legend(fontsize=7.5,frameon=False,loc='center right')
# (e) MSD at fixed phi=0.69
a=ax[4]; tau=1/(3e-4)
for p,(m,c) in ST.items():
    s=DS[(DS.Pe==p)&np.isclose(DS.phi,0.69)].sort_values('tlab')
    if len(s)==0: continue
    a.errorbar(10.0**s.tlab,s.msd,yerr=s.msd_se,fmt=m+'-',ms=4,mfc='white',mec=c,color=c,mew=0.9,lw=0.9,ecolor=c,label=rf'$\mathrm{{Pe}}={p}$')
a.set_xscale('log'); a.set_yscale('log'); a.axvline(tau,color='0.4',lw=0.7,ls=':'); a.text(tau*0.85,4e-3,r'$\tau_R=D_r^{-1}$',fontsize=7,color='0.3',ha='right')
a.set_xlabel(r'$t$'); a.set_ylabel(r'$\langle\Delta r_{\mathrm{na}}^2(t)\rangle$'); a.text(0.04,0.95,r'$\phi=0.69$',transform=a.transAxes,va='top',fontsize=8)
a.legend(fontsize=6.3,frameon=False,loc='upper left',bbox_to_anchor=(0,0.9),handletextpad=0.2,labelspacing=0.2)
# (f) dynamical arrest shift vs Pe
a=ax[5]; a.axvspan(PEC-PECE,PEC+PECE,color='#6a3d9a',alpha=0.12,lw=0)
DPHI=dict(DG53)
pe=np.array(sorted(DPHI)); a.plot(pe,[DPHI[p]-DPHI[0] for p in pe],ls='none',marker='*',ms=6.5,mfc='0.6',mec='0.3',label=r'$\Delta\phi_G-\Delta\phi_G(0)$ (yield stresses)',zorder=3)
for key,mk,col in [('Fs05_t5','o','#08519c'),('Fs_t4','D','#e7298a')]:
    t=TH[TH.metric==key.split('_t')[0]]; t=t[t.t==10**int(key[-1])]
    a.errorbar(t.Pe,t.dx_dyn,yerr=t.dx_dyn_err,fmt=mk,ms=4.5,mfc='white',mec=col,mew=1,ecolor=col,capsize=2,ls='none',label=r'$\Delta x_{\mathrm{dyn}}$: $'+DY[key]['label']+'$',zorder=4)
    b,c=DY[key]['Dmax'][0],DY[key]['Pec'][0]; a.plot(pg,b*pg**2/(pg**2+c**2),color=col,lw=1.1)
    a.text(8.6,0.040 if key=='Fs05_t5' else 0.026,rf"$\mathrm{{Pe}}_c'={c:.1f}\pm{DY[key]['Pec'][1]:.1f}$",color=col,fontsize=7,ha='left')  # v37: both labels below the curves, clear of the stars
a.set_xlabel(r'$\mathrm{Pe}$'); a.set_ylabel(r'shift relative to $\mathrm{Pe}=0$'); a.legend(fontsize=6,frameon=False,loc='upper left',labelspacing=0.25,handletextpad=0.2)
a.set_ylim(-0.01,0.155)
for a_ in (ax[0],ax[2]):
    a_.yaxis.set_major_locator(FixedLocator([0.5,1,2,5])); a_.yaxis.set_major_formatter(FixedFormatter(['0.5','1','2','5'])); a_.yaxis.set_minor_formatter(NullFormatter())
for a_ in (ax[2],ax[3],ax[5]): a_.set_xticks([0,5,10,15])
for i,a_ in enumerate(ax): a_.text(-0.02,1.03,f"({'abcdef'[i]})",transform=a_.transAxes,fontsize=13.5*7.2*72/510,fontname='cmb10',va='bottom',ha='right',color='k')
fig.tight_layout(w_pad=0.8,h_pad=0.8)
fig.savefig(_O+'/figs5.png',dpi=720); fig.savefig(_O+'/figs5.pdf')
