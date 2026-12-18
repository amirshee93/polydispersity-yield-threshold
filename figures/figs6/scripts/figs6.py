import os as _os
_H=_os.path.dirname(_os.path.abspath(__file__))
_WSD=_os.path.normpath(_os.path.join(_H,'..','..','..','data','shared','ws'))
_O=_os.path.normpath(_os.path.join(_H,'..','regen')); _os.makedirs(_O,exist_ok=True)
# v53 copy of editor_appeal_20261125/regen/s7/figs7_y5.py (current SI Fig. S6), onset updated to v53.
# v38 (2026-11-21): model A threshold; otherwise figs8_v37.py
import json,numpy as np,pandas as pd,matplotlib as mpl;mpl.use('Agg');import matplotlib.pyplot as plt
from matplotlib.lines import Line2D;from scipy.optimize import curve_fit;from matplotlib.ticker import NullFormatter
mpl.rcParams.update({'font.family':'serif','font.serif':['cmr10'],'mathtext.fontset':'cm','axes.formatter.use_mathtext':True,'axes.unicode_minus':False,'font.size':9})
_N=json.load(open(_WSD+'/fig4_alldata/v53/fit_v3_W_hybtie.json'))['q'];D10=_N['DG'][4];K=0.0  # v53 (2026-12-10 EST): Pe=10 onset of the v53 Eq. (2) fit (no size slope)
ath=lambda l:0.6359+0.070*l;thr=lambda L:D10+K*(L-0.366)
A=pd.read_csv(_WSD+'/fig2fit/isostatic_table.csv');m=A.sys=='active';A.loc[m,'x']=A.phi[m]-ath(A.Lam[m])-thr(A.Lam[m])
d_=A[m&A.zbb_nr.notna()];P,C=curve_fit(lambda x,a,x0,b:6+a*np.clip(x-x0,1e-12,None)**b,d_.x,d_.zbb_nr,p0=[26,0,0.88],maxfev=100000)
out=dict(active_fit=dict(a=P[0],xiso=P[1],b=P[2],err=np.sqrt(np.diag(C)).tolist(),n=len(d_)))
fig=plt.figure(figsize=(7.083,5.361));gs=fig.add_gridspec(2,3,width_ratios=[1,1,0.045],left=0.075,right=0.93,bottom=0.075,top=0.955,wspace=0.3,hspace=0.38)
axs=[fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])];cax=fig.add_subplot(gs[1,2])
phis=sorted(A.phi.unique());cm=plt.cm.viridis;col={p:cm(i/(len(phis)-1)) for i,p in enumerate(phis)}
for k,f in enumerate(['passive','active']):
    s=A[A.sys==f];ax=axs[k]
    for p in sorted(s.phi.unique()):
        q=s[s.phi==p];ax.plot(q.x,q.ztot,'o',ms=3.2,mfc='none',c=col[p],mew=0.8);ax.plot(q.x,q.zbb_nr,'s',ms=3.2,c=col[p])
    if f=='active':
        xx=np.linspace(0,s.x.max()-P[1],100);ax.plot(xx+P[1],6+P[0]*xx**P[2],'k-',lw=1.2)
    else:
        x0=0.036;dd=s[s.zbb_nr.notna()];X=np.clip(dd.x-x0,0,None)**0.88;mm=X>0
        Af=np.sum((dd.zbb_nr[mm]-6)*X[mm])/np.sum(X[mm]**2);xp=np.linspace(x0,s.x.max(),100)
        ax.plot(xp,6+Af*(xp-x0)**0.88,'k-',lw=1.2);ax.axvline(x0,ls='-.',c='gray',lw=1)
    ax.axhline(6,ls='--',c='k',lw=1);ax.axvline(0,ls=':',c='k',lw=1)
    ax.set_xlabel(r'$\phi-\phi_J^{\mathrm{ath}}(\Lambda)$' if k==0 else r'$\phi-\phi_G(\Lambda)$');ax.set_ylabel(r'$z_{\mathrm{tot}},\ z^{\mathrm{C}}_{\mathrm{bb}}$')
    ax.set_title(['passive, Pe = 0','active, Pe = 10'][k],fontsize=9.5)
h=[Line2D([],[],ls='',marker='s',ms=4,c=col[p],label=r'$\phi=%.2f$'%p) for p in phis]
h2=[Line2D([],[],ls='',marker='o',mfc='none',c='gray',label=r'$z_{\mathrm{tot}}$'),Line2D([],[],ls='',marker='s',c='gray',label=r'$z^{\mathrm{C}}_{\mathrm{bb}}$')]
axs[0].legend(handles=h,fontsize=6.5,ncol=2,loc='upper left');axs[1].legend(handles=h2,fontsize=7.5,loc='upper left')
W=_WSD+'/zscaling_20261115/';q=pd.read_csv(W+'quench_merged.csv');FJ=json.load(open(W+'fits.json'));lo,hi=q.Lam.min(),q.Lam.max()
for k,Pe in enumerate([0,10]):
    ax=axs[2+k];per=pd.read_csv(W+f'permix_Pe{Pe}.csv');j=q[(q.Pe==Pe)&q.jam].merge(per[['alpha','beta','phic_p']],left_on=['alpha','b3'],right_on=['alpha','beta'])
    s=j.groupby(['alpha','b3','phi']).agg(z=('zbb_C','mean'),pc=('phic_p','first'),L=('Lam','first')).reset_index();s['dx']=s.phi-s.pc;s=s[(s.dx>0)&(s.z>6)]
    ax.scatter(s.dx,s.z-6,c=s.L,cmap=cm,vmin=lo,vmax=hi,s=11,edgecolor='k',lw=.3,zorder=3)
    xx=np.logspace(-3.3,np.log10(0.07),50);c=np.exp(np.median(np.log((s.z-6)/s.dx**.5)));ax.plot(xx,c*xx**.5,'k--',lw=1.1,label=r'slope $1/2$')
    if Pe==10:
        dY=float(np.median(ath(per.Lam)+thr(per.Lam)-per.phic_p));out['median_phiY_minus_phic']=dY;ax.axvline(dY,c='C3',ls=':',lw=1.3,label=r'$\phi_G-\phi_c$')
    ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel(r'$\phi-\phi_c$');ax.set_ylabel(r'$Z_{\mathrm{bb}}-Z_c$,  $Z_c=2d=6$')
    ax.set_title(['passive, Pe = 0','active, Pe = 10'][k]+r', quenched to $k_BT=0$',fontsize=9.5);ax.legend(loc='lower right',fontsize=7.5,frameon=False)
    ax.set_yticks([0.2,0.5,1,2]);ax.set_yticklabels(['0.2','0.5','1','2']);ax.yaxis.set_minor_formatter(NullFormatter());ax.set_ylim(0.12,3);ax.set_xlim(2e-4,0.1)
    ins=ax.inset_axes([0.13,0.62,0.3,0.3]);jj=j[j.zbb_C>6];ins.loglog(jj.p_q,jj.zbb_C-6,'.',ms=1.2,c='gray')
    pp=np.logspace(np.log10(jj.p_q.min()),np.log10(jj.p_q.max()),20);b=FJ[f'Pe{Pe}_p6']['p'];ins.plot(pp,b[0]*pp**.5,'k--',lw=1)
    ins.set_xlabel(r'$p$',fontsize=7,labelpad=0);ins.set_ylabel(r'$Z_{\mathrm{bb}}-6$',fontsize=7,labelpad=0);ins.tick_params(labelsize=6);ins.yaxis.set_minor_formatter(NullFormatter())
sm=plt.cm.ScalarMappable(cmap=cm,norm=plt.Normalize(lo,hi));cb=fig.colorbar(sm,cax=cax);cb.set_label(r'$\Lambda$',rotation=0,labelpad=8)
for a_,l in zip(axs,'abcd'): a_.text(-0.16,1.03,f'({l})',transform=a_.transAxes,fontsize=12.5,fontname='cmb10',va='bottom',ha='left')
fig.savefig(_O+'/figs6.png',dpi=720);fig.savefig(_O+'/figs6.pdf');print(json.dumps(out,default=float))
