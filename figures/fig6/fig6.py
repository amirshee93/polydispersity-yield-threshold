"""New Fig. 6: (a,b) pre-shear <U_c>/k_BT, Z, Z_bb^C, and Z_bb^D master curves vs x; (c) Eqs. (2)-(4) vs k_BT_eff/k_BT."""
import os, json, numpy as np, pandas as pd
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from scipy.stats import norm
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter, LogLocator
from style import *
def PEL(p): return r'$\mathrm{Pe}='+str(p)+'$'
H=os.path.dirname(os.path.abspath(__file__))
WSD=os.path.normpath(os.path.join(H,"..","..","data","shared","ws"))
# ---------- data for (a,b): identical selection to figs5.py
S=pd.read_csv(WSD+"/fig4_alldata/v53/figs5/per_state.csv"); S=S[(S.n>=20)&(S.Pe<=15)].copy()
D=pd.read_csv(os.path.join(H,"..","..","data","fig6","fig6b_zbb_donev_102.csv"))
G=D.groupby(["Pe","phi"]).agg(
    Zbb_C=("Zbb_C","mean"), Zbb_C_se=("Zbb_C","sem"),
    Zbb_D=("Zbb_D_tol1.02","mean"), Zbb_D_se=("Zbb_D_tol1.02","sem"),
).reset_index()
S=S.merge(G, on=["Pe","phi"], how="left")
Rr=pd.read_csv(WSD+"/fig4_alldata/v53/onset_wiese_v53/onset_y0_wiese.csv")
Q=json.load(open(WSD+"/fig4_alldata/v53/fit_v3_W_hybtie.json"))["q"]; DG=dict(zip(PES,Q["DG"]))
DER=json.load(open(WSD+"/fig4_alldata/v53/derive_v3_W.json"))["hybtie"]; DGE=dict(zip(PES,DER["sd"]))

fig,ax=plt.subplots(1,3,figsize=(7.2,2.85))
for k,q in [(0,"Uc_kT"),(1,"Z")]:
    a=ax[k]
    for p in PES:
        m,c=ST[p]; s=S[S.Pe==p].sort_values("x")
        a.errorbar(s.x,s[q],yerr=s[q+"_se"],fmt=m,ms=4.2,mfc="white",mec=c,mew=0.9,ecolor=c,elinewidth=0.6,ls="-",lw=0.6,color=c,zorder=3)
        r=Rr[(Rr.q==q)&(Rr.Pe==p)].iloc[0]
        a.plot(DG[p],r.val,marker=m,ms=8.0,mfc=c,mec="k",mew=0.6,ls="none",zorder=5)
    a.set_xlabel(r"$x=\phi-\phi_J^{\mathrm{ath}}(\Lambda)$")

# Add Z_bb^C (grey filled, dashed) and Z_bb^D (black open, dotted) to panel (b)
a=ax[1]
for p in PES:
    m,c=ST[p]; s=S[S.Pe==p].sort_values("x")
    a.errorbar(s.x,s["Zbb_C"],yerr=s["Zbb_C_se"],fmt=m,ms=3.8,mfc="0.45",mec="0.3",mew=0.6,ecolor="0.45",elinewidth=0.55,ls="--",lw=0.8,color="0.4",zorder=3.2)
    a.errorbar(s.x,s["Zbb_D"],yerr=s["Zbb_D_se"],fmt=m,ms=3.8,mfc="white",mec="k",mew=0.75,ecolor="k",elinewidth=0.55,ls=":",lw=0.85,color="k",zorder=3.4)

a=ax[0]
a.set_yscale("log"); a.set_ylim(0.42,6); a.axhline(1,color="k",lw=0.7,ls="--"); a.set_ylabel(r"$\langle U_c\rangle/k_BT$")
M0=S.groupby("x").agg(U=("Uc_kT","mean"),Z=("Z","mean")).reset_index().sort_values("x")
a.plot([0,0],[0.42,float(np.interp(0.0,M0.x,M0.U))],color="0.5",lw=0.7,ls="--",zorder=2)
a.axhline(0.5,color="0.6",lw=0.6,ls="-.")
a.text(0.058,0.515,r"$\langle U_c\rangle=k_BT/2$",fontsize=7,color="0.4",va="bottom",ha="right")
a.text(-0.063,0.94,"thermal\ncontacts",fontsize=7,va="top",ha="left",linespacing=1.05); a.text(0.061,1.07,"compressed\ncontacts",fontsize=7,va="bottom",ha="right",linespacing=1.05)
handles_a = [Line2D([],[],ls="none",marker=ST[p][0],ms=4.5,mfc="white",mec=ST[p][1],mew=0.9,label=PEL(p)) for p in PES]
handles_a += [Line2D([],[],ls="none",marker="o",ms=6.0,mfc="0.5",mec="k",mew=0.6,label=r"onset $\phi_G$")]
a.legend(handles=handles_a,fontsize=6.3,frameon=False,loc="upper left",bbox_to_anchor=(0.0,1.0),ncol=1,handletextpad=0.3,labelspacing=0.22,borderaxespad=0.25)
a.yaxis.set_major_locator(FixedLocator([0.5,1,2,5])); a.yaxis.set_minor_formatter(NullFormatter())

a=ax[1]
a.set_ylabel(r"$Z,\,z_{\mathrm{bb}}^{\mathrm{C}},\,z_{\mathrm{bb}}^{\mathrm{D}}$")
a.set_ylim(-0.45,9.05)
a.set_yticks([0,2,4,6,8])
a.axhline(6,color="k",lw=0.7,ls="--"); a.text(-0.062,5.80,r"$Z_{\mathrm{iso}}=2d=6$",fontsize=7,va="top",ha="left")
a.axhline(3,color="0.4",lw=0.7,ls="--",zorder=2); a.text(-0.062,3.15,r"$Z_{\mathrm{iso}}/2=3$",fontsize=7,color="0.35",va="bottom",ha="left")
a.plot([0,0],[-0.45,float(np.interp(0.0,M0.x,M0.Z))],color="0.5",lw=0.7,ls="--",zorder=2)
a.text(-0.036,2.28,r"$Z$",fontsize=7.3,color="0.15",ha="center",va="bottom")
a.text(0.008,1.55,r"$z_{\mathrm{bb}}^{\mathrm{C}}$",fontsize=7.2,color="0.35",ha="center",va="bottom")
a.text(0.044,1.55,r"$z_{\mathrm{bb}}^{\mathrm{D}}$",fontsize=7.2,color="k",ha="center",va="bottom")
handles_b = [
    Line2D([],[],ls="-",lw=0.7,color="0.35",marker="o",ms=4.0,mfc="white",mec="0.35",mew=0.85,label=r"$Z$ (total)"),
    Line2D([],[],ls="--",lw=0.8,color="0.4",marker="o",ms=3.8,mfc="0.45",mec="0.3",mew=0.6,label=r"$z_{\mathrm{bb}}^{\mathrm{C}}$"),
    Line2D([],[],ls=":",lw=0.85,color="k",marker="o",ms=3.8,mfc="white",mec="k",mew=0.75,label=r"$z_{\mathrm{bb}}^{\mathrm{D}}$"),
]
a.legend(handles=handles_b,fontsize=6.5,frameon=False,loc="upper left",bbox_to_anchor=(0.0,1.0),ncol=1,handletextpad=0.35,labelspacing=0.22,borderaxespad=0.28)

# ---------- (c) theory
kT=1e-4
def dBH(T): return 1-quad(lambda s: np.exp(-s*s/T),0,1,epsabs=1e-13)[0]
ath=lambda L:0.6359+0.070*L
LAM=0.40; DG0=DG[0]
def fv(pe):
    te=1+np.asarray(pe,float)**2/2
    phiGHS=(ath(LAM)+DG0)*dBH(kT)**3
    return phiGHS/np.array([dBH(t*kT)**3 for t in np.atleast_1d(te)])-ath(LAM)
def u_of(U): return brentq(lambda u: 0.5*(1+u*u+u*norm.pdf(u)/norm.cdf(u))-U,-20,50)
def fc_over(U):
    u=u_of(U); return u+norm.pdf(u)/norm.cdf(u)
M=S.groupby("x").agg(U=("Uc_kT","mean"),Z=("Z","mean")).reset_index().sort_values("x")
xs=M.x.values
EF=np.array([(Z*fc_over(U))**2/2 for U,Z in zip(M.U,M.Z)])   # E_F / k_BT
Ef=PchipInterpolator(xs,np.log(EF))                          # smooth interpolation in log E_F
def fb(te):
    if te<EF.min() or te>EF.max(): return np.nan
    return brentq(lambda x: Ef(x)-np.log(te),xs.min(),xs.max())
te=np.geomspace(1.0,EF.max()*0.999,1200); pe_c=np.sqrt(2*(te-1))
fvv=fv(pe_c); fbv=np.array([fb(t) for t in te]); w=1/te; wv=w*fvv+(1-w)*fbv
a=ax[2]
CFV="#1f4e9e"; CFB="#c0392b"
a.plot(te,fvv,color=CFV,lw=1.3,zorder=3)
a.plot(te,fbv,color=CFB,lw=1.3,zorder=3)
a.plot(te,wv,color="k",lw=2.0,zorder=4)
for p in PES:
    m,c=ST[p]; t=1+p**2/2
    a.errorbar(t,DG[p],yerr=DGE[p],fmt=m,ms=7.2,mfc=c,mec="k",mew=0.6,ecolor="k",elinewidth=0.8,ls="none",zorder=6)
a.axhline(0,color="0.5",lw=0.7,ls=":",zorder=1)
PEC=np.sqrt(18); TEC=1+PEC**2/2
a.plot([TEC,TEC],[-0.075,0.0475],color="#6a3d9a",lw=0.9,ls="-.",zorder=2)  # stops below the legend
a.set_xscale("log"); a.set_xlim(0.85,200); a.set_ylim(-0.075,0.100)
a.set_xlabel(r"$k_BT_{\mathrm{eff}}/k_BT$"); a.set_ylabel(r"$\Delta\phi_G=\phi_G-\phi_J^{\mathrm{ath}}(\Lambda)$",labelpad=2)
a.xaxis.set_major_locator(FixedLocator([1,10,100])); a.xaxis.set_minor_locator(LogLocator(base=10,subs=np.arange(2,10)*0.1,numticks=20)); a.xaxis.set_minor_formatter(NullFormatter())
a.set_yticks([-0.06,-0.04,-0.02,0,0.02,0.04,0.06])
a.text(TEC*1.07,-0.070,r"$\mathrm{Pe}_c \approx 4.2$",color="#6a3d9a",fontsize=8,ha="left",va="bottom")
hl=[Line2D([],[],color=CFV,lw=1.3),Line2D([],[],color=CFB,lw=1.3),Line2D([],[],color="k",lw=2.0),
    Line2D([],[],ls="none",marker="o",ms=6.5,mfc="0.5",mec="k",mew=0.6)]
a.legend(hl,["free-volume line, Eq. (2)","force-balance line, Eq. (3)","weighted onset, Eq. (4)","filled: measured onset"],fontsize=6.4,frameon=False,loc="upper left",bbox_to_anchor=(0.0,1.0),handlelength=1.8,handletextpad=0.4,labelspacing=0.3,borderaxespad=0.3)
for a_,t in zip(ax,"abc"): panel_letter(a_,t)
cm_ticks(ax)
ax[0].yaxis.set_major_formatter(FixedFormatter(["$0.5$","$1$","$2$","$5$"]))
fig.tight_layout(w_pad=1.0)
OUTD=os.path.join(H,"output"); os.makedirs(OUTD,exist_ok=True)
fig.savefig(OUTD+"/fig6.png",dpi=400); fig.savefig(OUTD+"/fig6.pdf")
rows=[]
for p in PES:
    t=1+p**2/2; ww=1/t; b=fb(t); f=float(fv(p)[0]); c=ww*f+(1-ww)*b
    rows.append(dict(Pe=p,teff_ratio=t,fv=f,fb=b,weighted=c,measured=DG[p],err=DGE[p],resid=c-DG[p]))
T=pd.DataFrame(rows); T.to_csv(os.path.join(H,"output","fig6c_theory_vs_measured.csv"),index=False)
pd.DataFrame(dict(x=xs,Uc_kT=M.U,Z=M.Z,EF_over_kT=EF)).to_csv(os.path.join(H,"output","fig6c_master_curve.csv"),index=False)
