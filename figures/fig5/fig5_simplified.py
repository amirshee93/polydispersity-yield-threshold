import os as _os
_H=_os.path.dirname(_os.path.abspath(__file__))
_WSD=_os.path.normpath(_os.path.join(_H,'..','..','data','shared','ws'))
_O=_os.path.join(_H,'output'); _os.makedirs(_O,exist_ok=True)
# v52 (2026-12-10 EST): v51 recipe + fresh VACC extract 2026-12-10; sans-serif words with Computer Modern math; panels (b-d) now include the phi=0.74/0.76 states. Preview only.
# v51 (2026-12-06 EST): user rule "all states finished down to gd=1e-6, any number of realizations" (v51/build_v51.py); fit recipe = v47. Panel (e): every state filled (states with <5 realizations no longer drawn white, so they cannot be confused with the open Wiese symbols). Panels (b-d) keep phi<=0.72 (one new Pe=10 phi=0.74 mixture enters (e) and the fits only). Preview only.
# v47 (2026-12-05 EST): five-rate set, Gaussian residuals in sigma_Y, onset rule DJ>=DG with bounded refinement, Pe>=10 onset sd floor 0.005 in Pe_c fits. Preview only.
# fig4_alldata v44 (2026-12-05 EST): all finished states incl. phi=0.72-0.76 at Pe=10,15 (set C), refit chain. Preview only.
# fig4_update_20261203 (2026-12-03 EST): v43 tables (Pe=1 phi=0.60,0.61,0.70,0.71 and Pe=10 off-grid states completed since v41), refit chain, Pe_c band 4.2-4.4. Preview only.
# fig4f_pecband (2026-11-28 EST): same fig4 as upload_20261128_ah / hill_restore, except the panel (f) Pe_c band.
# fig4f_teff (2026-11-27 EST): fig4f_nopl with panel (f) replotted against k_BT_eff/epsilon (log), k_BT_eff = k_BT(1+Pe^2/2); log-linear fit (fit_teff.py) as main curve, Hill thin grey. Panels (a-e) unchanged. Preview only.
# fig4f_nopl (2026-11-27 EST): v42 panel (f) without the free-b1 Pe<=5 power-law curve, light extrapolation, or legend entry. Panels (a-e) unchanged. Preview only.
# v42 (2026-11-27 EST): v41 + (b-d) x = phi-phi_J^ath(Lam); dashed line only at x=0 (no dotted phi_Y); panel (a) Pe<Pe_c label phi_G (was phi_Y=phi_G); Pe>Pe_c label phi_G simeq phi_J (was phi_Y simeq phi_J). Free n_h in (f) unchanged. Preview only.
# v41 (2026-11-26 ~10:30 PM EST): v40 script on v41 tables (Pe=3 phi=0.68/0.69 complete; Pe=10 x-grid 53 five-rate states) and v41 fits. Preview only.
"""EDITOR-APPEAL 2026-11-25: (a--c) marker shape encodes phi (black shape key); color encodes Lambda, one shared colorbar to the right of (c). Restored two-axis panel (e); Pe=0 phi=0.67 flow points; Pe=30 Wiese points omitted from (d).\n"""
# REFIT preview (2026-11-22 EST): inputs from the wide-window refit (wide-window refit, total bootstrap errors, additive refit at new b); panel (e) curve = Hill n=1 (D0 free), Pe_c band = zero crossing.
# v39 (2026-11-21 EST): v38 final + panel (e) flow-crossover points recomputed for all Pe (indep_v39.py, b_Lam=0.026 fixed, realization+state bootstrap); shown at Pe=5,10,15 and Pe=3 (lighter); Pe=0,1 omitted. Preview only.
# v38 final (2026-11-21): inputs fit_unified_v38.json, additive_v38.json, hill_v38final.json, onset_y0_v38.csv, uc_phys_v38.json
#!/usr/bin/env python3
"""v38 (2026-11-21): v37 + panel (e) flow-crossover Delta phi_a (gd->0, p=0.5) at Pe=5,10,15 (fig4_indep_dphia). Preview only.
v37 (2026-11-19): five-rate rule. All panels use only states with all five rates gd=1e-6..1e-2 and 5 realizations at each rate (yield_all.csv proto 5rate; flow_all restricted to those states). Fits: fit_unified_v37, hill_v37, additive_v37, uc_phys_v37, onset/onset_y0_v37.csv. Styling = v36f.
v35 (2026-11-18): v33 + panel (d): all vertical lines removed; additive law (Ikeda 2012, additive_v35.json, variant V9) as dashed lines in the Pe colours; line-style key. Other panels unchanged. Preview only.
v31 (2026-11-18): v30 + passive phi=0.58/0.59 (PassiveFixedPDI_phi056_060, 4 rates x 5 realizations; gd=1e-6 incomplete -> not plotted). Preview only.
v30 (2026-11-18): v29_5real on raw_v30 (6 more passive phi=0.67 gd=1e-6 realizations, 288 Pe=3 gd=1e-6 shears); fits refit (unchanged). Preview only."""
"""Fig. 4 preview 2026-11-17: 5 realizations for the three passive phi=0.67 points; no open-marker legend. Built on fig4e_preview_20261117 regime labels. Do not upload / do not overwrite edit/fig4.png."""
"""v19d (2026-11-13): v19c with the Pe_c band in (e) narrowed to the replica-bootstrap uncertainty, 5.0+/-0.2 (fig4_figs7_v2/hill_boot.json); nothing else changed.
v19c (2026-11-12): v19 with panels (e),(f) merged into one twin-axis panel (e): left Delta phi_a + unified-law Hill curve (Dphi_0=-0.054, Dphi_max=0.110, Pe_c=5.0+/-0.6, main-text values); right <U_c>_Y/k_BT (log). Bottom row = (d),(e).
v19 (2026-11-12): v18 + new panel (f) <U_c>_Y/k_BT at onset vs Pe (shear-free, pe_regimes), bottom row rebalanced; panels (a)-(e) data/fits unchanged.
v18 (2026-11-12): v17 script on fresh raw_v18 extract.
v17 (2026-11-12): v16 + Pe=3 (FixedPDI_Pe3_phi063_067) in panels (d),(e), unified-law and Hill fits; layout unchanged.
v16 (2026-11-12): v15 script on raw_v16 tables. v15 (2026-11-11): adapted from v14; new passive phi=0.60/0.61 markers, panel (d) x-range widened to -0.08 for the lower passive threshold.
FINAL Fig. 5 v1 (merged Fig. 5 + Fig. 6), preview. One protocol: 4-rate HB (gd=1e-5..1e-2), v22 tables (fig6/v22: Pe 0 incl. phi=0.67, 1, 5, 10, 15; phi<=0.71).
One fit family: sigma_Y = A e^{x/x0}(x-Dphi)/(x-Dphi+xi), x=phi-phi_J^ath(Lam); Dphi(Pe=0)=Dphi_0; Dphi_a(Pe,Lam)=T[1+c(Lam-0.366)]; fits fit_unified_v26.json.
(a) Pe=10 flow curves vs phi-phi_Y(Lam), phi_Y=phi_J^ath+Dphi_a(10,Lam), crossover fits (cross.py); (b) sigma_Y vs x, all Pe; (c) Dphi_a vs Pe, Hill with Dphi_0 offset (no Pe=1)."""
import os;CONV=os.environ.get("CONV","hybtie");FADE=os.environ.get("FADE","1")=="1";OUT=_O+"/";os.makedirs(OUT,exist_ok=True);V9=_WSD+"/fig4_alldata/v52/";os.chdir(_WSD+"/fig4_alldata/v52")
import json,numpy as np,pandas as pd,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Liberation Sans","Nimbus Sans","DejaVu Sans"],"mathtext.fontset":"cm","axes.formatter.use_mathtext":True,"axes.unicode_minus":True,"font.size":10,"axes.labelsize":12,"xtick.labelsize":9.5,"ytick.labelsize":9.5,
 "axes.linewidth":0.8,"xtick.direction":"in","ytick.direction":"in","xtick.top":True,"ytick.right":True,"xtick.minor.visible":True,"ytick.minor.visible":True,"pdf.fonttype":42})
ath=lambda l:0.6359+0.070*l;LREF=0.366;F_=1.087
# v38 refit (2026-11-21): model A (additive, sign-safe): phi_Y = phi_J^ath(Lam) + Dphi_a(Pe) + b (Lam - Lam_ref), b shared over Pe>0 (fit_v38_A.json)
# v38 final: SNR>=1 passive set, bootstrap errors
# YUE SWITCH (2026-11-25 EST): thresholds = glass onsets of the two-branch form (Y5), phi_Y = phi_J^ath + Delta phi_G (+ b (Lam-LREF) active)
_VAR=os.environ.get("WIESE_VARIANT","i");_WS=json.load(open(_WSD+"/fig4_alldata/v52/fit/y5_wiese_summary.json"))[f"variant_{_VAR}"]
_P=_WS["point"];_SD=_WS["sd"];_HL=_WS["hills"];_UC=_WS["uc"]
BL=_P["b"];T={p:_P["DG"][str(p)] for p in (0,1,3,5,10,15)};TJ={p:_P["DJ"][str(p)] for p in (0,1,3,5,10,15)}
TE={p:(_SD[f"DG_{p}"]["tot"] or 0.0) for p in (0,1,3,5,10,15)};TJE={p:(_SD[f"DJ_{p}"]["tot"] or 0.0) for p in (0,1,3,5,10,15)}
_CJ={p:(_P["cJ"] if isinstance(_P["cJ"],(int,float)) else _P["cJ"][str(p)]) for p in (0,1,3,5,10,15)}
import sys as _sys;_sys.path.insert(0,_WSD+"/yue_ibs_20261124");from yfit import pred as _ypred
def ylaw(p,uu): return _ypred(uu,T[p],TJ[p],np.log(_P["s"]),_P["alpha"],_P["delta"],np.log(_CJ[p]),1.04)

# ---- v53 (2026-12-10 EST): Eq.(2) parameters, onsets and errors from v53/fit_v3_W_<CONV>.json + rescaled state bootstrap (v53/derive_conv.py)
_V53=json.load(open(_WSD+"/fig4_alldata/v53/fit_v3_W_"+CONV+".json"));_D53=json.load(open(_WSD+"/fig4_alldata/v53/derive_v3_W.json"))[CONV]
_B53=json.load(open(_WSD+"/fig4_alldata/v53/boot_v3_W_"+CONV+".json"));_PP=(0,1,3,5,10,15)
T={p:_V53["q"]["DG"][i] for i,p in enumerate(_PP)};TJ={p:_V53["q"]["DJ"][i] for i,p in enumerate(_PP)}
_CJ={p:_V53["q"]["cJ"][i] for i,p in enumerate(_PP)};_AG={p:_V53["q"]["a"][i] for i,p in enumerate(_PP)}
_sc=np.array([_SD[f"DG_{p}"]["tot"] for p in _PP])/np.array([np.std([b["DG"][str(p)] for b in json.load(open(_WSD+"/fig4_alldata/v53/boot_v3_W_ours.json"))]) for p in _PP])
TE={p:_D53["sd"][i] for i,p in enumerate(_PP)};TJE={p:_D53["sdJ"][i] for i,p in enumerate(_PP)}  # v53b: VACC realization+mixture bootstrap
_P=dict(_P);_P["s"]=_V53["q"]["s"];_P["delta"]=_V53["q"]["d"]
def ylaw(p,uu): return _ypred(uu,T[p],TJ[p],np.log(_P["s"]),_AG[p],_P["delta"],np.log(_CJ[p]),1.04)
print("v53 CONV",CONV,"DG",T,"DJ",TJ,"cJ",_CJ,"aG",_AG,"s",_P["s"],"delta",_P["delta"])
thr=lambda p,L:T[p]+BL[str(p)]*(L-LREF)
Y=pd.read_csv(V9+"yield_v52.csv");Y["x"]=Y.phi-ath(Y.Lam);G=Y[Y.glass&~((Y.Pe==0)&(Y.phi<=0.595)&(Y.sigmaY/Y.err<1))]  # v38 final: fit set (six phi=0.59 passive yielders with sigma_Y<err excluded)
FL=pd.read_csv(V9+"flow_v52.csv");FL=FL[FL.strict&~FL.xgrid]  # v40: off-grid Pe=10 x-grid states enter (e),(f) and the fits, not the per-phi flow-curve panels (b-d)

ST={0:("o","#08519c","Pe = 0"),1:("v","#00a6a6","Pe = 1"),3:("p","#e7298a","Pe = 3"),5:("s","#2ca02c","Pe = 5"),10:("D","#a50f15","Pe = 10"),15:("^","#ff7f0e","Pe = 15")}
PM={0.68:("v","#9467bd"),0.69:("o","#ff7f0e"),0.70:("s","#d62728"),0.71:("D","#e377c2")}

from scipy.optimize import curve_fit
from matplotlib.gridspec import GridSpec,GridSpecFromSubplotSpec
from matplotlib.patches import Rectangle,FancyArrowPatch
import matplotlib.ticker as _tk
import matplotlib.cm as cm
from matplotlib.colors import Normalize
def fcr(x,yf,yg,s,x0,w): H=0.5*(1+np.tanh((x-x0)/w)); return yf+(yg-yf+s*x)*H
fig=plt.figure(figsize=(7.2,5.95))
# Row 0: panel (a) schematic strip (moved from Fig. 1g)
asch=fig.add_axes([0.085,0.830,0.850,0.145]); asch.set_xlim(0,100); asch.set_ylim(-0.4,20); asch.axis("off")
_CCG="#dbe6f3"; _CCJ="#f6dcdc"; _CCF="white"
_x0,_x1=12.5,95.5; _xJ,_xGp,_xYa=46.0,28.0,68.5; _xJp=55.0; _h=5.0; _yU,_yL=12.15,3.85
for _yy,_lab,_segs in [
    (_yU,r"$\mathrm{Pe}<\mathrm{Pe}_c$",
     [(_x0,_xGp,_CCF,"fluid"),(_xGp,_xJp,_CCG,"glass (thermal caging)"),(_xJp,_x1,_CCJ,"jammed contact network")]),
    (_yL,r"$\mathrm{Pe}>\mathrm{Pe}_c$",
     [(_x0,_xYa,_CCF,"fluid"),(_xYa,_x1,_CCJ,"jammed contact network")])]:
    asch.text(_x0-1.0,_yy+_h/2,_lab,ha="right",va="center",fontsize=9.2)
    for _aa,_bb,_cc,_tt in _segs:
        asch.add_patch(Rectangle((_aa,_yy),_bb-_aa,_h,facecolor=_cc,edgecolor="0.35",lw=0.75,clip_on=False))
        # Lower-row "fluid" centred between the bar start and the dashed phi_J^ath line.
        _tx = (_x0+_xJ)/2 if (_yy==_yL and _tt=="fluid") else ((_aa+_xJ)/2 if _tt.startswith("glass") else (_aa+_bb)/2)
        asch.text(_tx,_yy+_h/2,_tt,ha="center",va="center",fontsize=7.9)
# Lower row: one continuous fluid bar; the dashed phi_J^ath line marks that the fluid extends past athermal jamming.
asch.plot([_xGp,_xGp],[_yU,_yU+_h],c="k",lw=2.0,solid_capstyle="butt")
asch.plot([_xYa,_xYa],[_yL,_yL+_h],c="k",lw=2.0,solid_capstyle="butt")
asch.text(_xGp,_yU+_h+0.40,r"$\phi_G$",ha="center",va="bottom",fontsize=8.8)
asch.plot([_xJp,_xJp],[_yU,_yU+_h],c="k",lw=1.2,solid_capstyle="butt")
asch.text(_xJp,_yU+_h+0.40,r"$\phi_J$",ha="center",va="bottom",fontsize=8.8)
# Lower phi_Y in the gap between the lower bar and the density axis, just right of the tick.
asch.text(_xYa,_yL-0.28,r"$\phi_G\simeq\phi_J$",ha="center",va="top",fontsize=8.8,
          bbox=dict(fc="white",ec="none",pad=0.15))
asch.plot([_xJ,_xJ],[_yL,_yU+_h],c="0.3",lw=1.0,ls=(0,(3.5,2.2)))
# phi_J^ath sits just above the lower bar, right of the dashed line, under the activity arrow.
asch.text(_xJ+1.10,_yL+_h+0.08,r"$\phi_J^{\mathrm{ath}}(\Lambda)$",ha="left",va="bottom",fontsize=8.4,
          color="0.15",bbox=dict(fc="white",ec="none",pad=0.25))
# Density axis lowered so it no longer meets the lower phi_Y label.
asch.annotate("",xy=(_x1+1.5,0.15),xytext=(_x0,0.15),
              arrowprops=dict(arrowstyle="-|>",lw=0.9,color="k",mutation_scale=9))
asch.text(_x1+1.9,0.15,r"$\phi$",ha="left",va="center",fontsize=9.5)
# Row 1: panels (b--d) flow curves + shared Lambda colorbar on right
gst=GridSpec(1,3,figure=fig,left=0.085,right=0.898,top=0.775,bottom=0.455,wspace=0.12)
tops=[fig.add_subplot(gst[0,k]) for k in range(3)]
# Row 2: panels (e,f)
gsb=GridSpec(1,2,figure=fig,left=0.085,right=0.935,top=0.368,bottom=0.075,width_ratios=[1.25,1],wspace=0.27)
a0=fig.add_subplot(gsb[0]);a2=fig.add_subplot(gsb[1]);a3=a2.twinx()
MK={0.74:"P",0.76:"X",0.58:"d",0.59:"8",0.60:"X",0.61:"P",0.62:"<",0.63:">",0.64:"^",0.65:"p",0.66:"h",0.67:"*",0.68:"v",0.69:"o",0.70:"s",0.71:"D",0.72:"H"};PHC=dict(zip(sorted(MK),["#252525","#e7ba52","#393b79","#8c6d31","#1f77b4","#17becf","#2ca02c","#bcbd22","#8c564b","#7f7f7f","#9467bd","#ff7f0e","#d62728","#e377c2","#17a589"]))
# Shared Lambda color scale for (a--c); limits cover the 26 mixtures (Lam=0.2469--0.5388).
CMAP=plt.cm.viridis;NORM=Normalize(0.24,0.55);LAM_TICKS=(0.25,0.35,0.45,0.55)
YL=(4e-7,3e-2);XLIM=(-0.11,0.07);rep=[]
for ax,p in zip(tops,(0,5,10)):
    m,cP,l=ST[p];d=FL[(FL.Pe==p)&(FL.gd>5e-7)].copy();d["D"]=d.phi-ath(d.Lam)  # xJ variant (2026-11-27 EST): x = phi - phi_J^ath(Lam)
    for ph in sorted(d.phi.unique()):
        s_=d[np.isclose(d.phi,ph)]
        for full in (True,False):
            k=s_[(s_.nrep>=5)==full];mk=MK[round(ph,2)]
            if k.empty: continue
            if full:
                ax.scatter(k.D,k.sig,c=k.Lam,cmap=CMAP,norm=NORM,marker=mk,s=16 if mk=="*" else 11,edgecolors="k",linewidths=0.35,zorder=3)
            else:
                ax.scatter(k.D,k.sig,marker=mk,s=16 if mk=="*" else 11,facecolors="white",edgecolors=CMAP(NORM(k.Lam.to_numpy())),linewidths=0.7,zorder=4)
    for g in sorted(d.gd.unique(),reverse=True):
        t=d[(d.gd==g)&(d.nrep>=5)];x=t.D.values;y=np.log10(t.sig.values)
        try:
            pp_,_=curve_fit(fcr,x,y,p0=[y.min(),np.median(y[x>0]),10,0,0.01],bounds=([-8,-6,-50,-0.1,1e-4],[-1,-1,200,0.1,0.2]),maxfev=40000)
            R2=1-np.sum((y-fcr(x,*pp_))**2)/np.sum((y-y.mean())**2);rep.append((p,g,round(R2,4),round(pp_[3],4),round(pp_[4],4)))
            xx=np.linspace(x.min(),x.max(),400);ax.plot(xx,10**fcr(xx,*pp_),c="k",lw=0.7,zorder=6)
        except Exception as e: rep.append((p,g,"fail"))
    st=(d.D.max()-d.D.min())/12;gs_=sorted(d.gd.unique());ly=[d[d.gd==g].sort_values("D").sig.tail(4).median() for g in gs_]
    ly=[d[d.gd==g].sort_values("D").sig.head(4).median() for g in gs_]
    for ii in range(len(ly)-2,-1,-1):
        if np.log10(ly[ii+1]/ly[ii])<0.27: ly[ii]=ly[ii+1]/10**0.27
    xr=d.D.min()-st*0.4
    for g,yv in zip(gs_,ly): ax.text(xr,yv,rf"$10^{{{int(round(np.log10(g)))}}}$",fontsize=7.5,va="center",ha="right")
    ax.text(xr,max(ly)*2.2,r"$\dot\gamma$",fontsize=9,va="center",ha="right")
    hh=[Line2D([],[],ls="none",marker=MK[q],ms=5.5 if MK[q]!="*" else 7,mfc="k",mec="k",mew=0.35,label=rf"${q:.2f}$") for q in sorted(MK) if np.isclose(d.phi,q).any()]
    ax.legend(handles=hh,title=r"$\phi$",fontsize=6.5,title_fontsize=9,loc="lower right",ncol=3 if p==0 else (3 if len(hh)>4 else 2),columnspacing=0.2,frameon=False,handletextpad=0.1,borderaxespad=0.2,labelspacing=0.15)
    ax.axvline(0,ls=(0,(2,2)),c="0.5",lw=0.7,zorder=1);ax.set_yscale("log");ax.set_ylim(*YL);ax.set_xlim(d.D.min()-st*2.8,d.D.max()+st*0.5)
    if p==5:
        import matplotlib.ticker as _tk;ax.set_xticks([-0.025,0.0,0.025,0.050]);ax.xaxis.set_major_formatter(_tk.FormatStrFormatter("%.3f"))  # REFIT: keep the v39 tick set for (b)
    ax.set_xlabel(r"$\phi-\phi_J^{\mathrm{ath}}(\Lambda)$")
    ax.text(0.5,0.95,rf"$\mathrm{{Pe}}={p}$",transform=ax.transAxes,fontsize=10,va="top",ha="center")
    if p: ax.tick_params(labelleft=False)
    else: ax.set_ylabel(r"$\langle\sigma_{xy}\rangle$",labelpad=1)
    
for g,yv in zip((1e-2,1e-3,1e-4,1e-5),(7e-3,2.2e-3,6.5e-4,1.8e-4)):
    pass
print(rep)
# (b) sigma_Y vs x, all Pe

u=np.linspace(-0.08,0.105,600)
for p,(m,c,l) in ST.items():
    q=G[G.Pe==p];part=q.minrep<5
    _lo0=(q.sigmaY<q.err)&FADE;a0.errorbar(q.x[~_lo0],q.sigmaY[~_lo0],yerr=q.err[~_lo0],fmt="none",ecolor=c,elinewidth=0.35,alpha=0.5,zorder=2);a0.errorbar(q.x[_lo0],q.sigmaY[_lo0],yerr=q.err[_lo0],fmt="none",ecolor=c,elinewidth=0.3,alpha=0.15,zorder=2)
    part=part&False  # v51: all filled
    _lo=(q.sigmaY<q.err)&FADE
    a0.scatter(q.x[~_lo],q.sigmaY[~_lo],marker=m,s=10,facecolors=c,edgecolors=c,linewidths=0.6,zorder=3,alpha=0.85)
    a0.scatter(q.x[_lo],q.sigmaY[_lo],marker=m,s=10,facecolors=c,edgecolors="none",linewidths=0,zorder=3,alpha=0.28)
    # Densify near the lower onset (min of glass and jamming) so the drop meets the axis on a log scale.
    # The two-branch form is identically zero below that onset and has no floor; Pe=10,15 rise steeply from DJ.
    x_on=min(T[p],TJ[p])
    uu=np.unique(np.concatenate([np.linspace(-0.08,0.105,1400),x_on+np.geomspace(1e-12,0.003,500),TJ[p]+np.geomspace(1e-12,0.003,500)]))
    yy=ylaw(p,uu);kk=yy>0;a0.plot(uu[kk],yy[kk],c=c,lw=0.9,zorder=4)  # no Pe=30 curve: this work has no fit at that Pe
a0.set_yscale("log");a0.set_xlim(-0.08,0.105);a0.set_ylim(5e-7,3e-2);a0.set_xticks([-0.05,0,0.05,0.10])
a0.set_xlabel(r"$\phi-\phi_J^{\mathrm{ath}}(\Lambda)$");a0.set_ylabel(r"$\sigma_Y$",labelpad=1)
_W=pd.read_csv(_WSD+"/yue_switch_20261125/wiese/wiese_2023_fig5b_T1e-4.csv")
_W=_W[_W.phi_minus_phiJ<=0.105]
# Pe=30 Wiese points omitted from the panel (they were plotted only; they did not enter the joint fit).
for p in (0,1,3,10):
    _wp=_W[_W.Pe==p]
    _m,_c,_=ST[p]
    a0.scatter(_wp.phi_minus_phiJ,_wp.sigmaY,marker=_m,s=22,facecolors="none",edgecolors=_c,linewidths=1.05,zorder=6)
_lg=a0.legend(handles=[Line2D([],[],ls="none",marker=m,ms=4.5,mfc=c,mec=c,label=l) for p,(m,c,l) in ST.items()],fontsize=7,frameon=False,loc="upper left",ncol=3,handletextpad=0.15,columnspacing=0.6,labelspacing=0.2,borderaxespad=0.3)
a0.add_artist(_lg)
_hf=Line2D([],[],ls="none",marker="o",ms=4.5,mfc="0.35",mec="0.35")
_ho=Line2D([],[],ls="none",marker="o",ms=4.8,mfc="none",mec="0.35",mew=1.05)
a0.legend(handles=[_hf,_ho],labels=["our work","Wiese et al. (2023)"],fontsize=6.5,frameon=False,loc="upper left",bbox_to_anchor=(0.0,0.80),handletextpad=0.35,borderaxespad=0.3,handlelength=1.2,labelspacing=0.25)
exec(open(_H+'/panel_f_simplified.py').read())
asch.text(-0.006,0.90,"(a)",transform=asch.transAxes,fontsize=13.5*7.2*72/510,fontname="cmb10",va="bottom",ha="right",color="k")
for a_,t in [(tops[0],"b"),(tops[1],"c"),(tops[2],"d"),(a0,"e"),(a2,"f")]:a_.text(-0.02,1.03,f"({t})",transform=a_.transAxes,fontsize=13.5*7.2*72/510,fontname="cmb10",va="bottom",ha="right",color="k")
# One shared Lambda colorbar, immediately to the right of panel (c).
_p=tops[2].get_position()
cax=fig.add_axes([_p.x1+0.010,_p.y0,0.016,_p.height])
sm=cm.ScalarMappable(norm=NORM,cmap=CMAP);sm.set_array([])
cb=fig.colorbar(sm,cax=cax)
cb.set_label(r"$\Lambda$",rotation=0,fontsize=12,labelpad=6,va="center")
cb.set_ticks(LAM_TICKS)
cb.ax.yaxis.set_major_formatter(_tk.FormatStrFormatter("%.2f"))
cb.ax.tick_params(labelsize=9.5,direction="out",which="both")
cb.ax.minorticks_off()
cb.ax.yaxis.set_ticks_position("right")
print("Lam data range (Pe=0,5,10):",float(FL[FL.Pe.isin([0,5,10])].Lam.min()),float(FL[FL.Pe.isin([0,5,10])].Lam.max()))
tops[0].set_ylim(4e-7,8e-3);tops[1].set_ylim(4e-7,1.8e-2);tops[2].set_ylim(4e-7,2.2e-2)

from matplotlib.ticker import Formatter
class _CMWrap(Formatter):
    """Tick numbers in Computer Modern: strip \\mathdefault (which would use the sans text font) and wrap in $...$."""
    def __init__(self,f): self.f=f
    def set_axis(self,axis): super().set_axis(axis);self.f.set_axis(axis)
    def set_locs(self,locs): self.f.set_locs(locs)
    def __call__(self,x,pos=None):
        t=self.f(x,pos)
        if not t: return t
        t=t.replace("\\mathdefault","")
        if "$" in t: t=t.replace("$","")
        return "$"+t+"$"
for _a in fig.axes:
    for _ax_ in (_a.xaxis,_a.yaxis):
        if _a is cax and _ax_ is _a.xaxis: continue
        _ax_.set_major_formatter(_CMWrap(_ax_.get_major_formatter()))
fig.savefig(_O+"/fig5.png",dpi=400)
fig.savefig(_O+"/fig5.pdf")
