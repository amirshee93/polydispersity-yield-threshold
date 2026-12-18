# Simplified panel (f), 2026-12-18: only Delta phi_G and Delta phi_J vs linear Pe, with error bars.
# Removed: log-linear, Hill and power-law curves, flow-crossover symbols, <U_c>_Y right axis, Pe_c band and label.
# Background: soft blend from thermal-glass shading (low Pe) to jammed-network shading (high Pe), centred roughly at Pe = 5.
a3.remove()
from matplotlib.colors import LinearSegmentedColormap
_XL=(-0.7,16.2)
a2.set_xlim(*_XL)
_nb=600
_pe=np.linspace(*_XL,_nb)
_t=0.5*(1+np.tanh((_pe-5.0)/1.6))          # soft transition centred at Pe = 5
_cG=np.array(matplotlib.colors.to_rgb("#08519c")); _cJ=np.array(matplotlib.colors.to_rgb("#a50f15"))
_img=np.zeros((1,_nb,4))
_img[0,:,:3]=(1-_t)[:,None]*_cG+_t[:,None]*_cJ
_img[0,:,3]=0.085
a2.imshow(_img,extent=(_XL[0],_XL[1],-10,10),aspect="auto",zorder=0,interpolation="bilinear")
OJ_OFF={0:0.0}
for p in (0,1,3,5,10,15):
    m,c,l=ST[p]
    if p<10:
        a2.errorbar(p,T[p],yerr=TE[p],fmt=m,ms=5.2,mfc=c,mec=c,ecolor=c,elinewidth=0.9,capsize=0,ls="none",zorder=5)
        import matplotlib.colors as _mc0; _lc=tuple(0.5*np.array(_mc0.to_rgb(c))+0.5)
        a2.errorbar(p,TJ[p],yerr=TJE[p],fmt=m,ms=4.6,mfc="white",mec=c,mew=1.0,ecolor=_lc,elinewidth=0.9,capsize=0,ls="none",zorder=5)
    else:
        a2.errorbar(p,T[p],yerr=TE[p],fmt=m,ms=5.2,mfc=c,mec=c,ecolor=c,elinewidth=0.9,capsize=0,ls="none",zorder=5)
a2.axhline(0,c="0.35",lw=0.7,ls=(0,(1.5,1.8)),zorder=1)
a2.set_ylim(-0.075,0.07); a2.set_yticks([-0.05,0,0.05])
a2.set_xticks([0,5,10,15])
a2.set_xlabel(r"$\mathrm{Pe}$",labelpad=1); a2.set_ylabel(r"$\Delta\phi_G,\ \Delta\phi_J$",labelpad=1)
a2.text(0.7,-0.064,"thermal glass",ha="left",va="center",fontsize=7.5)
a2.text(15.6,0.058,"jammed network",ha="right",va="center",fontsize=7.5)
a2.legend(handles=[Line2D([],[],ls="none",marker="o",ms=5,mfc="0.35",mec="0.35"),
                   Line2D([],[],ls="none",marker="o",ms=4.6,mfc="white",mec="0.35",mew=1.0)],
          labels=[r"$\Delta\phi_G$",r"$\Delta\phi_J$"],fontsize=7.5,frameon=False,loc="lower right",bbox_to_anchor=(1.0,0.12),handletextpad=0.3,labelspacing=0.3)
print("panel f simplified; DG",{p:round(T[p],4) for p in T},"DJ",{p:round(TJ[p],4) for p in TJ})
