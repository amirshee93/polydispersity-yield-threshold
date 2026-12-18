"""Shared style: Fig. 5 benchmark (sans-serif words, Computer Modern math, CM tick numbers)."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import Formatter
plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Liberation Sans","Nimbus Sans","DejaVu Sans"],"mathtext.fontset":"cm","axes.formatter.use_mathtext":True,"axes.unicode_minus":True,"font.size":10,"axes.labelsize":12,"xtick.labelsize":9.5,"ytick.labelsize":9.5,
 "axes.linewidth":0.8,"xtick.direction":"in","ytick.direction":"in","xtick.top":True,"ytick.right":True,"xtick.minor.visible":True,"ytick.minor.visible":True,"pdf.fonttype":42})
ST={0:("o","#08519c"),1:("v","#00a6a6"),3:("p","#e7298a"),5:("s","#2ca02c"),10:("D","#a50f15"),15:("^","#ff7f0e")}
PES=(0,1,3,5,10,15)
class CMWrap(Formatter):
    def __init__(self,f): self.f=f
    def set_axis(self,axis): super().set_axis(axis);self.f.set_axis(axis)
    def set_locs(self,locs): self.f.set_locs(locs)
    def __call__(self,x,pos=None):
        t=self.f(x,pos)
        if not t: return t
        t=t.replace("\\mathdefault","")
        if "$" in t: t=t.replace("$","")
        return "$"+t+"$"
def cm_ticks(axes):
    for a in axes:
        for ax_ in (a.xaxis,a.yaxis):
            ax_.set_major_formatter(CMWrap(ax_.get_major_formatter()))
def panel_letter(ax,t,figw=7.2):
    ax.text(-0.02,1.03,f"({t})",transform=ax.transAxes,fontsize=13.5*figw*72/510,fontname="cmb10",va="bottom",ha="right",color="k")
