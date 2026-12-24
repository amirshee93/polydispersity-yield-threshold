"""Fig. 8 (fig_appE): cage-energy balance. Panel (c) is computed from the
Appendix E equations (dynamical free-volume form, Eq. efvdyn) and the
pre-shear master curves, via the audited theory module."""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.ticker import MultipleLocator, LogLocator, NullFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "analysis")))
import cage_theory as T   # Efv(x, Pe), Estat(x) from Appendix E (self-contained, reads data/)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "mathtext.fontset": "cm",
    "text.antialiased": True,
    "patch.antialiased": True,
    "lines.antialiased": True,
    "pdf.fonttype": 42,
    "axes.linewidth": 0.8,
})

W, H = 2040, 2970
BLUE, LBLUE, MBLUE = "#2f5aa8", "#dbe6f5", "#7c99c9"
RED = "#c0392b"
GREY_F, GREY_E = "#d9d9d9", "#8a8a8a"

fig = plt.figure(figsize=(3.4, 4.95), dpi=600)
def fy(y): return 1 - y / H

# ---------------- schematics ----------------
def schematic_axes():
    ax = fig.add_axes([0, fy(1300), 1, 1300 / H])
    ax.set_xlim(0, W); ax.set_ylim(1300, 0); ax.set_aspect("equal")
    ax.axis("off")
    return ax

axs = schematic_axes()
R = 131.0
# (a) free-volume cage
ca = (509.5, 665.8)
na = [(347.0, 384.2), (672.1, 384.2), (184.4, 665.5), (834.6, 665.5), (347.0, 947.0), (672.0, 947.0)]
axs.add_patch(Circle(ca, 195, facecolor=LBLUE, edgecolor="none", zorder=1))
for p in na:
    axs.add_patch(Circle(p, R, facecolor=GREY_F, edgecolor=GREY_E, linewidth=1.1, zorder=2))
# displaced-position outlines of the tagged particle
for dx, dy in [(-9, 6), (12, 10)]:
    axs.add_patch(Circle((ca[0] + dx, ca[1] + dy), 140, facecolor="none",
                         edgecolor=MBLUE, linewidth=1.3, zorder=3))
axs.add_patch(Circle(ca, R, facecolor="white", edgecolor="black", linewidth=1.8, zorder=4))
# free-volume gap marker
axs.plot([510, 510], [282, 503], color=BLUE, linewidth=0.9, zorder=5)
axs.text(512, 214, r"$\delta_{\mathrm{fv}}$", color=BLUE, ha="center", va="center", fontsize=7.2)

# (b) compressed contacts
cb = (1529.5, 665.7)
nb = [(1410.7, 461.7), (1653.2, 464.1), (1299.1, 665.4), (1771.9, 665.8), (1414.0, 865.5), (1644.5, 864.9)]
for p in nb:
    axs.add_patch(Circle(p, R, facecolor=GREY_F, edgecolor=GREY_E, linewidth=1.1, zorder=2))
axs.add_patch(Circle(cb, 130.8, facecolor="white", edgecolor="black", linewidth=1.8, zorder=4))
for p in nb:
    v = np.array(p) - np.array(cb); v = v / np.linalg.norm(v)
    start = np.array(cb) + v * 215
    end = np.array(cb) + v * 138
    axs.add_patch(FancyArrowPatch(tuple(start), tuple(end), arrowstyle="-|>",
                                  mutation_scale=9, color=RED, linewidth=1.8,
                                  shrinkA=0, shrinkB=0, zorder=5))
axs.text(1690, 415, r"$f_{\mathrm{stat}}$", color=RED, ha="center", va="center", fontsize=7.2)

# labels
fig.text(26 / W, fy(52), "(a)", ha="left", va="center", fontsize=7.2, fontweight="bold")
fig.text(1050 / W, fy(52), "(b)", ha="left", va="center", fontsize=7.2, fontweight="bold")
fig.text(510 / W, fy(130), r"$x<0$: free-volume cage", ha="center", va="center", fontsize=6.8)
fig.text(1530 / W, fy(130), r"$x>0$: compressed contacts", ha="center", va="center", fontsize=6.8)
fig.text(510 / W, fy(1186), r"$E_{\mathrm{fv}}(\delta_{\mathrm{fv}})$", color=BLUE, ha="center", va="center", fontsize=7.6)
fig.text(1530 / W, fy(1186), r"$E_{\mathrm{stat}}=\frac{1}{2}(Z u)^2 k_B T$", color=RED,
         ha="center", va="center", fontsize=7.6)
fig.text(0.5, fy(1360), r"$E_{\mathrm{fv}} + E_{\mathrm{stat}} = k_B T_{\mathrm{eff}} = k_B T(1 + \mathrm{Pe}^2/2)$",
         ha="center", va="center", fontsize=7.6)
fig.text(28 / W, fy(1484), "(c)", ha="left", va="center", fontsize=7.2, fontweight="bold")

# ---------------- panel (c) ----------------
ax = fig.add_axes([299.5 / W, fy(2417.5), (1991.5 - 299.5) / W, (2417.5 - 1498.5) / H])
x = np.linspace(-0.0845, 0.0698, 900)
curves = {}
for pe, ls in [(0, "-"), (10, (0, (5, 2.5)))]:
    efv = np.array([T.Efv(xx, pe) for xx in x])
    est = np.array([T.Estat(xx) for xx in x])
    curves[pe] = (efv, est)
    ax.plot(x, efv, color="#1f4e9e", ls=ls, lw=1.6, zorder=3)
    ax.plot(x, efv + est, color="black", ls=ls, lw=1.4, zorder=4)
ax.plot(x, curves[0][1], color=RED, ls="-", lw=1.6, zorder=3)
for pe, yy in [(10, 51.0), (0, 1.0)]:
    ax.axhline(yy, color="#8a8a8a", ls=(0, (1.0, 1.6)), lw=0.9, zorder=1)
ax.axvline(0.0, color="#a0a0a0", ls=(0, (6, 2, 1.2, 2)), lw=0.8, zorder=1)
onsets = {0: -0.058, 10: 0.033}
for pe, xo in onsets.items():
    yo = 1 + 0.5 * pe ** 2
    ax.plot([xo, xo], [3.2e-3, yo], color="#8a8a8a", lw=0.7, zorder=2)
    ax.plot([xo], [yo], marker="o", ms=5.2, mfc="white", mec="black", mew=1.3, zorder=6, ls="none")
ax.text(-0.0715, 95, r"$\mathrm{Pe}=10$", color="#555555", fontsize=6.0, ha="left", va="center")
ax.text(0.0045, 1.75, r"$\mathrm{Pe}=0$", color="#555555", fontsize=6.0, ha="left", va="center")

ax.set_yscale("log")
ax.set_xlim(-0.0845, 0.0698)
ax.set_ylim(3.0e-3, 4.0e2)
ax.xaxis.set_major_locator(MultipleLocator(0.04))
ax.xaxis.set_minor_locator(MultipleLocator(0.01))
ax.yaxis.set_major_locator(LogLocator(base=10))
ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1))
ax.yaxis.set_minor_formatter(NullFormatter())
ax.tick_params(which="both", direction="in", top=True, right=True, labelsize=6.4)
ax.tick_params(which="major", length=4.5, width=0.8)
ax.tick_params(which="minor", length=2.6, width=0.6)
ax.set_xlabel(r"$x = \phi - \phi_J^{\mathrm{ath}}(\Lambda)$", fontsize=7.2)
ax.set_ylabel(r"$\mathrm{energy}/k_B T$", fontsize=7.2)

# legend (two columns, below the x label)
from matplotlib.lines import Line2D
h_left = [Line2D([], [], color="#1f4e9e", lw=1.8, label=r"$E_{\mathrm{fv}}$"),
          Line2D([], [], color=RED, lw=1.8, label=r"$E_{\mathrm{stat}}$ (any Pe)"),
          Line2D([], [], color="black", lw=1.6, label=r"$E_{\mathrm{fv}} + E_{\mathrm{stat}}$")]
h_right = [Line2D([], [], color="#555555", lw=1.6, ls="-", label=r"$\mathrm{Pe}=0$"),
           Line2D([], [], color="#555555", lw=1.6, ls=(0, (5, 2.5)), label=r"$\mathrm{Pe}=10$"),
           Line2D([], [], color="#8a8a8a", lw=1.0, ls=(0, (1.0, 1.6)), label=r"$k_B T_{\mathrm{eff}}$"),
           Line2D([], [], color="black", marker="o", ms=5.2, mfc="white", mew=1.3, ls="none",
                  label=r"onset $\phi_G$")]
leg1 = fig.legend(handles=h_left, loc="center left", bbox_to_anchor=(600 / W, fy(2730)),
                  frameon=False, fontsize=6.4, handlelength=2.4, labelspacing=0.55)
leg2 = fig.legend(handles=h_right, loc="center left", bbox_to_anchor=(1160 / W, fy(2756)),
                  frameon=False, fontsize=6.4, handlelength=2.4, labelspacing=0.55)

OUT = os.path.join(HERE, "output")
os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, "fig_appE.png"), dpi=600)
fig.savefig(os.path.join(OUT, "fig_appE.pdf"))
for pe in (0, 10):
    xo = onsets[pe]
    print(pe, "sum at onset %.4f" % (T.Efv(xo, pe) + T.Estat(xo)), "kTeff", 1 + 0.5 * pe ** 2)
print("saved")
