import os as _os
_H=_os.path.dirname(_os.path.abspath(__file__))
_WSD=_os.path.normpath(_os.path.join(_H,'..','..','..','data','shared','ws'))
_O=_os.path.normpath(_os.path.join(_H,'..','regen')); _os.makedirs(_O,exist_ok=True)
# v53 (2026-12-10 EST): copy of fig4f_teff/make_figs8_teff.py with the v53 onsets (convention C).
# fig4f_teff (2026-11-27 EST): copy of an earlier plotting script for this figure; only the legend label "Eq. (3)" -> "Hill form" (Eq. (3) is now the log-T_eff form). Output to fig4f_teff only.
#!/usr/bin/env python3
"""SI Fig. S9: Δφ_G vs E_a, this work and Shee et al. (2025). Preview only."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, LogLocator, NullFormatter

OUTS = [Path(_O)]

PHIJ = 0.648          # reported by Wiese et al. (2023)
DPHI1 = 0.68 - PHIJ   # 0.032, fully-active φ_1 of that work

pl = json.loads(Path(_WSD+"/fig4_alldata/v53/figs8/powerlaw_fit_v53.json").read_text())
PE_O = np.array(pl["PES"], float)
DG_O = np.array(pl["DG"], float)
SD_O = np.array(pl["sd"], float)
EA_O = PE_O ** 2

_PL = pl["free_p"]["le5"]
D0_O, A_O, B1_O = _PL["p"][0], _PL["p"][1], _PL["b1"]
H_D0, H_DM, H_PEC, H_M = pl["hill_free"]["p"]

def our_plaw(Ea):
    Ea = np.asarray(Ea, float)
    return D0_O + A_O * np.power(np.maximum(Ea, 0.0), B1_O)

def hill(Ea):
    Pe = np.sqrt(np.maximum(np.asarray(Ea, float), 0.0))
    return H_D0 + H_DM * np.power(Pe, H_M) / (np.power(Pe, H_M) + H_PEC ** H_M)

# boundary digitized from Wiese et al. (2023)
PHI_PRL = np.array([0.635, 0.645, 0.655, 0.655, 0.655, 0.665, 0.665, 0.665, 0.665, 0.665])
A_PRL = np.array([0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50])
DG_PRL = PHI_PRL - PHIJ
EA_PRL = 100.0 * A_PRL
E_PRL = np.full_like(DG_PRL, 0.005)
DG0_PRL = 0.595 - PHIJ  # placeholder used in the free-offset fit; Δφ_G <= -0.048

# free-offset fit to the data of Wiese et al. (2023)
D0_FREE, A_FREE, B1_FREE = 0.5947274227882159 - PHIJ, 0.030152042115891918, 0.22871480808835087

def prl_free(Ea):
    return D0_FREE + A_FREE * np.power(np.maximum(np.asarray(Ea, float), 0.0), B1_FREE)

# ---- style: match other SI figures ----
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["cmr10"],
    "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True,
    "axes.unicode_minus": True,
    "font.size": 9.5,
    "axes.labelsize": 10.5,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 7.0,
    "axes.linewidth": 0.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_O = "#0b6e4f"
C_PRL_FIT = "#b2182b"
C_STAR = "0.35"
C_HILL = "k"

fig, (axL, axR) = plt.subplots(
    1, 2, figsize=(7.083, 3.25), sharey=True,
    gridspec_kw=dict(left=0.10, right=0.985, bottom=0.16, top=0.90,
                     wspace=0.08),
)

def curves(ax, log):
    if log:
        ee = np.logspace(-0.15, 2.42, 500)
        ee_prl = np.logspace(-0.15, np.log10(50), 250)
        ee_prl_x = np.logspace(np.log10(50), np.log10(110), 80)
    else:
        ee = np.linspace(0, 240, 600)
        ee_prl = np.linspace(0, 50, 250)
        ee_prl_x = np.linspace(50, 110, 80)

    ax.plot(ee, hill(ee), color=C_HILL, lw=1.15, zorder=3)
    ax.plot(ee_prl, prl_free(ee_prl), color=C_PRL_FIT, lw=1.25, zorder=3)
    ax.plot(ee_prl_x, prl_free(ee_prl_x), color=C_PRL_FIT, lw=1.0, alpha=0.28, zorder=2)


    ax.errorbar(EA_PRL, DG_PRL, yerr=E_PRL, fmt="o", ms=4.4, color="k",
                ecolor="k", capsize=0, elinewidth=0.8, zorder=6, mew=0.5)
    if not log:
        ax.errorbar([0.0], [DG0_PRL], yerr=[[0.0], [0.005]], fmt="<", ms=5.5,
                    color="0.35", ecolor="0.35", capsize=0, zorder=6, mew=0.6)
        ax.errorbar(EA_O, DG_O, yerr=SD_O, fmt="D", ms=5.0, color=C_O,
                    ecolor=C_O, capsize=0, elinewidth=0.9, zorder=7, mew=0.4)
    else:
        ax.errorbar(EA_O[1:], DG_O[1:], yerr=SD_O[1:], fmt="D", ms=5.0, color=C_O,
                    ecolor=C_O, capsize=0, elinewidth=0.9, zorder=7, mew=0.4)

    # fully active endpoint of Wiese et al. (2023) at Pe=10, behind our Pe=10 point
    ax.plot(100, DPHI1, marker="*", ms=10.5, color=C_STAR, mfc="white",
            mew=0.9, zorder=5, linestyle="none")

    ax.set_ylim(-0.078, 0.068)
    ax.set_xlabel(r"active energy $E_a=\alpha\,\mathrm{Pe}^2$")

curves(axL, log=False)
curves(axR, log=True)

axL.set_xlim(-6, 242)
axL.set_ylabel(r"$\Delta\phi_G=\phi_G-\phi_J^{\mathrm{ath}}$")
axL.set_xticks([0, 50, 100, 150, 200])
axL.xaxis.set_minor_locator(MultipleLocator(10))
axL.set_yticks([-0.06, -0.04, -0.02, 0, 0.02, 0.04, 0.06])

axR.set_xscale("log")
axR.set_xlim(0.72, 300)
axR.xaxis.set_minor_formatter(NullFormatter())

# panel letters, SI style
for ax, lab in ((axL, "a"), (axR, "b")):
    ax.text(-0.12, 1.04, f"({lab})", transform=ax.transAxes,
            fontsize=12, fontname="cmb10", va="bottom", ha="left")


handles = [
    Line2D([], [], ls="none", marker="D", ms=5, color=C_O, mfc=C_O,
           label=r"our work (Fig. 5(f))"),
    Line2D([], [], ls="-", color=C_HILL, lw=1.15,
           label=r"Eq. (S10)"),
    Line2D([], [], ls="none", marker="o", ms=4.4, color="k", mfc="k",
           label=r"active-doped, Fig. 2(g)"),
    Line2D([], [], ls="-", color=C_PRL_FIT, lw=1.25,
           label=r"active-doped, intercept free ($b_1=0.23$)"),
    Line2D([], [], ls="none", marker="<", ms=5.5, color="0.35", mfc="0.35",
           label=r"active-doped, $E_a=0$: $\Delta\phi_G\leq-0.048$"),
    Line2D([], [], ls="none", marker="*", ms=8.5, color=C_STAR, mfc="white", mew=0.9,
           label=r"active-doped, $\phi_1-\phi_J^{\mathrm{ath}}=0.032$"),
]
axR.legend(handles=handles, frameon=False, loc="lower right",
           handlelength=2.2, handletextpad=0.4, labelspacing=0.22,
           borderaxespad=0.15, fontsize=6.6)

for dest in OUTS:
    dest.mkdir(parents=True, exist_ok=True)
    fig.savefig(dest / "figs8.pdf")
    fig.savefig(dest / "figs8.png", dpi=720)
    print("wrote", dest / "figs8.pdf")
