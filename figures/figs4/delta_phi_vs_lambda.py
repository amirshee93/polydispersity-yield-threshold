"""Lambda-dependence of the per-mixture onset shifts Delta phi_G and Delta phi_J."""
import os, numpy as np, pandas as pd
from matplotlib.lines import Line2D
from style import *

H = os.path.dirname(os.path.abspath(__file__))
OUTD = os.path.join(H, "output"); os.makedirs(OUTD, exist_ok=True)
R = pd.read_csv(H + "/../../data/figs4/permix_onset_shifts.csv")
LREF = 0.366

fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.05), gridspec_kw=dict(width_ratios=[1.15, 1.15, 1.0]))
rows = []
LL = np.linspace(0.235, 0.55, 50)

for k, (col, lab) in enumerate([
    ("DG", r"$\Delta\phi_G=\phi_G-\phi_J^{\mathrm{ath}}(\Lambda)$"),
    ("DJ", r"$\Delta\phi_J=\phi_J-\phi_J^{\mathrm{ath}}(\Lambda)$"),
]):
    ax = axs[k]
    for pe in PES:
        m, c = ST[pe]
        g = R[R.Pe == pe]
        L = g.Lambda.values
        y = g[col].values
        A = np.vstack([np.ones_like(L), L - LREF]).T
        cf = np.linalg.lstsq(A, y, rcond=None)[0]
        r = y - A @ cf
        se = np.sqrt((r**2).sum() / (len(L) - 2) / ((L - LREF)**2).sum())
        rows.append(dict(Pe=pe, onset=col, n=len(L), b=cf[1], b_se=se, value_at_Lref=cf[0]))
        # Consistent with Fig. 5(f) and panel (c): filled = Delta phi_G (and merged Pe=10,15), open = Delta phi_J (Pe<=5)
        filled = (k == 0) or (pe >= 10)
        is_merged = (k == 1) and (pe >= 10)
        ms = 4.2 if m != "p" else 4.8
        ax.errorbar(
            L, y, yerr=g[col + "_err"],
            fmt=m, ms=ms, mfc=c if filled else "white", mec=c, mew=0.95,
            ecolor=c, elinewidth=0.6, ls="none", zorder=5 if is_merged else 4,
        )
        ax.plot(
            LL, cf[0] + cf[1] * (LL - LREF),
            color=c, lw=0.95, ls=(0, (3, 1.6)) if is_merged else "-",
            zorder=3,
        )
    ax.axhline(0, color="0.55", lw=0.6, ls=":", zorder=1)
    ax.set_xlabel(r"$\Lambda$")
    ax.set_ylabel(lab, labelpad=2)
    ax.set_xlim(0.225, 0.56)
    ax.set_xticks([0.25, 0.35, 0.45, 0.55])

axs[0].set_ylim(-0.075, 0.075)
axs[1].set_ylim(0.005, 0.076)
axs[1].set_yticks([0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07])
axs[1].text(
    0.04, 0.96,
    "filled symbols:\nmerged onset\n" + r"$\Delta\phi_J=\Delta\phi_G$",
    transform=axs[1].transAxes, fontsize=6.6, va="top", ha="left", linespacing=1.18,
)

# Top shared Pe legend
h = [Line2D([], [], ls="none", marker=ST[p][0], ms=4.8, mfc=ST[p][1], mec=ST[p][1], label=rf"$\mathrm{{Pe}}={p}$") for p in PES]
fig.legend(
    handles=h, fontsize=7.6, frameon=False, loc="upper center",
    bbox_to_anchor=(0.5, 1.005), ncol=6, handletextpad=0.2, columnspacing=1.4,
)

S = pd.DataFrame(rows)
S.to_csv(os.path.join(OUTD, "delta_phi_vs_lambda_slopes.csv"), index=False)

# (c) residual slopes vs Pe
ax = axs[2]
for col, mk_fill in [("DG", True), ("DJ", False)]:
    s = S[S.onset == col]
    for _, r in s.iterrows():
        pe = int(r.Pe)
        if col == "DJ" and pe >= 10:
            continue  # merged onset: b_J = b_G identically, shown once as filled marker (matching Fig. 5f)
        m, c = ST[pe]
        off = 0.0 if pe >= 10 else (-0.25 if col == "DG" else 0.25)
        ax.errorbar(
            pe + off, r.b, yerr=r.b_se,
            fmt=m, ms=5.0, mfc=c if mk_fill else "white", mec=c, mew=1.0,
            ecolor=c, elinewidth=0.8, ls="none", zorder=4,
        )

ax.axhline(0.070, color="0.25", lw=0.9, ls="--", zorder=1)
ax.text(7.5, 0.0725, r"$\mathrm{d}\phi_J^{\mathrm{ath}}/\mathrm{d}\Lambda = 0.070$", fontsize=6.8, ha="center", va="bottom", color="0.2")
ax.axhline(0, color="0.55", lw=0.6, ls=":", zorder=1)
ax.set_xlabel(r"$\mathrm{Pe}$")
ax.set_ylabel(r"slope $b=\mathrm{d}\Delta\phi/\mathrm{d}\Lambda$", labelpad=2)
ax.set_xlim(-1.2, 16.5)
ax.set_xticks([0, 5, 10, 15])
ax.set_ylim(-0.004, 0.086)
ax.set_yticks([0.00, 0.02, 0.04, 0.06, 0.08])
ax.legend(
    handles=[
        Line2D([], [], ls="none", marker="o", ms=5.0, mfc="0.35", mec="0.35", label=r"$b_G$"),
        Line2D([], [], ls="none", marker="o", ms=5.0, mfc="white", mec="0.35", mew=1.0, label=r"$b_J$"),
    ],
    fontsize=7.2, frameon=False, loc="lower right", bbox_to_anchor=(0.99, 0.06), handletextpad=0.3, borderaxespad=0.3,
)

for a, t in zip(axs, "abc"):
    panel_letter(a, t)
cm_ticks(axs)
fig.tight_layout(w_pad=1.2, rect=(0, 0, 1, 0.93))

fig.savefig(OUTD + "/figs4.png", dpi=400)
fig.savefig(OUTD + "/figs4.pdf")
print(S.round(4).to_string())
