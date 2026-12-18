import os as _os
_H=_os.path.dirname(_os.path.abspath(__file__))
_WSD=_os.path.normpath(_os.path.join(_H,'..','..','..','data','shared','ws'))
_O=_os.path.normpath(_os.path.join(_H,'..','regen')); _os.makedirs(_O,exist_ok=True)
#!/usr/bin/env python3
"""SI Fig. S7 (shear-rate window of the composition grid, and preparation), replotted 2026-12-15.
(a-d) phi=0.69, Pe=10, N=1000: flow curves recomputed from VACC stresslog.h5 of all 2475 finished jobs
      (read-only extraction extract_flow_phi069_pe10.py -> flow_phi069_pe10_vacc.csv; estimator of
      shear_yield_stress.py: |latter-half mean of pressure_tensor[:,1]| averaged over five realizations).
      HB fits with hb_fit.fit_hb_rms (relative RMS <= 5%, sigma_Y >= 1e-6) over five rates (1e-6..1e-2)
      and four rates (1e-5..1e-2). Reproduces the published classification (64 and 74 solid states).
(e,f) passive preparation data in data/shared/ws/kT1e5_equil_check/runs, plotting code of
      editor_appeal_20261125/figs8work/figs8ef.py (unchanged data and styling).
Changes vs. the published figure: Computer Modern math, sans-serif text, no state counts in titles, 720 dpi.
"""
import sys, json, glob, warnings, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
from scipy.optimize import curve_fit
sys.path.insert(0, _WSD+"/si_update_20261215/yieldS_L_scripts_copy")
from hb_fit import fit_hb_rms, accept_sigma_y, hb_model, N_MIN, N_MAX
plt.rcParams.update({"mathtext.fontset": "cm", "font.family": "sans-serif", "font.size": 9,
    "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9, "axes.formatter.use_mathtext": True,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True})
H = _WSD+"/si_update_20261215/s7/"; O = _O+"/"
D = pd.read_csv(H + "flow_phi069_pe10_vacc.csv")
D["gd"] = 10.0 ** D.shear; D["a"] = D.sigma_signed.abs()
F = D.groupby(["alpha", "beta", "shear"]).agg(gd=("gd", "first"), sig=("a", "mean"), sem=("a", "sem")).reset_index()
def rawfit(g, s):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p, _ = curve_fit(hb_model, g, s, p0=(s.min(), max((s[-1] - s.min()) / g[-1] ** .5, 1e-12), .5),
                         bounds=([0, 0, N_MIN], [np.inf, np.inf, N_MAX]), maxfev=20000)
    return p
rows = []; FITS = {}
for (a, b), g in F.groupby(["alpha", "beta"]):
    g = g.sort_values("gd")
    s5, _, p5 = fit_hb_rms(g.gd.values, g.sig.values); ok5 = p5 is not None and accept_sigma_y(s5)
    g4 = g[g.shear >= -5]
    s4, _, p4 = fit_hb_rms(g4.gd.values, g4.sig.values); ok4 = p4 is not None and accept_sigma_y(s4)
    rows.append(dict(alpha=round(a, 2), beta=round(b, 2), sY5=s5 if ok5 else np.nan, sY4=s4 if ok4 else np.nan))
    FITS[(round(a, 2), round(b, 2))] = (rawfit(g.gd.values, g.sig.values), rawfit(g4.gd.values, g4.sig.values), g)
R = pd.DataFrame(rows); R.to_csv(O + "sigmaY_5rate_4rate.csv", index=False)
print("solid 5 rates:", R.sY5.notna().sum(), " solid 4 rates:", R.sY4.notna().sum())
A = np.round(np.arange(0.1, 0.91, 0.1), 2); B = np.round(np.arange(1.0, 2.01, 0.1), 2)
def grid(col):
    Z = np.full((len(B), len(A)), np.nan)
    for _, r in R.iterrows():
        Z[int(round((r.beta - 1.0) / 0.1)), int(round((r.alpha - 0.1) / 0.1))] = r[col]
    return Z
Z5, Z4 = grid("sY5"), grid("sY4"); CH = np.isfinite(Z5) != np.isfinite(Z4)
norm = LogNorm(1e-6, 1e-3); cmap = mpl.colormaps["viridis"]
fig = plt.figure(figsize=(7.2, 8.75))
gs = fig.add_gridspec(3, 2, left=0.085, right=0.885, bottom=0.055, top=0.965, hspace=0.36, wspace=0.27, height_ratios=[1, 1, 0.78])
axa, axb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
axc, axd = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
axe, axf = fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1])
xe = np.r_[A - 0.05, A[-1] + 0.05]; ye = np.r_[B - 0.05, B[-1] + 0.05]
for ax, Z, ttl in ((axa, Z5, r"5 rates, $\dot\gamma=10^{-6}$–$10^{-2}$"), (axb, Z4, r"4 rates, $\dot\gamma=10^{-5}$–$10^{-2}$")):
    ax.set_facecolor("white")
    m = ax.pcolormesh(xe, ye, np.ma.masked_invalid(Z), cmap=cmap, norm=norm, shading="flat")
    for j in range(len(B)):
        for i in range(len(A)):
            if not np.isfinite(Z[j, i]):
                ax.add_patch(Rectangle((xe[i], ye[j]), 0.1, 0.1, facecolor="0.85", edgecolor="none", zorder=1))
                ax.text(A[i], B[j], "F", ha="center", va="center", fontsize=8, zorder=3)
            if CH[j, i]:
                ax.add_patch(Rectangle((xe[i], ye[j]), 0.1, 0.1, facecolor="none", edgecolor="red", lw=1.4, zorder=4))
    for bb in (1.5, 1.6): ax.axhline(bb, color="white", ls="--", lw=0.8, zorder=5)
    ax.set_xlim(xe[0], xe[-1]); ax.set_ylim(ye[0], ye[-1])
    ax.set_xlabel(r"$\alpha$"); ax.set_ylabel(r"$\beta$"); ax.set_title(ttl, fontsize=9.5)
    ax.set_xticks([0.2, 0.4, 0.6, 0.8]); ax.set_yticks([1.0, 1.2, 1.4, 1.6, 1.8, 2.0])
cax = fig.add_axes([0.905, 0.705, 0.018, 0.26]); cb = fig.colorbar(m, cax=cax); cb.set_label(r"$\sigma_Y$")
# (c) cuts along beta = 1.5, 1.6
CC = {1.5: "#1f77b4", 1.6: "#d62728"}; FL5 = {1.5: 2.2e-6, 1.6: 1.4e-6}
for bb in (1.5, 1.6):
    r = R[np.isclose(R.beta, bb)].sort_values("alpha"); c = CC[bb]
    for col, mk, ls, fc, lab in (("sY5", "o", "-", c, rf"$\beta={bb}$, 5 rates"), ("sY4", "s", "--", "white", rf"$\beta={bb}$, 4 rates")):
        y = r[col].values; x = r.alpha.values; ok = np.isfinite(y)
        # connect contiguous runs of solid states
        first = True; i = 0
        while i < len(x):
            if ok[i]:
                j = i
                while j + 1 < len(x) and ok[j + 1]: j += 1
                ax_ = axc.plot(x[i:j + 1], y[i:j + 1], ls=ls, color=c, marker=mk, mfc=fc, mec=c, ms=5, lw=1.4,
                               label=lab if first else None); first = False; i = j + 1
            else: i += 1
        nf = ~ok
        if col == "sY5":
            axc.plot(x[nf], np.full(nf.sum(), FL5[bb]), "v", color=c, ms=5, ls="none")
        else:
            axc.plot(x[nf], np.full(nf.sum(), 1.0e-6), "v", mfc="white", mec=c, ms=5, ls="none")
axc.set_yscale("log"); axc.set_ylim(7e-7, 1.5e-3); axc.set_xlim(0.05, 0.95)
axc.set_xlabel(r"$\alpha$"); axc.set_ylabel(r"$\sigma_Y$")
axc.text(0.5, 0.95, r"$\blacktriangledown$/$\triangledown$: fluid", transform=axc.transAxes, ha="center", va="top", fontsize=8.5)
axc.legend(loc="center left", fontsize=8, frameon=False, bbox_to_anchor=(0.0, 0.45))
# (d) flow curves at beta = 1.5 with both fits
gg = np.logspace(np.log10(5e-7), np.log10(1.5e-2), 200)
for al, c in ((0.3, "#2ca02c"), (0.7, "#d62728"), (0.9, "#1f77b4")):
    p5, p4, g = FITS[(al, 1.5)]
    axd.errorbar(g.gd, g.sig, yerr=g["sem"].values, fmt="o", color=c, ms=5, capsize=0, label=rf"$\alpha={al}$", zorder=3)
    axd.plot(gg, hb_model(gg, *p5), "-", color=c, lw=1.2); axd.plot(gg, hb_model(gg, *p4), "--", color=c, lw=1.2)
axd.set_xscale("log"); axd.set_yscale("log"); axd.set_xlabel(r"$\dot\gamma$"); axd.set_ylabel(r"$\langle\sigma_{xy}\rangle$")
axd.legend(title=r"$\beta=1.5$", fontsize=8, title_fontsize=8, frameon=False, loc="upper left")
# (e,f) preparation runs (figs8ef.py)
Dp = _WSD+"/kT1e5_equil_check/runs/"; CP = {0.60: "#08519c", 0.67: "#2ca02c", 0.69: "#a50f15"}
def load(pat):
    out = []
    for f in sorted(glob.glob(Dp + pat)):
        d = json.load(open(f)); t = np.array([r["t"] for r in d["rec"]])
        out.append((t, np.array([r["U"] for r in d["rec"]]) / 1e-4, np.array([r["Z"] for r in d["rec"]])))
    return out
for phi, gpat, lpat in [(0.60, "k4p60_0*", "L_k4p60_*"), (0.67, "k4p67_0*", "L_k4p67_*"), (0.69, "k4p69_0*", "L_k4p69_*")]:
    S = load(gpat); c = CP[phi]; tg = S[0][0]
    for ax, q in ((axe, 1), (axf, 2)):
        Y = np.array([np.interp(tg, s[0], s[q]) for s in S]); med = np.median(Y, 0); lo, hi = np.percentile(Y, [25, 75], 0); m = tg > 0
        ax.fill_between(tg[m], lo[m], hi[m], color=c, alpha=0.18, lw=0)
        ax.plot(tg[m], med[m], c=c, lw=1.5, label=rf"$\phi={phi:.2f}$ ($n={len(S)}$)")
    for t, U, Zc in load(lpat):
        axe.plot(t[t > 0], U[t > 0], c=c, lw=0.6, alpha=0.9); axf.plot(t[t > 0], Zc[t > 0], c=c, lw=0.6, alpha=0.9)
for ax in (axe, axf):
    ax.set_xscale("log"); ax.set_xlim(1, 1e4); ax.axvline(1000, c="k", ls=":", lw=0.9)
    ax.set_xlabel(r"$t/\tau_0$ (preparation, no shear)")
axe.set_yscale("log"); axe.set_ylabel(r"$E_{\mathrm{pot}}/k_BT$"); axf.set_ylabel(r"$Z$"); axf.axhline(6, c="0.5", lw=0.6, ls="--")
axe.legend(fontsize=8, frameon=False, loc="lower left")
for ax, l in zip((axa, axb, axc, axd, axe, axf), "abcdef"):
    ax.text(-0.15, 1.02, rf"$\mathbf{{({l})}}$", transform=ax.transAxes, fontsize=13.5, va="bottom", ha="left")
fig.savefig(O + "figs7.png", dpi=720); fig.savefig(O + "figs7.pdf")
print("saved")
