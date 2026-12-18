#!/usr/bin/env python3
"""New Fig. 2 for Shee & Yue = old Fig. 1(c-f), two-column (17.8 cm) figure; panels re-lettered (a)-(d).
(a,b) KDE stress PDFs of |sigma_xy| at gdot = 1e-6 along beta = 1.50 and alpha = 0.70; (c) stress skewness S_sigma map;
(d) Herschel-Bulkley yield stress sigma_Y map.  phi = 0.69, Pe = 10, N = 1000 (N = 8000 for dashed contours).
Plotting code is that of make_fig1_final.py panels (c)-(f); only the vertical stacking and the panel letters are new
(the cut markers "(c)", "(d)" inside the maps are renamed "(a)", "(b)" to point at the new PDF panels).
Usage: python3 fig2_new.py [outdir]
"""
import os, sys, csv, json, hashlib
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_fig1_unjam")
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import TwoSlopeNorm, LogNorm, ListedColormap, to_rgb
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch, Polygon
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullFormatter, Formatter, FixedLocator
from scipy.interpolate import griddata
import gsd.hoomd

_H = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(_H, "..", "regen")
os.makedirs(OUT, exist_ok=True)
ROOT = os.path.join(_H, "..", "..", "..", "data", "shared", "Fixed_Density")          # N=1000 data/ and N=8000 LargeN/
PHI, PE, GD = 0.69, 10.0, 1e-6
ALPHAS = np.round(np.arange(0.1, 0.9 + 1e-9, 0.1), 2)
BETAS = np.round(np.arange(1.0, 2.0 + 1e-9, 0.1), 2)
# ------------------------------------------------------------------ style
mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Nimbus Sans", "DejaVu Sans"],
    "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": True,
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8,
    "axes.linewidth": 0.7, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
    "xtick.major.size": 3.0, "ytick.major.size": 3.0, "xtick.minor.size": 1.7, "ytick.minor.size": 1.7,
    "hatch.linewidth": 0.45,
})
FS_T, FS_L, FS_A, FS_P = 7.5, 9.0, 7.5, 11.0
SOLID, FLUID = "#6A3D9A", "#1B7837"          # regime colours (PRGn ends): purple / green
MK = {"solid": "s", "fluid": "o"}
COLC = {"solid": SOLID, "fluid": FLUID}
SP = {"A": "#B9D3EE", "B": "#6E9BCB", "C": "#F7C99B", "D": "#E08A45"}   # S family blues, L family oranges
FAM_S, FAM_L = "#8DB3DD", "#F0AD72"
BOND_LL, BOND_SS, BOND_LS = "#8C2D04", "#08306B", "#9A9A9A"
RED = "#D7191C"
DASH = (0, (3.2, 2.0))

class CM(Formatter):
    """Tick numbers in Computer Modern (math) font."""
    def __init__(self, f): self.f = f
    def set_axis(self, axis): super().set_axis(axis); self.f.set_axis(axis)
    def set_locs(self, locs): self.f.set_locs(locs)
    def __call__(self, x, pos=None):
        t = self.f(x, pos)
        if not t: return t
        return "$" + t.replace("\\mathdefault", "").replace("$", "") + "$"

def cmticks(ax):
    for a in (ax.xaxis, ax.yaxis): a.set_major_formatter(CM(a.get_major_formatter()))

def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]
PROV = {}
# ------------------------------------------------------------------ data
def skew_map(d):
    Z = np.full((len(BETAS), len(ALPHAS)), np.nan)
    for i, a in enumerate(ALPHAS):
        for j, b in enumerate(BETAS):
            fn = f"{d}/stats_phi_{PHI:.2f}_Pe_{PE:.1f}_alpha_{a:.2f}_beta_{b:.3f}.csv"
            rows = [r for r in csv.DictReader(open(fn))]
            sr = np.array([float(r["Shear Rate"]) for r in rows]); sk = np.array([float(r["Skewness"]) for r in rows])
            k = np.argmin(abs(np.log10(sr / GD))); assert abs(sr[k] / GD - 1) < 1e-6
            Z[j, i] = sk[k]
    return Z
Z1 = skew_map(ROOT + "/data/shear_stress_fluctuations")
Z8 = skew_map(ROOT + "/LargeN/shear_stress_fluctuations")
assert np.isfinite(Z1).all() and np.isfinite(Z8).all()

def regime(a, b):
    return "fluid" if Z1[list(BETAS).index(round(b, 2)), list(ALPHAS).index(round(a, 2))] > 0.5 else "solid"

def load_pdf(a, b):
    fn = f"{ROOT}/data/shear_stress_pdfs/phi_{PHI:.2f}_Pe_{PE:.1f}_alpha_{a:.2f}_beta_{b:.3f}_gdot_1.0e-06.csv"
    d = np.genfromtxt(fn, delimiter=",", names=True); return d["sigma_xy"], d["pdf"]

def moments(a, b):
    R = np.array([1, 2 ** .5, b, 2 ** .5 * b]); w = np.array([a / 2, a / 2, (1 - a) / 2, (1 - a) / 2])
    m = (w * R).sum(); v = (w * (R - m) ** 2).sum(); return np.sqrt(v) / m, (w * (R - m) ** 3).sum() / v ** 1.5

def read_sigY(fn):
    M = {}
    for r in csv.DictReader(open(fn)):
        if abs(float(r["phi"]) - PHI) > 1e-9 or abs(float(r["Pe"]) - PE) > 1e-9: continue
        try: v = float(r["yield_stress"])
        except ValueError: v = np.nan
        M[(round(float(r["alpha"]), 2), round(float(r["beta"]), 2))] = v
    return M
def sigY_fit(M, thr=1e-6):
    rows = [(a, b, v) for (a, b), v in M.items() if np.isfinite(v) and v >= thr]
    X = np.array([[1, *(lambda d, s: (d, s * d * d))(*moments(a, b))] for a, b, _ in rows]); y = np.array([v for *_, v in rows]) * 1e4
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    return (lambda a, b: (lambda d, s: c[0] + c[1] * d + c[2] * s * d * d)(*moments(a, b))), c, len(rows)
Y1 = read_sigY(ROOT + "/data/yield_stress/yield_data.csv"); Y8 = read_sigY(ROOT + "/LargeN/yield_stress/yield_data.csv")
assert len(Y1) == 99 and len(Y8) == 99
f1, c1, n1 = sigY_fit(Y1); f8, c8, n8 = sigY_fit(Y8)
SY = np.array([[Y1[(a, b)] for a in ALPHAS] for b in BETAS])
SOLIDY = np.isfinite(SY) & (SY >= 1e-6)
PROV["sigY_fit_N1000"] = dict(c=list(map(float, c1)), n_solid=n1); PROV["sigY_fit_N8000"] = dict(c=list(map(float, c8)), n_solid=n8)
smin, smax = float(np.nanmin(SY[SOLIDY])), float(np.nanmax(SY[SOLIDY])); PROV["sigY_range_solid"] = [smin, smax]


# ------------------------------------------------------------------ figure geometry (inches)
W = 7.0
TOP = 0.06
T2 = 0.24; H2 = 1.62; XL2 = 0.36                         # row 1 (PDFs)
T3 = 0.26; H3 = 1.84; XL3 = 0.36; LEG = 0.40            # row 2 (maps) + legend
H = TOP + T2 + H2 + XL2 + T3 + H3 + XL3 + LEG
fig = plt.figure(figsize=(W, H))
def ax_in(x, y, w, h, **kw): return fig.add_axes([x / W, y / H, w / W, h / H], **kw)
ov = ax_in(0, 0, W, H); ov.set_xlim(0, W); ov.set_ylim(0, H); ov.axis("off")
def letter(x, y, s): fig.text(x / W, y / H, f"({s})", fontsize=FS_P, fontname="cmb10", ha="left", va="top")
XA, XB = 0.62, 4.02                 # left edges of left / right plot columns
AW = 2.36                           # plot-axes width

# ------------------------------------------------------------------ (a,b) stress PDFs
y3 = LEG + XL3
y2 = y3 + H3 + T3 + XL2
# ------------------------------------------------------------------ (c,d) stress PDFs
XLIM, YLIM = (1e-5, 3e-3), (1e1, 5e3)
MKX = np.logspace(-4.6, -2.75, 7)
RE_SOLID = "#3F007D"     # re-entrant solid at large alpha (small-particle backbone): darkest purple, open squares
def shades(n, which):
    cmap = plt.cm.Purples if which == "solid" else plt.cm.Greens
    return [cmap(v) for v in (np.linspace(0.35, 0.72, n) if which == "solid" else np.linspace(0.40, 0.95, n))]
def arc_marks(x, p, phase, step=0.24):
    """Indices of points evenly spaced in arc length along the curve in axes-fraction (log-log) units."""
    X = (np.log10(x) - np.log10(XLIM[0])) / np.log10(XLIM[1] / XLIM[0]); Y = (np.log10(p) - np.log10(YLIM[0])) / np.log10(YLIM[1] / YLIM[0])
    ok = (X > 0.03) & (X < 0.97) & (Y > 0.03) & (Y < 0.97)
    sarc = np.r_[0, np.cumsum(np.hypot(np.diff(X), np.diff(Y)))]
    tg = np.arange(sarc[ok].min() + phase * step, sarc[ok].max(), step) if ok.any() else []
    ii = np.unique([np.argmin(abs(sarc - t)) for t in tg]).astype(int)
    return ii[ok[ii]] if len(ii) else ii
def pdf_panel(ax, states, vary):
    reent = [s for s in states if vary == "alpha" and regime(*s) == "solid" and s[0] > 0.6]
    groups = {"solid": [s for s in states if regime(*s) == "solid" and s not in reent], "fluid": [s for s in states if regime(*s) == "fluid"]}
    colour = {s: RE_SOLID for s in reent}
    for g, lst in groups.items():
        for s, c in zip(lst, shades(len(lst), g)): colour[s] = c
    keys = []
    for k, s in enumerate(states):
        x, p = load_pdf(*s); m = (x > 0) & (p > 0); x, p = x[m], p[m]; g = regime(*s); c = colour[s]; re_ = s in reent
        ax.plot(x, p, "-", color=c, lw=1.35 if re_ else 1.15, zorder=3 + 0.01 * k)
        ii = arc_marks(x, p, (k * 0.37) % 1.0)
        ax.plot(x[ii], p[ii], MK[g], ms=3.4, mfc="w" if re_ else c, mec=c if re_ else "w", mew=0.9 if re_ else 0.45, ls="none", zorder=4 + 0.01 * k)
        keys.append((s, g, c, re_))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(*XLIM); ax.set_ylim(*YLIM)
    ax.xaxis.set_minor_locator(LogLocator(10, subs=np.arange(2, 10))); ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_locator(LogLocator(10, subs=np.arange(2, 10))); ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r"$|\sigma_{xy}|$", fontsize=FS_L, labelpad=1); ax.tick_params(labelsize=FS_T, pad=2.5, which="both")
    cmticks(ax)
    p0 = ax.get_position(); kx0 = p0.x1 * W + 0.07; n = len(keys); dy = min(0.148, (p0.height * H - 0.18) / n)
    ytop = p0.y1 * H - 0.02
    ov.text(kx0 + 0.18, ytop, r"$\alpha$" if vary == "alpha" else r"$\beta$", fontsize=FS_L, ha="center", va="top")
    for k, (s, g, c, re_) in enumerate(keys[::-1]):
        yk = ytop - 0.20 - k * dy
        ov.plot([kx0, kx0 + 0.16], [yk, yk], color=c, lw=1.35 if re_ else 1.2)
        ov.plot([kx0 + 0.08], [yk], MK[g], ms=3.4, mfc="w" if re_ else c, mec=c if re_ else "w", mew=0.9 if re_ else 0.45)
        lab = ("$%.2f$" % s[0]) if vary == "alpha" else ("$%.1f$" % s[1])
        ov.text(kx0 + 0.21, yk, lab, fontsize=FS_T, va="center", ha="left")
axc = ax_in(XA, y2, AW, H2); axd = ax_in(XB, y2, AW, H2)
pdf_panel(axc, [(a, 1.50) for a in ALPHAS], "alpha"); pdf_panel(axd, [(0.70, b) for b in BETAS], "beta")
axc.set_ylabel(r"$P(|\sigma_{xy}|)$", fontsize=FS_L, labelpad=1); axd.set_ylabel(r"$P(|\sigma_{xy}|)$", fontsize=FS_L, labelpad=1)
axc.set_title(r"$\beta=1.50,\ \dot{\gamma}=10^{-6}$", fontsize=FS_L, pad=3); axd.set_title(r"$\alpha=0.70,\ \dot{\gamma}=10^{-6}$", fontsize=FS_L, pad=3)
letter(0.02, y2 + H2 + T2 + 0.02, "a"); letter(XB - 0.58, y2 + H2 + T2 + 0.02, "b")

# ------------------------------------------------------------------ (e,f) composition maps
def edges(v): v = np.asarray(v, float); m = 0.5 * (v[1:] + v[:-1]); return np.r_[v[0] - (m[0] - v[0]), m, v[-1] + (v[-1] - m[-1])]
Ae, Be = edges(ALPHAS), edges(BETAS)
AA, BB = np.meshgrid(ALPHAS, BETAS)
fa = np.linspace(Ae[0], Ae[-1], 320); fb = np.linspace(Be[0], Be[-1], 320); FA, FB = np.meshgrid(fa, fb)
def fine(Z):
    """Cubic interpolation between cell centres; within the outer half-cells the value is held at the edge cell's value
    (the same constant-cell representation as the colour map), so contours reach the border without extrapolated data."""
    return griddata((AA.ravel(), BB.ravel()), Z.ravel(),
                    (np.clip(FA, ALPHAS[0], ALPHAS[-1]), np.clip(FB, BETAS[0], BETAS[-1])), method="cubic")
F1, F8 = fine(Z1), fine(Z8)
halo = [pe.Stroke(linewidth=2.4, foreground="white"), pe.Normal()]
def s_contours(ax):
    for F, ls in ((F1, "-"), (F8, DASH)):
        cs = ax.contour(FA, FB, F, levels=[0.5], colors="k", linestyles=[ls], linewidths=1.0, zorder=6); cs.set_path_effects(halo)
def marks(ax):
    kw = dict(color="#5A5A5A", lw=0.8, ls=(0, (1, 1.5)), zorder=5)
    ax.plot([Ae[0], Ae[-1]], [1.5, 1.5], **kw); ax.plot([0.7, 0.7], [Be[0], Be[-1]], **kw)
    for a in (0.30, 0.70, 0.90):
        g = regime(a, 1.5); ax.plot(a, 1.5, MK[g], ms=6.5, mfc=COLC[g], mec="w", mew=1.1, zorder=9, path_effects=[pe.Stroke(linewidth=2.6, foreground="k"), pe.Normal()])
    lab = [pe.withStroke(linewidth=2.4, foreground="w")]
    ax.text(Ae[0] + 0.01, 1.5 + 0.02, "(a)", fontsize=FS_A, fontweight="bold", color="k", ha="left", va="bottom", zorder=9, path_effects=lab)
    ax.text(0.7 + 0.015, Be[-1] - 0.02, "(b)", fontsize=FS_A, fontweight="bold", color="k", ha="left", va="top", zorder=9, path_effects=lab)
axe = ax_in(XA, y3, AW, H3); axf = ax_in(XB, y3, AW, H3)
mE = axe.pcolormesh(Ae, Be, Z1, cmap="PRGn", norm=TwoSlopeNorm(vmin=0.0, vcenter=0.5, vmax=1.0), shading="flat")
FLUIDS = Z1 > 0.5                                     # fluid = S_sigma > 0.5 (same rule as every other panel)
assert not np.any(~FLUIDS & ~SOLIDY)                  # every state without a resolved sigma_Y is fluid by S_sigma
axf.pcolormesh(Ae, Be, np.ma.masked_where(SOLIDY, np.ones_like(SY)), cmap=ListedColormap(["#EAF5E6"]), shading="flat", zorder=1)
axf.pcolor(Ae, Be, np.ma.masked_where(~FLUIDS, np.ones_like(SY)), cmap=ListedColormap([(0, 0, 0, 0)]), hatch="////",
           edgecolor="#7FB77F", linewidth=0, zorder=3)
PROV["fluid_cells_with_resolved_sigY"] = [(float(a), float(b), float(SY[j, i])) for j, b in enumerate(BETAS) for i, a in enumerate(ALPHAS) if FLUIDS[j, i] and SOLIDY[j, i]]
NORMY = mpl.colors.Normalize(vmin=0.0, vmax=8e-4); assert smax <= 8e-4
cmY = ListedColormap(plt.cm.Purples(np.linspace(0.10, 1.0, 256)))
mF = axf.pcolormesh(Ae, Be, np.ma.masked_where(~SOLIDY, SY), cmap=cmY, norm=NORMY, shading="flat", zorder=2)
for ax in (axe, axf):
    ax.set_xlim(Ae[0], Ae[-1]); ax.set_ylim(Be[0], Be[-1])
    ax.set_xticks([0.2, 0.4, 0.6, 0.8]); ax.set_yticks([1.0, 1.2, 1.4, 1.6, 1.8, 2.0])
    ax.xaxis.set_minor_locator(FixedLocator(ALPHAS)); ax.yaxis.set_minor_locator(FixedLocator(BETAS))
    ax.tick_params(labelsize=FS_T, pad=2.5, which="both")
    ax.set_xlabel(r"$\alpha=N_{\mathrm{S}}/N$", fontsize=FS_L, labelpad=1); ax.set_ylabel(r"$\beta=R_{\mathrm{L}}/R_{\mathrm{S}}$", fontsize=FS_L, labelpad=1)
    s_contours(ax); marks(ax); cmticks(ax)
for A_f, ls in ((f1, "-"), (f8, DASH)):
    P = np.vectorize(A_f)(FA, FB); axf.contour(FA, FB, P, levels=[1e-6 * 1e4], colors=[RED], linestyles=[ls], linewidths=1.4, zorder=7)
axe.set_title(r"Stress skewness $\mathcal{S}_\sigma$ at $\dot{\gamma}=10^{-6}$", fontsize=FS_L, pad=3)
axf.set_title(r"Yield stress $\sigma_Y$", fontsize=FS_L, pad=3)
txt = [pe.withStroke(linewidth=2.2, foreground="w")]
for ax in (axe, axf):
    ax.text(0.22, 1.18, "Solid", color="w", fontsize=FS_L, fontweight="bold", ha="center", va="center", zorder=9,
            path_effects=[pe.withStroke(linewidth=2.4, foreground=SOLID)])
    ax.text(0.64, 1.83, "Fluid", color="w", fontsize=FS_L, fontweight="bold", ha="center", va="center", zorder=9,
            path_effects=[pe.withStroke(linewidth=2.4, foreground=FLUID)])
def cbar(ax, m, ticks, labels, title, extend="neither"):
    p0 = ax.get_position(); cax = ax_in(p0.x1 * W + 0.08, p0.y0 * H, 0.09, p0.height * H)
    cb = fig.colorbar(m, cax=cax, extend=extend, extendfrac=0.04); cb.set_ticks(ticks); cb.set_ticklabels(labels); cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=FS_T, length=2.2, pad=2, direction="out"); cb.outline.set_linewidth(0.5)
    if title.startswith("ROT:"): cb.set_label(title[4:], fontsize=FS_L, labelpad=3)
    else: cb.ax.set_title(title, fontsize=FS_L, pad=4, loc="left")
    return cb
cb1 = cbar(axe, mE, [0, 0.25, 0.5, 0.75, 1.0], [r"$0$", r"$0.25$", r"$0.5$", r"$0.75$", r"$1$"], r"$\mathcal{S}_\sigma$", extend="both")
cb1.ax.axhline(0.5, color="k", lw=1.0)
cb2 = cbar(axf, mF, [0, 2e-4, 4e-4, 6e-4, 8e-4], [r"$0$", r"$2$", r"$4$", r"$6$", r"$8$"], "ROT:" + r"$\sigma_Y\ (10^{-4})$")
letter(0.02, y3 + H3 + T3 + 0.02, "c"); letter(XB - 0.58, y3 + H3 + T3 + 0.02, "d")

hnd = [Line2D([], [], marker="s", ms=5, mfc=SOLID, mec="w", ls="none", label=r"solid ($\mathcal{S}_\sigma\leq0.5$)"),
       Line2D([], [], marker="o", ms=5, mfc=FLUID, mec="w", ls="none", label=r"fluid ($\mathcal{S}_\sigma>0.5$)"),
       Line2D([], [], color="k", lw=1.0, label=r"$\mathcal{S}_\sigma=0.5$, $N=1000$"),
       Line2D([], [], color="k", lw=1.0, ls=DASH, label=r"$\mathcal{S}_\sigma=0.5$, $N=8000$"),
       Line2D([], [], color=RED, lw=1.4, label=r"fitted $\sigma_Y=10^{-6}$, $N=1000$"),
       Line2D([], [], color=RED, lw=1.4, ls=DASH, label=r"fitted $\sigma_Y=10^{-6}$, $N=8000$")]
fig.legend(handles=hnd, loc="lower center", ncol=3, fontsize=FS_A, frameon=False, bbox_to_anchor=(0.5, 0.0),
           columnspacing=1.6, handlelength=2.2, handletextpad=0.5, labelspacing=0.3, borderaxespad=0.1)

os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, "fig2_new.pdf")); fig.savefig(os.path.join(OUT, "fig2_new.png"), dpi=400)
PROV.update(figure_size_in=[W, round(H, 3)], data_root=ROOT,
            regimes_a=[(float(a), regime(a, 1.5)) for a in ALPHAS], regimes_b=[(float(b), regime(0.7, b)) for b in BETAS],
            n_compositions=int(Z1.size), n_solid_sigY=int(SOLIDY.sum()))
json.dump(PROV, open(os.path.join(OUT, "fig2_new_provenance.json"), "w"), indent=1)
print("size", W, round(H, 3), "solid sigY range", smin, smax, "n_solid", int(SOLIDY.sum()))
