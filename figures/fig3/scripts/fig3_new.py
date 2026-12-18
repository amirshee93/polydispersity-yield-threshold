#!/usr/bin/env python3
"""New Fig. 3 for Shee & Yue, "Polydispersity sets the yield threshold as activity carries it from glass to jamming".
Two-column figure (17.8 cm wide).  Row 1, panel (a) = old Fig. 1(b): pre-shear mid-plane slices at beta = 1.50 for alpha = 0.30, 0.70, 0.90,
spanning the full width.  Row 2, panels (b,c) = old Fig. 2(a,b): backbone coordination z_bb^D and small-particle share of the contact force.
Row 1 is redrawn from the simulation GSD frames with the plotting code of make_fig1_final.py (old Fig. 1(b)); tiles are enlarged to the
full width (bond line widths 1.3x, fonts 1.2x, same force-to-width mapping in all tiles).  Row 2 is cropped from the published PNG of
the old Fig. 2 (see old_fig2_crops.py for why) with the letters re-assigned.
Usage: python3 fig3_new.py [outdir]
"""
import os, sys, csv, json, hashlib
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_fig1_unjam")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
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
import old_fig2_crops as C
from PIL import Image

_H = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(_H, "..", "regen")
os.makedirs(OUT, exist_ok=True)
ROOT = os.path.join(_H, "..", "..", "..", "data", "shared", "Fixed_Density")          # N=1000 data/
SNAP = os.path.join(_H, "..", "..", "..", "data", "shared", "fig1c_snapshots")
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
SK = 1.3                                                            # slice line-width magnification (tiles are 1.5x larger than before)
FS_T, FS_L, FS_A, FS_P = 7.5 * 1.2, 9.0 * 1.2, 7.5 * 1.2, 15.0     # fonts 1.2x old Fig. 1; panel letter 15 pt = size of the letters in row 2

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
assert np.isfinite(Z1).all()
def regime(a, b):
    return "fluid" if Z1[list(BETAS).index(round(b, 2)), list(ALPHAS).index(round(a, 2))] > 0.5 else "solid"
def radii(a, b):
    R0 = 0.5; RS = R0 / (a + (1 - a) * b ** 3) ** (1 / 3); return np.array([RS, 2 ** .5 * RS, b * RS, 2 ** .5 * b * RS])
def load_gsd(a, b, idx):
    fn = f"{SNAP}/equil_phi0.69_alpha{a:.2f}_beta{b:.2f}_idx{idx}.gsd"
    with gsd.hoomd.open(fn, "r") as t:
        f = t[-1]; pos = np.asarray(f.particles.position, float); tid = np.asarray(f.particles.typeid, int); L = float(f.configuration.box[0])
    PROV[os.path.basename(fn)] = dict(sha256_16=sha(fn), N=int(len(pos)), L=L)
    return pos, radii(a, b)[tid], tid, L
KAPPA, EPS = 0.01, 1.0
def morse_force(r, r0):
    U0 = EPS / np.expm1(KAPPA * r0) ** 2; e1 = np.exp(-KAPPA * (r - r0)); return np.where(r < r0, 2 * KAPPA * U0 * (e1 * e1 - e1), 0.0)
def slab_data(a, b, idx, half=0.5):
    """Mid-plane slab |z| <= half (one mean diameter 2R_0 = 1) of a pre-shear GSD frame; force contacts r < R_i + R_j."""
    pos, rad, tid, L = load_gsd(a, b, idx); small = tid <= 1
    sel = np.nonzero(np.abs(pos[:, 2]) <= half)[0]
    segs = {"ll": [], "ss": [], "ls": []}; fs = {"ll": [], "ss": [], "ls": []}
    for ii in range(len(sel)):
        i = sel[ii]
        for j in sel[ii + 1:]:
            d = pos[j] - pos[i]; d -= L * np.round(d / L); r = np.linalg.norm(d); r0 = rad[i] + rad[j]
            if r >= r0: continue
            f = float(morse_force(r, r0)); p1 = pos[i, :2]; p2 = p1 + d[:2]
            key = "ss" if (small[i] and small[j]) else ("ll" if (not small[i] and not small[j]) else "ls")
            segs[key].append([p1, p2]); fs[key].append(f)
            if np.any(np.abs(p2) > L / 2):   # bond crosses the periodic boundary: also draw it from the image of j
                segs[key].append([pos[j, :2], pos[j, :2] - d[:2]]); fs[key].append(f)
    return dict(pos=pos, rad=rad, small=small, L=L, sel=sel, segs=segs, fs=fs)
def slab_draw(ax, D, fref):
    pos, rad, small, L, sel = D["pos"], D["rad"], D["small"], D["L"], D["sel"]
    order = sel[np.argsort(pos[sel, 2])]
    circ, fc = [], []
    for i in order:                       # periodic images so particles cut by the box edge are completed
        for sx in (-1, 0, 1):
            for sy in (-1, 0, 1):
                c = pos[i, :2] + L * np.array([sx, sy])
                if abs(c[0]) - rad[i] < L / 2 and abs(c[1]) - rad[i] < L / 2:
                    circ.append(Circle(c, rad[i])); fc.append((*to_rgb(FAM_S if small[i] else FAM_L), 0.50))
    ax.add_collection(PatchCollection(circ, facecolors=fc, edgecolors=[(0.25, 0.25, 0.25, 0.55)] * len(circ), linewidths=0.35 * SK, zorder=2))
    for key, col, z in (("ls", BOND_LS, 3), ("ll", BOND_LL, 4), ("ss", BOND_SS, 4)):
        if not D["segs"][key]: continue
        w = np.clip((np.array(D["fs"][key]) / fref) ** 0.85, 0.15, 1.3) * 2.6 * SK     # identical mapping in all three slices
        ax.add_collection(LineCollection(D["segs"][key], colors=col, linewidths=w * (0.55 if key == "ls" else 1.0), capstyle="round", zorder=z))
    ax.set_xlim(-L / 2, L / 2); ax.set_ylim(-L / 2, L / 2); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values(): s_.set_linewidth(0.8); s_.set_color("#262626")
    return dict(n_slab=int(len(sel)), bonds={k: len(v) for k, v in D["fs"].items()},
                f_median={k: (float(np.median(v)) if v else None) for k, v in D["fs"].items()})
SLABS = [(0.30, 1), (0.70, 0), (0.90, 3)]
SD = {a: slab_data(a, 1.50, idx) for a, idx in SLABS}
FREF = float(np.percentile(np.concatenate([np.array(SD[a]["fs"][k]) for a in SD for k in ("ll", "ss", "ls")]), 90))
PROV["slab_force_ref_p90_all_three"] = FREF

# ------------------------------------------------------------------ row 2: crops of old Fig. 2(a,b), letters (b), (c)
DPI = 400
W = 7.0
left = C.panel("a", "b"); right = C.panel("b", "c")            # old (a) -> printed "(b)", old (b) -> printed "(c)"
row2 = C.row_canvas(left, right)
sc = (W * DPI) / row2.shape[1]
row2_img = np.asarray(Image.fromarray(row2).resize((int(W * DPI), int(round(row2.shape[0] * sc))), Image.LANCZOS))
H2 = row2_img.shape[0] / DPI

# ------------------------------------------------------------------ row 1 geometry (inches)
TOP = 0.04; T1 = 0.44; M = 0.06; GAP = 0.12
TW = (W - 2 * M - 2 * GAP) / 3                                   # square slice tiles spanning the full width
LEGH = 0.34; G12 = 0.06
H = TOP + T1 + TW + LEGH + G12 + H2
fig = plt.figure(figsize=(W, H), dpi=DPI)
def ax_in(x, y, w, h, **kw): return fig.add_axes([x / W, y / H, w / W, h / H], **kw)
ov = ax_in(0, 0, W, H); ov.set_xlim(0, W); ov.set_ylim(0, H); ov.axis("off")
tile_top = H - TOP - T1; tile_bot = tile_top - TW
for k, (a, idx) in enumerate(SLABS):
    xl = M + k * (TW + GAP); axb = ax_in(xl, tile_bot, TW, TW)
    PROV[f"slab_alpha{a:.2f}"] = slab_draw(axb, SD[a], FREF)
    rg = regime(a, 1.50); xc = xl + TW / 2
    ov.text(xc + 0.07, tile_top + 0.22, rg.capitalize(), fontsize=FS_L, fontweight="bold", color=COLC[rg], ha="center", va="bottom")
    ov.plot([xc - 0.27], [tile_top + 0.30], marker=MK[rg], ms=6.8, mfc=COLC[rg], mec="w", mew=0.7, ls="none")
    ov.text(xc, tile_top + 0.03, rf"$\alpha={a:.2f}$", fontsize=FS_A + 0.5, ha="center", va="bottom")
ov.text(0.0, H - TOP + 0.005, "(a)", fontsize=FS_P, fontname="cmb10", ha="left", va="top")
ly = tile_bot - 0.17; lx = M + 0.06
def seg_(x, c, w=0.30, lw=2.4): ov.plot([x, x + w], [ly, ly], color=c, lw=lw, solid_capstyle="butt")
seg_(lx, BOND_LL); ov.text(lx + 0.35, ly, "L\u2013L", fontsize=FS_A, va="center")
seg_(lx + 0.95, BOND_SS); ov.text(lx + 1.30, ly, "S\u2013S", fontsize=FS_A, va="center")
seg_(lx + 1.90, BOND_LS, lw=1.3); ov.text(lx + 2.25, ly, "L\u2013S", fontsize=FS_A, va="center")
ov.text(W - M, ly, r"contact width $\propto$ pair force", fontsize=FS_A, va="center", ha="right", color="#404040")
axr = ax_in(0, 0, W, H2); axr.imshow(row2_img, aspect="auto", interpolation="none"); axr.axis("off")   # row 2 (pixel-exact in the PNG)

os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, "fig3_new.png"), dpi=DPI); fig.savefig(os.path.join(OUT, "fig3_new.pdf"), dpi=DPI)
PROV.update(figure_size_in=[W, round(H, 3)], figure_size_cm=[round(W * 2.54, 2), round(H * 2.54, 2)], row2_source=C.SRC, row2_scale_to_300dpi_original=round(sc * 300 / DPI, 4))
json.dump(PROV, open(os.path.join(OUT, "fig3_new_provenance.json"), "w"), indent=1)
print("fig3_new", round(W * 2.54, 2), "x", round(H * 2.54, 2), "cm; row2 px", row2_img.shape)
