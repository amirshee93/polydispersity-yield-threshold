#!/usr/bin/env python3
"""New Fig. 1 for Shee & Yue, "Polydispersity sets the yield threshold as activity carries it from glass to jamming".
Single-column figure (8.7 cm wide) = old Fig. 1(a) only: Four-component mixture under simple shear (Lees-Edwards),
ray-cast pre-shear configuration at phi = 0.69, alpha = 0.70, beta = 1.50 (realization idx0), species key, self-propulsion sketch.
Drawing code is identical to make_fig1_final.py (old Fig. 1(a)); only the canvas (single column) and a uniform geometric
magnification G of the drawing (and 1.1x font size) are new.  Data: GSD frame of the Fixed_Density project (HOOMD-blue, VACC).
Usage: python3 fig1_new.py [outdir]
"""
import os, sys, json, hashlib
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
SNAP = os.path.join(_H, "..", "..", "..", "data", "shared", "fig1c_snapshots")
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
FS_T, FS_L, FS_A, FS_P = 7.5 * 1.1, 9.0 * 1.1, 7.5 * 1.1, 11.0 * 1.1     # fonts 1.1x those of old Fig. 1 (pt at print size)

def radii(a, b):
    R0 = 0.5; RS = R0 / (a + (1 - a) * b ** 3) ** (1 / 3); return np.array([RS, 2 ** .5 * RS, b * RS, 2 ** .5 * b * RS])
def load_gsd(a, b, idx):
    fn = f"{SNAP}/equil_phi0.69_alpha{a:.2f}_beta{b:.2f}_idx{idx}.gsd"
    with gsd.hoomd.open(fn, "r") as t:
        f = t[-1]; pos = np.asarray(f.particles.position, float); tid = np.asarray(f.particles.typeid, int); L = float(f.configuration.box[0])
    PROV[os.path.basename(fn)] = dict(sha256_16=sha(fn), N=int(len(pos)), L=L)
    return pos, radii(a, b)[tid], tid, L

# ------------------------------------------------------------------ canvas: single column 8.7 cm
G = 1.40                                   # uniform magnification of the old Fig. 1(a) drawing (inch coordinates below are the old ones)
W1 = 8.7 / 2.54                            # 3.425 in
H1G = 2.16                                 # canvas height in old-drawing inches
H1 = H1G * G
fig = plt.figure(figsize=(W1, H1))
ov = fig.add_axes([0, 0, 1, 1]); ov.set_xlim(-0.10, W1 / G - 0.10); ov.set_ylim(0, H1G); ov.axis("off")
def letter(x, y, s): ov.text(x, y, f"({s})", fontsize=FS_P, fontname="cmb10", ha="left", va="top")
R1 = 1.44
tile_top = 1.76; tile_bot = tile_top - R1
H = H1G; TOP = 0.0; R1T = 0.40

# ------------------------------------------------------------------ (a) ray-cast 3D configuration
LIGHT = np.array([-0.45, 0.55, 0.70]); LIGHT = LIGHT / np.linalg.norm(LIGHT)
HV = LIGHT + np.array([0, 0, 1.0]); HV = HV / np.linalg.norm(HV)
def shade_sprite(npx, base):
    u = (np.arange(npx) + 0.5) / npx * 2 - 1; X, Y = np.meshgrid(u, -u)
    r2 = X ** 2 + Y ** 2; m = r2 <= 1; Zn = np.sqrt(np.clip(1 - r2, 0, 1))
    N = np.stack([X, Y, Zn], -1); lam = np.clip(N @ LIGHT, 0, 1); spec = np.clip(N @ HV, 0, 1) ** 40
    rgb = np.clip(np.asarray(to_rgb(base))[None, None] * (0.38 + 0.70 * lam[..., None]) + 0.30 * spec[..., None], 0, 1)
    return np.dstack([rgb, m.astype(float)])

def raycast(pos, rad, tid, L, npx=900):
    s = npx / L; img = np.ones((npx, npx, 3)); depth = np.full((npx, npx), -np.inf); ident = np.full((npx, npx), -1)
    pts = []
    for i in range(len(pos)):              # periodic images in x, y so the face is complete
        for sx in (-1, 0, 1):
            for sy in (-1, 0, 1):
                p = pos[i] + np.array([sx * L, sy * L, 0])
                if abs(p[0]) - rad[i] < L / 2 and abs(p[1]) - rad[i] < L / 2: pts.append((i, p))
    cols = [np.asarray(to_rgb(SP[k])) for k in "ABCD"]
    for i, p in pts:
        r = rad[i]; cx = (p[0] + L / 2) * s; cy = (L / 2 - p[1]) * s; rp = r * s
        x0, x1 = max(int(cx - rp) - 1, 0), min(int(cx + rp) + 2, npx); y0, y1 = max(int(cy - rp) - 1, 0), min(int(cy + rp) + 2, npx)
        if x0 >= x1 or y0 >= y1: continue
        X, Y = np.meshgrid(np.arange(x0, x1) + 0.5, np.arange(y0, y1) + 0.5)
        dx = (X - cx) / rp; dy = -(Y - cy) / rp; r2 = dx * dx + dy * dy; m = r2 <= 1
        nz = np.sqrt(np.clip(1 - r2, 0, 1)); zs = p[2] + r * nz
        sub = depth[y0:y1, x0:x1]; upd = m & (zs > sub)
        if not upd.any(): continue
        N = np.stack([dx, dy, nz], -1); lam = np.clip(N @ LIGHT, 0, 1); spec = np.clip(N @ HV, 0, 1) ** 40
        cue = 0.80 + 0.20 * np.clip((zs + L / 2) / L, 0, 1)      # mild depth cue
        rgb = np.clip(cols[tid[i]][None, None] * ((0.38 + 0.70 * lam) * cue)[..., None] + 0.30 * spec[..., None], 0, 1)
        sub[upd] = zs[upd]; img[y0:y1, x0:x1][upd] = rgb[upd]; ident[y0:y1, x0:x1][upd] = i
    edge = np.zeros_like(ident, bool)
    edge[:, 1:] |= ident[:, 1:] != ident[:, :-1]; edge[1:, :] |= ident[1:, :] != ident[:-1, :]
    img[edge] *= 0.45
    return img

pa, ra, ta, La = load_gsd(0.70, 1.50, 0)
IMG = raycast(pa, ra, ta, La)
S_A = 1.30; ax0 = 0.70; ay_top = tile_top - 0.02; ay0 = ay_top - S_A
ov.imshow(IMG, extent=(ax0, ax0 + S_A, ay0, ay_top), interpolation="lanczos", zorder=2)
sh = 0.17   # sheared periodic cell (Lees-Edwards)
ov.add_patch(Polygon([(ax0 - sh, ay0), (ax0 + S_A - sh, ay0), (ax0 + S_A + sh, ay_top), (ax0 + sh, ay_top)], closed=True,
                     fc="none", ec="#0F7C78", lw=1.0, ls=(0, (3, 2)), zorder=3))
ov.add_patch(Rectangle((ax0, ay0), S_A, S_A, fc="none", ec="#262626", lw=0.6, zorder=3))
ov.add_patch(FancyArrowPatch((ax0 + 0.20, ay_top + 0.12), (ax0 + S_A - 0.05, ay_top + 0.12), arrowstyle="-|>", mutation_scale=9,
                             lw=1.3, color="#D35400", shrinkA=0, shrinkB=0, zorder=4))
ov.text(ax0 + 0.5 * S_A + 0.08, ay_top + 0.19, r"$\mathbf{v}=\dot{\gamma}\,y\,\mathbf{e}_x$", fontsize=FS_A + 0.5, ha="center", va="bottom")
# species key: true relative radii at beta = 1.50
Rk = radii(0.70, 1.50); kx = 0.20; ksc = 0.15 / Rk[3]
ky = ay_top - 0.10; ybr = []
for k, nm in enumerate("ABCD"):
    rr = Rk[k] * ksc; top_k = ky; ky -= rr
    ov.imshow(shade_sprite(80, SP[nm]), extent=(kx - rr, kx + rr, ky - rr, ky + rr), interpolation="lanczos", zorder=3)
    ov.add_patch(Circle((kx, ky), rr, fc="none", ec="#404040", lw=0.4, zorder=4))
    ov.text(kx + 0.18, ky, nm, fontsize=FS_A, ha="left", va="center")
    ky -= rr; ybr.append((top_k, ky)); ky -= 0.05
for (y0_, y1_, lab, col) in ((ybr[0][0], ybr[1][1], "S", "#3C6EA8"), (ybr[2][0], ybr[3][1], "L", "#C0601E")):
    xb = 0.50; ov.plot([xb - 0.03, xb, xb, xb - 0.03], [y0_, y0_, y1_, y1_], color=col, lw=0.8)
    ov.text(xb + 0.04, 0.5 * (y0_ + y1_), lab, fontsize=FS_L, color=col, ha="left", va="center", fontweight="bold")
# self-propulsion sketch + axes
by = tile_bot - 0.13
ov.add_patch(FancyArrowPatch((0.10, by - 0.10), (0.10, by + 0.12), arrowstyle="-|>", mutation_scale=6, lw=0.8, color="k", shrinkA=0, shrinkB=0))
ov.add_patch(FancyArrowPatch((0.10, by - 0.10), (0.36, by - 0.10), arrowstyle="-|>", mutation_scale=6, lw=0.8, color="k", shrinkA=0, shrinkB=0))
ov.text(0.10, by + 0.13, r"$y$", fontsize=FS_A, ha="center", va="bottom"); ov.text(0.39, by - 0.10, r"$x$", fontsize=FS_A, ha="left", va="center")
cx, cy, rr = 1.22, by - 0.02, 0.085
tt = np.linspace(0, 1, 80); xs = cx - rr - 0.50 * (1 - tt); ys = cy + 0.035 * np.sin(2 * np.pi * 1.7 * (1 - tt))
ov.plot(xs, ys, color="#8a8a8a", lw=0.8, ls=(0, (2, 1.4)), zorder=2)
ov.imshow(shade_sprite(80, SP["B"]), extent=(cx - rr, cx + rr, cy - rr, cy + rr), zorder=3)
ov.add_patch(Circle((cx, cy), rr, fc="none", ec="#404040", lw=0.4, zorder=4))
ov.add_patch(FancyArrowPatch((cx, cy), (cx + rr + 0.32, cy), arrowstyle="-|>", mutation_scale=7, lw=1.3, color="k", shrinkA=0, shrinkB=0, zorder=5))
ov.text(cx + rr + 0.35, cy, r"$v_0\,\mathbf{n}_i$", fontsize=FS_A + 0.5, ha="left", va="center")
ov.add_patch(FancyArrowPatch((cx + 0.07, cy + rr + 0.03), (cx - 0.07, cy + rr + 0.03), connectionstyle="arc3,rad=0.9", arrowstyle="-|>",
                             mutation_scale=5, lw=0.8, color="k", shrinkA=0, shrinkB=0))
ov.text(cx + 0.11, cy + rr + 0.07, r"$D_r$", fontsize=FS_A + 0.5, ha="left", va="bottom")
# single-panel figure: no panel letter
# letter(0.0, H1G - 0.01, "a")

os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, "fig1_new.png"), dpi=400); fig.savefig(os.path.join(OUT, "fig1_new.pdf"))
PROV.update(figure_size_in=[round(W1, 3), round(H1, 3)], figure_size_cm=[8.7, round(H1 * 2.54, 2)], snapshot_root=SNAP, magnification=G, font_scale=1.1)
json.dump(PROV, open(os.path.join(OUT, "fig1_new_provenance.json"), "w"), indent=1)
print("fig1_new", round(W1 * 2.54, 2), "x", round(H1 * 2.54, 2), "cm")
