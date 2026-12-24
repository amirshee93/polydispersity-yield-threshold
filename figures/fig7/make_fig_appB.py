"""Fig. 7 (fig_appB): counting rules for Z = z_tot, z_bb^C and z_bb^D.
Particle positions/radii follow the original sketch (panel pixel coordinates);
bonds are the contact graph, pruned with the Appendix B rules."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "mathtext.fontset": "cm",
    "text.antialiased": True,
    "patch.antialiased": True,
    "lines.antialiased": True,
    "pdf.fonttype": 42,
})

OUT = os.path.dirname(os.path.abspath(__file__))
W, H = 2040, 2130
PANELS = {"a": (36, 124), "b": (1064, 124), "c": (36, 1172)}
PW = PH = 940  # panel size in px (frames 6 px)

# type, x, y, r in panel-a pixel coordinates (y down)
PARTS = [
    ("S", 192.0, 75.8, 140.1),    # 0
    ("L", 462.3, 79.5, 148.9),    # 1
    ("S", 736.8, 290.2, 99.4),    # 2  step-2 removal in (b)
    ("S", 553.0, 293.4, 99.2),    # 3  step-1 removal in (b)
    ("L", 319.6, 333.6, 148.8),   # 4
    ("S", 133.1, 482.7, 99.1),    # 5
    ("S", 300.9, 576.6, 99.2),    # 6
    ("L", 604.3, 585.2, 210.7),   # 7
    ("S", 122.8, 660.8, 99.4),    # 8
    ("L", 311.8, 879.9, 210.6),   # 9  one-sided removal in (c)
    ("L", -93.0, -73.5, 193.5),   # 10
    ("S", 730.1, 48.3, 140.4),    # 11
    ("L", 951.8, 24.5, 77.0),     # 12
    ("S", 903.1, 197.3, 99.2),    # 13
    ("L", 27.6, 280.4, 150.7),    # 14
    ("S", 907.3, 447.7, 125.8),   # 15
    ("S", 17.5, 563.6, 45.3),     # 16
    ("L", 931.4, 723.2, 148.8),   # 17
    ("S", 29.3, 819.8, 89.0),     # 18
    ("S", 1045.9, 1005.9, 165.7), # 19
    ("L", 262.0, -80.0, 150.0),   # 20 above panel, bonded to 0
    ("L", 390.0, -70.0, 150.0),   # 21 above panel, bonded to 1
    ("S", 520.0, -60.0, 140.0),   # 22 above panel, bonded to 1
    ("L", -125.0, 560.0, 150.0),  # 23 left of panel, bonded to 5
    ("L", -115.0, 575.0, 150.0),  # 24 left of panel, bonded to 8
]
N = len(PARTS)
EVAL = (51.5, 886.5, 53.5, 887.5)  # dashed evaluated region

def ratio(i, j):
    _, xi, yi, ri = PARTS[i]
    _, xj, yj, rj = PARTS[j]
    return np.hypot(xi - xj, yi - yj) / (ri + rj)

def inside(i):
    _, x, y, _ = PARTS[i]
    return EVAL[0] <= x <= EVAL[1] and EVAL[2] <= y <= EVAL[3]

# Bonds drawn in the sketch (panel a). Strict contacts r_ij < R_i + R_j, including
# the bonds to neighbours whose centres lie outside the panel (20-24).
strict = {(0, 1), (0, 4), (0, 10), (0, 14), (0, 20),
          (1, 3), (1, 4), (1, 11), (1, 21), (1, 22),
          (2, 3), (2, 13), (2, 15),
          (3, 4), (3, 7),
          (4, 5), (4, 6), (4, 14),
          (5, 6), (5, 8), (5, 14), (5, 23),
          (6, 7), (6, 8), (6, 9),
          (7, 9), (7, 15), (7, 17),
          (8, 9), (8, 18), (8, 24),
          (9, 18),
          (11, 12), (11, 13), (12, 13), (15, 17), (17, 19)}
# the dotted bond in (c): within 1.02 (R_i + R_j) but not a strict contact
near = {(2, 11)}

def neighbours(bonds):
    nb = {i: set() for i in range(N)}
    for i, j in bonds:
        nb[i].add(j); nb[j].add(i)
    return nb

def prune_C(bonds):
    """Iteratively remove evaluated particles with z_i < 4."""
    alive = set(range(N)); steps = []
    while True:
        nb = neighbours({(i, j) for i, j in bonds if i in alive and j in alive})
        rem = [i for i in alive if inside(i) and len(nb[i]) < 4]
        if not rem:
            break
        for i in rem:
            steps.append((i, len(nb[i])))
        alive -= set(rem)
    return alive, steps

def one_sided(i, nb):
    """All contacts within one half-plane (angles spanning <= 180 deg)."""
    if len(nb[i]) == 0:
        return True
    _, xi, yi, _ = PARTS[i]
    ang = sorted(np.arctan2(PARTS[j][2] - yi, PARTS[j][1] - xi) for j in nb[i])
    if len(ang) == 1:
        return True
    gaps = [ang[k + 1] - ang[k] for k in range(len(ang) - 1)]
    gaps.append(ang[0] + 2 * np.pi - ang[-1])
    return max(gaps) >= np.pi - 1e-9

def prune_D(bonds):
    alive = set(range(N)); steps = []
    while True:
        nb = neighbours({(i, j) for i, j in bonds if i in alive and j in alive})
        rem = [i for i in alive if inside(i) and (len(nb[i]) < 4 or one_sided(i, nb))]
        if not rem:
            break
        for i in rem:
            steps.append((i, len(nb[i])))
        alive -= set(rem)
    return alive, steps

alive_b, steps_b = prune_C(strict)
bonds_c = strict | near
alive_c, steps_c = prune_D(bonds_c)
nb_a = neighbours(strict)
nb_b = neighbours({p for p in strict if p[0] in alive_b and p[1] in alive_b})
nb_c = neighbours({p for p in bonds_c if p[0] in alive_c and p[1] in alive_c})
print("strict contacts", len(strict), "near", sorted(near))
print("z panel a:", [len(nb_a[i]) for i in range(N)])
print("panel b removed:", steps_b, "z:", [len(nb_b[i]) for i in range(N)])
print("panel c removed:", steps_c, "z:", [len(nb_c[i]) for i in range(N)])

# ---------------- drawing ----------------
SFILL, SEDGE = "#c5d8ed", "#5b7fa8"
LFILL, LEDGE = "#f7d5b8", "#c08a5c"
C_LL, C_SS, C_LS = "#8c2d04", "#08306b", "#9a9a9a"
GREY_D = "#8a8a8a"

def bond_color(i, j):
    ti, tj = PARTS[i][0], PARTS[j][0]
    if ti == "L" and tj == "L": return C_LL
    if ti == "S" and tj == "S": return C_SS
    return C_LS

fig = plt.figure(figsize=(3.4, 3.55), dpi=600)

def panel_axes(key):
    x0, y0 = PANELS[key]
    ax = fig.add_axes([x0 / W, 1 - (y0 + PH) / H, PW / W, PH / H])
    ax.set_xlim(0, PW); ax.set_ylim(PH, 0); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.75); s.set_color("black")
    ax.set_clip_on(True)
    return ax

def draw_panel(key, alive, nb, bonds, removed_labels, dotted=()):
    ax = panel_axes(key)
    clip = Rectangle((0, 0), PW, PH, transform=ax.transData)
    # particles
    for i, (t, x, y, r) in enumerate(PARTS):
        if i in alive:
            c = Circle((x, y), r, facecolor=SFILL if t == "S" else LFILL,
                       edgecolor=SEDGE if t == "S" else LEDGE, linewidth=1.1, zorder=2)
        else:
            c = Circle((x, y), r, facecolor="white", edgecolor=GREY_D,
                       linewidth=1.0, linestyle=(0, (2.2, 2.2)), zorder=2.5)
        c.set_clip_path(clip)
        ax.add_patch(c)
    # bonds
    for i, j in sorted(bonds):
        if i not in alive or j not in alive:
            continue
        _, xi, yi, _ = PARTS[i]; _, xj, yj, _ = PARTS[j]
        ax.plot([xi, xj], [yi, yj], color=bond_color(i, j), linewidth=1.9,
                solid_capstyle="butt", zorder=3, clip_path=clip)
    for i, j in dotted:
        _, xi, yi, _ = PARTS[i]; _, xj, yj, _ = PARTS[j]
        ax.plot([xi, xj], [yi, yj], color=C_SS, linewidth=2.0,
                linestyle=(0, (1.2, 1.6)), zorder=3.2, clip_path=clip)
    # evaluated region
    ev = Rectangle((EVAL[0], EVAL[2]), EVAL[1] - EVAL[0], EVAL[3] - EVAL[2],
                   fill=False, edgecolor="#8c8c8c", linewidth=0.8,
                   linestyle=(0, (4, 3)), zorder=4)
    ax.add_patch(ev)
    # numbers
    for i in range(N):
        if not inside(i):
            continue
        _, x, y, r = PARTS[i]
        if i in alive:
            lab, col = str(len(nb[i])), "black"
        elif i in removed_labels:
            lab, col = str(removed_labels[i]), "#9a9a9a"
        else:
            continue
        ax.add_patch(Circle((x, y), 25, facecolor="white", edgecolor="white",
                            linewidth=0.5, zorder=5,
                            alpha=1.0 if i in alive else 0.0))
        ax.text(x, y, lab, ha="center", va="center", fontsize=5.92,
                fontweight="bold", color=col, zorder=6)
    return ax

rem_b = {i: z for i, z in steps_b}
rem_c = {i: z for i, z in steps_c}
ax_a = draw_panel("a", set(range(N)), nb_a, strict, {})
ax_b = draw_panel("b", alive_b, nb_b, strict, rem_b)
ax_c = draw_panel("c", alive_c, nb_c, bonds_c, rem_c, dotted=sorted(near))

# step labels in (b)
order = {i: k + 1 for k, (i, z) in enumerate(steps_b)}
for i, k in order.items():
    _, x, y, r = PARTS[i]
    ax_b.text(x, y + 36, f"step {k}", ha="center", va="center", fontsize=4.48,
              style="italic", color="#8a8a8a", zorder=6)
# 'one-sided' label in (c)
if steps_c:
    i = steps_c[0][0]
    _, x, y, r = PARTS[i]
    ax_c.text(x + 8, y - 62, "one-sided", ha="center", va="center", fontsize=4.64,
              style="italic", color="#8a8a8a", zorder=6)

# titles
def fy(y): return 1 - y / H
fs_t = 6.6
fig.text(500 / W, fy(86), r"(a) $Z \equiv z_{\mathrm{tot}}$", ha="center", va="center", fontsize=fs_t)
fig.text(1530 / W, fy(86), r"(b) $z_{\mathrm{bb}}^{\mathrm{C}}$", ha="center", va="center", fontsize=fs_t)
fig.text(500 / W, fy(1124), r"(c) $z_{\mathrm{bb}}^{\mathrm{D}}$", ha="center", va="center", fontsize=fs_t)

def sample(x0, x1, y, **kw):
    fig.add_artist(plt.Line2D([x0 / W, x1 / W], [fy(y), fy(y)], transform=fig.transFigure, **kw))
sample(714, 893, 55, color="black", lw=1.4, linestyle=(0, (4.8, 2.2)))
sample(1742, 1921, 55, color="#cb77a6", lw=1.4, linestyle=(0, (5, 1.5, 1.2, 1.5)))
sample(714, 891, 1102, color="#11a47c", lw=1.2, linestyle=(0, (1.0, 1.3)))

# legend
lx0, lx1 = 1190, 1860
rows_y = [1372, 1459, 1546, 1633, 1720, 1815, 1913, 2007]
sx0, sx1 = 1218, 1320
tx = 1360
def L2(x0, x1, y, **kw):
    fig.add_artist(plt.Line2D([x0 / W, x1 / W], [fy(y), fy(y)], transform=fig.transFigure, **kw))
fig.text(1190 / W, fy(1279), r"number on particle: $z_i$", ha="left", va="center", fontsize=6.4)
for (yy, fill, edge) in [(rows_y[0], SFILL, SEDGE), (rows_y[1], LFILL, LEDGE)]:
    fig.add_artist(Circle(((sx0 + sx1) / 2 / W, fy(yy)), 0, transform=fig.transFigure))
# circles in legend: use axes-free patches with display aspect correction
from matplotlib.patches import Ellipse
def legend_disk(yy, fill, edge):
    cx = (sx0 + sx1) / 2
    rx = 33
    fig.add_artist(Ellipse((cx / W, fy(yy)), 2 * rx / W, 2 * rx / H, transform=fig.transFigure,
                           facecolor=fill, edgecolor=edge, linewidth=1.3))
legend_disk(rows_y[0], SFILL, SEDGE)
legend_disk(rows_y[1], LFILL, LEDGE)
fig.text(tx / W, fy(rows_y[0]), "S", ha="left", va="center", fontsize=6.4)
fig.text(tx / W, fy(rows_y[1]), "L", ha="left", va="center", fontsize=6.4)
L2(sx0, sx1, rows_y[2], color=C_LL, lw=1.5)
L2(sx0, sx1, rows_y[3], color=C_SS, lw=1.5)
L2(sx0, sx1, rows_y[4], color=C_LS, lw=1.5)
L2(sx0, sx1, rows_y[5], color=C_SS, lw=1.3, linestyle=(0, (1.0, 1.0)))
fig.text(tx / W, fy(rows_y[2]), u"L\u2013L", ha="left", va="center", fontsize=6.4)
fig.text(tx / W, fy(rows_y[3]), u"S\u2013S", ha="left", va="center", fontsize=6.4)
fig.text(tx / W, fy(rows_y[4]), u"L\u2013S", ha="left", va="center", fontsize=6.4)
fig.text(tx / W, fy(rows_y[5]), r"within $1.02\,(R_i+R_j)$", ha="left", va="center", fontsize=6.4)
fig.add_artist(Ellipse(((sx0 + sx1) / 2 / W, fy(rows_y[6])), 2 * 36 / W, 2 * 36 / H,
                       transform=fig.transFigure, facecolor="white", edgecolor=GREY_D,
                       linewidth=0.8, linestyle=(0, (1.6, 1.6))))
fig.text(tx / W, fy(rows_y[6]), "removed", ha="left", va="center", fontsize=6.4)
L2(sx0, sx1, rows_y[7], color="#8c8c8c", lw=0.9, linestyle=(0, (4, 3)))
fig.text(tx / W, fy(rows_y[7]), "evaluated region", ha="left", va="center", fontsize=6.4)

OUT = os.path.join(OUT, "output")
os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, "fig_appB.png"), dpi=600)
fig.savefig(os.path.join(OUT, "fig_appB.pdf"))
print("saved")
