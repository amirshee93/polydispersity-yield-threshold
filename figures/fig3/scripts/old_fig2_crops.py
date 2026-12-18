"""Panels (a)-(d) of the *old* Fig. 2 (contact-network figure, label fig3 in main.tex; Overleaf file fig2.png, 3231 x 2016 px, 300 dpi),
cropped from the Overleaf PNG, with the in-figure panel letters re-assigned.

Why cropped, not regenerated: the Overleaf fig2.png is the end of a long chain of raster edits
(label_unify/glass_to_solid.py, hatched-cell recolouring, title edits ...) applied to the output of
the original contact-network plotting script, whose inputs (fig3a/out/*, yieldS_L/out/yield_species.csv) no longer exist on the box and whose
current output no longer matches the published panels (legend, titles, 'Solid' labels differ).  The crops are therefore pixel-exact
copies of the published panels; only the letters are swapped (existing letter images of the same figure are moved, nothing is redrawn).
"""
import numpy as np
from PIL import Image

import os
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "old_fig2_overleaf_raster.png")
IM = np.array(Image.open(SRC).convert("RGB"))
# tight ink boxes (x0, y0, x1, y1) of the printed panel letters "(a)" .. "(d)" (verified by column/row ink profiles)
LAB = {"a": (245, 16, 337, 106), "b": (1949, 16, 2047, 106), "c": (248, 1041, 336, 1134), "d": (1949, 1041, 2047, 1137)}
PAD = 5
# panel crops: rows (top row a,b ; bottom row c,d), columns (left, right); each crop is 1513 x 960 px
ROWS = {"top": (8, 968), "bot": (1029, 1989)}
COLS = {"left": (14, 1527), "right": (1718, 3231)}
# ink extent of the panel graphics inside each crop (columns), used to butt the two crops together
INK = {"left": (29, 1457), "right": (1733, 3198)}

def panel(letter_old, letter_new):
    """Crop of old panel letter_old whose printed letter is replaced by the printed letter letter_new (same figure, same style)."""
    row = "top" if letter_old in "ab" else "bot"; col = "left" if letter_old in "ac" else "right"
    y0, y1 = ROWS[row]; x0, x1 = COLS[col]
    cr = IM[y0:y1, x0:x1].copy()
    tx0, ty0, tx1, ty1 = LAB[letter_old]; sx0, sy0, sx1, sy1 = LAB[letter_new]
    # erase the old letter (white), then paste the new one with its top-left ink corner on the old one's
    ex0 = tx0 - PAD - x0; ex1 = max(tx1, tx0 + (sx1 - sx0)) + PAD - x0 + 1
    ey0 = ty0 - PAD - y0; ey1 = max(ty1, ty0 + (sy1 - sy0)) + PAD - y0 + 1
    cr[ey0:ey1, ex0:ex1] = 255
    patch = IM[sy0 - PAD:sy1 + PAD + 1, sx0 - PAD:sx1 + PAD + 1]
    py0 = ty0 - PAD - y0; px0 = tx0 - PAD - x0
    region = cr[py0:py0 + patch.shape[0], px0:px0 + patch.shape[1]]
    cr[py0:py0 + patch.shape[0], px0:px0 + patch.shape[1]] = np.minimum(region, patch)   # patch is on white; keeps anything already there
    return cr

def row_canvas(left, right, gap_px=160, margin_px=15):
    """Butt a left and a right crop (ink-to-ink gap gap_px) on white; returns RGB array."""
    lx0, lx1 = INK["left"][0] - COLS["left"][0], INK["left"][1] - COLS["left"][0]
    rx0, rx1 = INK["right"][0] - COLS["right"][0], INK["right"][1] - COLS["right"][0]
    wl = lx1 - lx0 + 1; wr = rx1 - rx0 + 1
    Wt = margin_px + wl + gap_px + wr + margin_px
    h = left.shape[0]
    cv = np.full((h, Wt, 3), 255, np.uint8)
    cv[:, margin_px:margin_px + wl] = left[:, lx0:lx1 + 1]
    cv[:, margin_px + wl + gap_px:margin_px + wl + gap_px + wr] = right[:, rx0:rx1 + 1]
    return cv
