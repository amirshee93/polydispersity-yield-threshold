#!/usr/bin/env python3
"""figs3_new = current SI Fig. S3 (figs3.png) + percolation-topology map (old main Fig. 2(c)).

Layout (two rows of four), letters (a)-(h) in reading order:
  top:    (a) z_tot^equil [old S3(a)]  (b) z_tot^shear [old S3(b)]  (c) relative change [old S3(c)]  (d) percolation topology [old main Fig. 2(c)]
  bottom: (e) z_SS [old S3(d)]  (f) z_LL [old S3(e)]  (g) S^peak [old S3(f)]  (h) z_bb^C [old S3(g)]
All panels are crops (see si_merge_common.py).  Output 17.8 cm wide, 400 dpi.
"""
import sys
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import numpy as np
from PIL import Image
from si_merge_common import *

S3 = load("figs3.png"); F2 = load("fig2.png"); S1 = load("figs1.png")

LS3 = {"a": (25, 30, 170, 165), "b": (1742, 30, 1896, 165), "c": (3403, 35, 3542, 169),
       "d": (63, 1448, 214, 1582), "e": (1326, 1468, 1468, 1602), "f": (2648, 1468, 2768, 1602),
       "g": (3863, 1478, 4011, 1604)}
LF2 = {"c": (248, 1041, 336, 1126)}
LS1 = {"h": (3443, 2978, 3592, 3107)}

P = {
 "S3a": dict(img="S3", crop=(16, 22, 1558, 1322), axes=(199, 145, 1399, 1167), letter="a"),
 "S3b": dict(img="S3", crop=(1733, 22, 3280, 1322), axes=(1921, 145, 3121, 1167), letter="b"),
 "S3c": dict(img="S3", crop=(3394, 22, 5035, 1374), axes=(3585, 144, 4841, 1213), letter="c"),
 "S3d": dict(img="S3", crop=(0, 1440, 1191, 2519), axes=(184, 1599, 1049, 2353), letter="d"),
 "S3e": dict(img="S3", crop=(1312, 1440, 2504, 2519), axes=(1496, 1599, 2362, 2353), letter="e"),
 "S3f": dict(img="S3", crop=(2609, 1440, 3801, 2519), axes=(2793, 1599, 3658, 2353), letter="f"),
 "S3g": dict(img="S3", crop=(3855, 1440, 5004, 2524), axes=(4039, 1605, 4905, 2358), letter="g"),
 "F2c": dict(img="F2", crop=(22, 1034, 1457, 1991), axes=(193, 1144, 1448, 1839), letter="c"),
}
IMG = {"S3": S3, "F2": F2}

K_S3 = 400 / 720
# inserted F2c (300 dpi): tick digits 35 px; S3 top-row tick digits 35 px @720 dpi -> 19.44 px @400 dpi
K_F2 = (35 * 400 / 720) / 35

PASTE_IN_PANEL = False   # letters are stamped afterwards at one common size

def glyph_for(letter):
    if letter in LS3:
        return S3, LS3[letter]
    return S1, LS1[letter]

def panel(key, new_letter, k_extra=1.0):
    p = P[key]; img = IMG[p["img"]]
    x0, y0, x1, y1 = p["crop"]
    cr = img[y0:y1 + 1, x0:x1 + 1].copy()
    lb = LS3[p["letter"]] if p["img"] == "S3" else LF2[p["letter"]]
    pad = 4
    cr[max(lb[1] - pad - y0, 0):lb[3] + pad - y0 + 1, max(lb[0] - pad - x0, 0):lb[2] + pad - x0 + 1] = 255
    k = (K_S3 if p["img"] == "S3" else K_F2) * k_extra
    out = resize(cr, k)
    src, nb = glyph_for(new_letter)
    gs = ((lb[3] - lb[1] + 1) * k) / (nb[3] - nb[1] + 1)
    g, gp = letter_patch(src, nb, pad=pad)
    gout = resize(g, gs)
    px = int(round((lb[0] - x0) * k - gp * gs)); py = int(round((lb[1] - y0) * k - gp * gs))
    H, W = out.shape[:2]; gh, gw = gout.shape[:2]
    sx0, sy0 = max(px, 0), max(py, 0); sx1, sy1 = min(px + gw, W), min(py + gh, H)
    if sx0 < px or sy0 < py or sx1 < px + gw or sy1 < py + gh:
        print("WARNING letter clipped", key, new_letter, px, py, gw, gh, W, H)
    if PASTE_IN_PANEL:
        out[sy0:sy1, sx0:sx1] = np.minimum(out[sy0:sy1, sx0:sx1], gout[sy0 - py:sy1 - py, sx0 - px:sx1 - px])
    # ink box of the panel *with* its original letter slot, so the layout does not depend on the letter being drawn here
    full = resize(img[y0:y1 + 1, x0:x1 + 1], k)
    return out, dict(letter_top=(lb[1] - y0) * k, ink_full=ink_box(full), letter=new_letter)


def stamp_letters(cv, placed, s_top):
    """Draw every panel letter at the same printed size (that of the top-row letters (a)-(c), i.e. the
    published S3 top-row letters scaled with the top row) and at the same top-left offset: left edge on
    the panel's leftmost ink, top edge on the row's letter line."""
    ref = LS3["a"]
    target_h = (ref[3] - ref[1] + 1) * K_S3 * s_top
    pad = 4
    for q in placed:
        src, nb = glyph_for(q["letter"])
        g, gp = letter_patch(src, nb, pad=pad)
        gs = target_h / (nb[3] - nb[1] + 1)
        gout = resize(g, gs)
        px = int(round(q["left"] - gp * gs))
        py = int(round(q["letter_top"] - gp * gs))
        gh, gw = gout.shape[:2]
        H, W = cv.shape[:2]
        sx0, sy0 = max(px, 0), max(py, 0); sx1, sy1 = min(px + gw, W), min(py + gh, H)
        if (sx0, sy0, sx1, sy1) != (px, py, px + gw, py + gh):
            print("WARNING letter clipped", q)
        region = cv[sy0:sy1, sx0:sx1]
        core = gout[sy0 - py:sy1 - py, sx0 - px:sx1 - px]
        dark_before = int((region.min(2) < 200).sum())
        cv[sy0:sy1, sx0:sx1] = np.minimum(region, core)
        print("letter", q["letter"], "left", q["left"], "top", q["letter_top"], "ink before", dark_before)

def build():
    top_keys = [("S3a", "a"), ("S3b", "b"), ("S3c", "c"), ("F2c", "d")]
    bot_keys = [("S3d", "e"), ("S3e", "f"), ("S3f", "g"), ("S3g", "h")]
    margin = 8; gap = 14
    avail = W_PX - 2 * margin - 3 * gap
    def widths(keys, extra):
        res = []
        for k, nl in keys:
            im, info = panel(k, nl, extra)
            res.append((im, info, info["ink_full"]))
        return res
    t = widths(top_keys, 1.0)
    s_top = min(1.0, avail / sum(b[2] - b[0] + 1 for *_, b in t))
    t = widths(top_keys, s_top)
    bt = widths(bot_keys, 1.0)
    s_bot = min(1.0, avail / sum(b[2] - b[0] + 1 for *_, b in bt))
    bt = widths(bot_keys, s_bot)
    print("top extra", round(s_top, 4), "bot extra", round(s_bot, 4),
          "top w", [int(b[2]-b[0]+1) for *_, b in t], "bot w", [int(b[2]-b[0]+1) for *_, b in bt])

    def row_height(row):
        tops = [info["letter_top"] - b[1] for _, info, b in row]
        bots = [b[3] - info["letter_top"] for _, info, b in row]
        return max(0, max(tops)), max(bots)
    tt, tb = row_height(t); btt, btb = row_height(bt)
    row_gap = 50
    H = int(np.ceil(margin + tt + tb + row_gap + btt + btb + margin))
    cv = np.full((H, W_PX, 3), 255, np.uint8)

    def place_row(row, y_letter_top):
        ws = [b[2] - b[0] + 1 for _, _, b in row]
        gap_use = (W_PX - 2 * margin - sum(ws)) / (len(row) - 1)
        x = margin
        for (im, info, b), w in zip(row, ws):
            y = int(round(y_letter_top - info["letter_top"] + b[1]))
            piece = im[b[1]:b[3] + 1, b[0]:b[2] + 1]
            xi = int(round(x))
            cv[y:y + piece.shape[0], xi:xi + piece.shape[1]] = np.minimum(cv[y:y + piece.shape[0], xi:xi + piece.shape[1]], piece)
            placed.append(dict(letter=info["letter"], left=xi, letter_top=int(round(y_letter_top))))
            x += w + gap_use
        return gap_use
    placed = []
    g1 = place_row(t, margin + tt)
    g2 = place_row(bt, margin + tt + tb + row_gap + btt)
    print("canvas", cv.shape, "gaps", round(g1, 1), round(g2, 1))
    if not PASTE_IN_PANEL:
        stamp_letters(cv, placed, s_top)
    Image.fromarray(cv).save(OUT + "figs3_new.png", dpi=(DPI_OUT, DPI_OUT))
    Image.fromarray(cv).save(OUT + "figs3_new.pdf", resolution=DPI_OUT)

if __name__ == "__main__":
    build()
