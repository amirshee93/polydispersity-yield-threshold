#!/usr/bin/env python3
"""figs2_new = current SI Fig. S2 (figs2.png) + load-fraction map sigma_{Y,S}/(sigma_{Y,S}+sigma_{Y,L}) (old main Fig. 2(d)).

Layout (two rows of three), letters (a)-(f) in reading order:
  top:    (a) sigma_{Y,S} [old S2(a)]   (b) sigma_{Y,L} [old S2(b)]   (c) load fraction [old main Fig. 2(d)]
  bottom: (d) |<sigma_L>| [old S2(c)]   (e) flow curves alpha=0.1,beta=1.3 [old S2(d)]   (f) flow curves alpha=0.9,beta=1.3 [old S2(e)]
All panels are crops (see si_merge_common.py).  Output 17.8 cm wide, 400 dpi.
"""
import sys
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import numpy as np
from PIL import Image
from si_merge_common import *

S2 = load("figs2.png"); F2 = load("fig2.png"); S1 = load("figs1.png")

# printed letter ink boxes (x0, y0, x1, y1), source pixels
LS2 = {"a": (93, 9, 239, 143), "b": (1422, 9, 1576, 143), "c": (3177, 30, 3316, 164),
       "d": (1206, 1639, 1360, 1769), "e": (2679, 1639, 2821, 1769)}
LF2 = {"d": (1949, 1041, 2047, 1126)}
LS1 = {"f": (17, 2946, 135, 3076)}

# panel crops (x0, y0, x1, y1) inclusive of all ink; axes frame (left, top, right, bottom) outer spine pixels
P = {
 "S2a": dict(img="S2", crop=(5, 0, 1351, 1556), axes=(267, 127, 1349, 1342), letter="a"),
 "S2b": dict(img="S2", crop=(1416, 0, 3022, 1556), axes=(1606, 127, 2688, 1342), letter="b"),
 "S2c": dict(img="S2", crop=(3170, 12, 5094, 1564), axes=(3393, 132, 4860, 1381), letter="c"),
 "S2d": dict(img="S2", crop=(1070, 1632, 2570, 3121), axes=(1390, 1732, 2564, 2915), letter="d"),
 "S2e": dict(img="S2", crop=(2672, 1632, 4029, 3121), axes=(2848, 1732, 4022, 2915), letter="e"),
 "F2d": dict(img="F2", crop=(1726, 1034, 3205, 1991), axes=(1897, 1144, 3064, 1839), letter="d"),
}
IMG = {"S2": S2, "F2": F2}

# scale factors: S2 panels 720 dpi -> 400 dpi ; inserted F2d (300 dpi) scaled so that its tick-digit height
# (35 px) equals that of S2(a)/(b) tick digits (55 px @720 dpi -> 30.56 px @400 dpi)
K_S2 = 400 / 720
K_F2 = (55 * 400 / 720) / 35

def panel(key, new_letter, k_extra=1.0):
    p = P[key]; img = IMG[p["img"]]
    x0, y0, x1, y1 = p["crop"]
    cr = img[y0:y1 + 1, x0:x1 + 1].copy()
    old = p["letter"]
    lb = LS2[old] if p["img"] == "S2" else LF2[old]
    # choose new glyph and its native height relative to the source
    if new_letter in LS2:
        src, nb = S2, LS2[new_letter]
        # glyph native px per output px: S2 glyph is at 720 dpi
        glyph_scale_to_src = 1.0 if p["img"] == "S2" else (720 / 400) * K_F2 * (400 / 720)  # placeholder, set below
    else:
        src, nb = S1, LS1[new_letter]
    # erase old letter
    pad = 4
    ex0, ey0 = lb[0] - pad - x0, lb[1] - pad - y0
    ex1, ey1 = lb[2] + pad - x0, lb[3] + pad - y0
    cr[max(ey0, 0):ey1 + 1, max(ex0, 0):ex1 + 1] = 255
    k = (K_S2 if p["img"] == "S2" else K_F2) * k_extra
    out = resize(cr, k)
    # glyph: scale so its height equals the old letter height in the *output* panel
    old_h_out = (lb[3] - lb[1] + 1) * k
    g, gp = letter_patch(src, nb, pad=4)
    gs = old_h_out / (nb[3] - nb[1] + 1)
    gout = resize(g, gs)
    # position: old letter top-left in output
    px = int(round((lb[0] - pad - x0) * k)); py = int(round((lb[1] - pad - y0) * k))
    # if glyph pad scaled differs, adjust by pad difference
    px += int(round(pad * k - gp * gs)); py += int(round(pad * k - gp * gs))
    H, W = out.shape[:2]; gh, gw = gout.shape[:2]
    # clip-safe paste with min blend
    sx0, sy0 = max(px, 0), max(py, 0)
    sx1, sy1 = min(px + gw, W), min(py + gh, H)
    region = out[sy0:sy1, sx0:sx1]
    out[sy0:sy1, sx0:sx1] = np.minimum(region, gout[sy0 - py:sy1 - py, sx0 - px:sx1 - px])
    ax = p["axes"]
    info = dict(axes_top=(ax[1] - y0) * k, axes_bottom=(ax[3] - y0) * k, axes_left=(ax[0] - x0) * k,
                letter_top=(lb[1] - y0) * k)
    return out, info

def build():
    # measure row widths at font-matched scale
    top_keys = [("S2a", "a"), ("S2b", "b"), ("F2d", "c")]
    bot_keys = [("S2c", "d"), ("S2d", "e"), ("S2e", "f")]
    def widths(keys, extra):
        res = []
        for k, nl in keys:
            im, info = panel(k, nl, extra)
            b = ink_box(im)
            res.append((im, info, b))
        return res
    margin = 10; gap = 22
    t = widths(top_keys, 1.0)
    tw = sum(b[2] - b[0] + 1 for _, _, b in t)
    avail = W_PX - 2 * margin - 2 * gap
    s_top = min(1.0, avail / tw)
    t = widths(top_keys, s_top)
    bt = widths(bot_keys, 1.0)
    bw = sum(b[2] - b[0] + 1 for _, _, b in bt)
    s_bot = min(1.0, avail / bw)
    # keep bottom at native S2 scale if it fits; fonts of bottom row then equal current S2
    bt = widths(bot_keys, s_bot)
    print("top scale extra", round(s_top, 4), "bottom extra", round(s_bot, 4), "top widths", [int(b[2]-b[0]+1) for *_, b in t], "bot", [int(b[2]-b[0]+1) for *_, b in bt])

    def row_height(row):
        # rows are aligned on the panel-letter tops (as in the published SI figures)
        tops = [info["letter_top"] - b[1] for _, info, b in row]  # ink above the letter top
        bots = [b[3] - info["letter_top"] for _, info, b in row]
        return max(tops), max(bots)
    tt, tb = row_height(t); btt, btb = row_height(bt)
    row_gap = 60
    H = int(np.ceil(margin + tt + tb + row_gap + btt + btb + margin))
    cv = np.full((H, W_PX, 3), 255, np.uint8)

    def place_row(row, y_letter_top, spread_gap):
        ws = [b[2] - b[0] + 1 for _, _, b in row]
        total = sum(ws)
        gap_use = (W_PX - 2 * margin - total) / (len(row) - 1)
        x = margin
        for (im, info, b), w in zip(row, ws):
            y = int(round(y_letter_top - info["letter_top"] + b[1]))
            piece = im[b[1]:b[3] + 1, b[0]:b[2] + 1]
            cv[y:y + piece.shape[0], int(round(x)):int(round(x)) + piece.shape[1]] = np.minimum(
                cv[y:y + piece.shape[0], int(round(x)):int(round(x)) + piece.shape[1]], piece)
            x += w + gap_use
        return gap_use
    g1 = place_row(t, margin + tt, gap)
    g2 = place_row(bt, margin + tt + tb + row_gap + btt, gap)
    print("canvas", cv.shape, "gaps", round(g1, 1), round(g2, 1))
    Image.fromarray(cv).save(OUT + "figs2_new.png", dpi=(DPI_OUT, DPI_OUT))
    Image.fromarray(cv).save(OUT + "figs2_new.pdf", resolution=DPI_OUT)
    return s_top, s_bot

if __name__ == "__main__":
    build()
