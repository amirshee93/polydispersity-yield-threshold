"""Shared helpers for figs2_new / figs3_new (SI merge of old main Fig. 2(c,d)).

All panels are pixel crops of the published Overleaf PNGs (720 dpi SI figs2/figs3, 300 dpi main fig2),
because no script on the box reproduces the current Overleaf figs2.png / figs3.png / fig2.png exactly
(the published files are the end of later raster edits, e.g. Glass -> Solid relabelling).
Panel letters are re-assigned by moving existing printed letter glyphs (nothing is redrawn).
"""
import numpy as np
from PIL import Image

import os as _os
_H=_os.path.dirname(_os.path.abspath(__file__))
SNAP = _os.path.join(_H,"..","..","..","data","shared","ws","overleaf_snapshot_20261214")+"/"
OUT = _os.path.join(_H,"..","regen")+"/"; _os.makedirs(OUT,exist_ok=True)
DPI_OUT = 400
W_CM = 17.8
W_PX = int(round(W_CM / 2.54 * DPI_OUT))   # 2803

def load(name):
    return np.array(Image.open(SNAP + name).convert("RGB"))

def letter_patch(img, box, pad=4):
    x0, y0, x1, y1 = box
    return img[y0 - pad:y1 + pad + 1, x0 - pad:x1 + pad + 1].copy(), pad

def resize(arr, s):
    if abs(s - 1) < 1e-9:
        return arr.copy()
    im = Image.fromarray(arr)
    w, h = im.size
    return np.array(im.resize((max(1, int(round(w * s))), max(1, int(round(h * s)))), Image.LANCZOS))

def ink_box(arr, thr=245):
    m = arr.min(2) < thr
    ys, xs = np.where(m)
    return xs.min(), ys.min(), xs.max(), ys.max()
