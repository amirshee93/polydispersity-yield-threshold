"""Regenerate the figures of the manuscript that have plotting scripts in this repository and compare each
regenerated PNG pixel by pixel with the figure used in the manuscript (manuscript_figures/).

Usage: python3 reproduce_all.py
Outputs are written to figures/<figure>/regen or figures/<figure>/output.
The comparison is written to reproduction_status.tsv.

Figures: main-text Figs. 1-6, Appendix B Fig. 7 (fig_appB), Appendix E Fig. 8 (fig_appE),
Supplemental Material Figs. S1-S6 (figs1-figs6).
"""
import os, sys, json, subprocess
import numpy as np
from PIL import Image

R = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

# figure: list of (working directory, script), output PNG
JOBS = [
    ("fig1",     [("figures/fig1/scripts", "fig1_new.py")], "figures/fig1/regen/fig1_new.png"),
    ("fig2",     [("figures/fig2/scripts", "fig2_new.py")], "figures/fig2/regen/fig2_new.png"),
    ("fig3",     [("figures/fig3/scripts", "fig3_new.py")], "figures/fig3/regen/fig3_new.png"),
    ("fig4",     [("figures/fig4/scripts", "fig4_panel_e_redraw.py")], "figures/fig4/regen/fig4.png"),
    ("fig5",     [("figures/fig5", "fig5_simplified.py")], "figures/fig5/output/fig5.png"),
    ("fig6",     [("figures/fig6", "fig6.py")], "figures/fig6/output/fig6.png"),
    ("fig_appB", [("figures/fig7", "make_fig_appB.py")], "figures/fig7/output/fig_appB.png"),
    ("fig_appE", [("figures/fig8", "make_fig_appE.py")], "figures/fig8/output/fig_appE.png"),
    ("figs4",    [("figures/figs4", "delta_phi_vs_lambda.py")], "figures/figs4/output/figs4.png"),
]
PNG_ONLY = ["figs1", "figs2", "figs3", "figs5", "figs6"]

def compare(a, b):
    A = np.asarray(Image.open(a).convert("RGB")).astype(int)
    B = np.asarray(Image.open(b).convert("RGB")).astype(int)
    if A.shape != B.shape:
        return {"same_size": False, "manuscript": list(A.shape), "regenerated": list(B.shape)}
    d = np.abs(A - B).max(axis=2)
    return {"same_size": True, "differing_pixels": int((d > 0).sum()), "max_channel_difference": int(d.max())}

rows = []
for fig, steps, out in JOBS:
    ok = True
    for wd, script in steps:
        p = subprocess.run([PY, script], cwd=os.path.join(R, wd), capture_output=True, text=True)
        if p.returncode:
            ok = False
            print(fig, script, "failed:\n", p.stderr[-800:])
    res = compare(os.path.join(R, "manuscript_figures", fig + ".png"), os.path.join(R, out)) if ok else {"error": "script failed"}
    rows.append((fig, json.dumps(res)))
    print(fig, res)
for fig in PNG_ONLY:
    rows.append((fig, "manuscript PNG only; the generating script is not included (see README.md)"))
with open(os.path.join(R, "reproduction_status.tsv"), "w") as f:
    f.write("figure\tpixel_comparison_with_manuscript_PNG\n")
    for a, b in rows:
        f.write(f"{a}\t{b}\n")
