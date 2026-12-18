"""Regenerate every reproducible figure of the manuscript and compare it pixel by pixel with the
figure used in the manuscript (manuscript_figures/).

Usage: python3 reproduce_all.py
Outputs are written to figures/<figure>/regen or figures/<figure>/output.
The comparison is written to reproduction_status.tsv.
"""
import os, sys, json, shutil, subprocess
import numpy as np
from PIL import Image

R = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

# figure: list of (working directory, script, environment), output PNG
JOBS = [
    ("fig1",  [("figures/fig1/scripts", "fig1_new.py", {})], "figures/fig1/regen/fig1_new.png"),
    ("fig2",  [("figures/fig2/scripts", "fig2_new.py", {})], "figures/fig2/regen/fig2_new.png"),
    ("fig3",  [("figures/fig3/scripts", "fig3_new.py", {})], "figures/fig3/regen/fig3_new.png"),
    ("fig4",  [("figures/fig4/scripts", "fig4_panel_e_redraw.py", {})], "figures/fig4/regen/fig4.png"),
    ("fig5",  [("figures/fig5", "fig5_simplified.py", {})], "figures/fig5/output/fig5.png"),
    ("fig6",  [("figures/fig6", "fig6.py", {})], "figures/fig6/output/fig6.png"),
    ("figs2", [("figures/figs2/scripts", "figs2_new.py", {}), ("figures/figs2/scripts", "edit_figs2.py", {})], "figures/figs2/regen/figs2.png"),
    ("figs3", [("figures/figs3/scripts", "figs3_new.py", {})], "figures/figs3/regen/figs3_new.png"),
    ("figs5", [("figures/figs5", "figs5.py", {})], "figures/figs5/output/figs5.png"),
    ("figs6", [("figures/figs6/scripts", "figs6.py", {})], "figures/figs6/regen/figs6.png"),
    ("figs7", [("figures/figs7/scripts", "figs7.py", {})], "figures/figs7/regen/figs7.png"),
    ("figs8", [("figures/figs8/scripts", "figs8.py", {})], "figures/figs8/regen/figs8.png"),
    ("figs9", [("figures/figs9", "delta_phi_vs_lambda.py", {})], "figures/figs9/output/figs9.png"),
]

def compare(a, b):
    A = np.asarray(Image.open(a).convert("RGB")).astype(int)
    B = np.asarray(Image.open(b).convert("RGB")).astype(int)
    if A.shape != B.shape:
        return {"same_size": False, "manuscript": A.shape, "regenerated": B.shape}
    d = np.abs(A - B).max(axis=2)
    return {"same_size": True, "differing_pixels": int((d > 0).sum()), "max_channel_difference": int(d.max())}

rows = []
for fig, steps, out in JOBS:
    ok = True
    for wd, script, env in steps:
        e = dict(os.environ); e.update(env)
        p = subprocess.run([PY, script], cwd=os.path.join(R, wd), env=e, capture_output=True, text=True)
        if p.returncode:
            ok = False
            print(fig, script, "failed:\n", p.stderr[-800:])
    if fig == "figs5" and ok:
        # SI Fig. S5 keeps panels (c)-(f) of the six-panel version and re-letters them (a)-(d)
        o = os.path.join(R, "figures/figs5/output")
        shutil.copy(os.path.join(o, "figs5.png"), os.path.join(o, "figs5_original_6panel.png"))
        p = subprocess.run([PY, "trim_figs5.py"], cwd=os.path.join(R, "figures/figs5"), capture_output=True, text=True)
        if p.returncode:
            ok = False
            print(fig, "trim_figs5.py failed:\n", p.stderr[-800:])
    res = compare(os.path.join(R, "manuscript_figures", fig + ".png"), os.path.join(R, out)) if ok else {"error": "script failed"}
    rows.append((fig, json.dumps(res)))
    print(fig, res)
for fig in ("figs1", "figs4"):
    rows.append((fig, "manuscript PNG only; the generating script is not available (see README.md)"))
with open(os.path.join(R, "reproduction_status.tsv"), "w") as f:
    f.write("figure\tpixel_comparison_with_manuscript_PNG\n")
    for a, b in rows:
        f.write(f"{a}\t{b}\n")
