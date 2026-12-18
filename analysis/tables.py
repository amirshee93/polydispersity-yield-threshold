"""Print the numerical tables of the manuscript and the Supplemental Material from the stored fit results.

Main text, Appendix D, Table I : parameters of Eq. (1) at each Pe (joint fit, fit_v3_W_hybtie.json, derive_v3_W.json).
Main text, Appendix E, Table II: free-volume line, force-balance line and weighted onset (fig6c_theory_vs_measured.csv, written by figures/fig6/fig6.py).
Supplemental Material, Table S1: pairs (alpha, beta) at fixed PDI, computed from the definition of the PDI.
Supplemental Material, Table S2: crossover-form fits to the flow curves, refitted here from flow_v52.csv.

Usage: python3 analysis/tables.py
"""
import os, json
import numpy as np, pandas as pd
from scipy.optimize import curve_fit

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
WS = os.path.join(ROOT, "data", "shared", "ws")
V52 = os.path.join(WS, "fig4_alldata", "v52")
V53 = os.path.join(WS, "fig4_alldata", "v53")
PES = [0, 1, 3, 5, 10, 15]

F = json.load(open(os.path.join(V53, "fit_v3_W_hybtie.json")))["q"]
DER = json.load(open(os.path.join(V53, "derive_v3_W.json")))["hybtie"]
sdG = np.asarray(DER["sd"], float)
sdJ = np.asarray(DER["sdJ"], float)

print("Main text, Table I: parameters of Eq. (1)")
print(f"  delta_G = {F['d']:.2f}, s_G = {F['s']:.4f}")
print("  Pe   alpha_G/alpha_on   c_J     Delta phi_G        Delta phi_J")
for i, p in enumerate(PES):
    eG = sdG[i]
    eJ = sdJ[i]
    if p >= 10:
        ons = f"{F['DG'][i]:.4f} +/- {eG:.4f} (single onset)"
    else:
        ons = f"{F['DG'][i]:.4f} +/- {eG:.4f}   {F['DJ'][i]:.4f} +/- {eJ:.4f}"
    print(f"  {p:<4d} {F['a'][i]:<18.2f} {F['cJ'][i]:<7.3f} {ons}")

print("\nMain text, Table II: free-volume and force-balance onsets")
T = pd.read_csv(os.path.join(ROOT, "data", "tables", "fig6c_theory_vs_measured.csv"))
for _, r in T.iterrows():
    print(f"  Pe={int(r.Pe):<3d} Teff/T={r.teff_ratio:<6g} fv={r.fv:+.4f} fb={r.fb:+.4f} weighted={r.weighted:+.4f} measured={r.measured:+.4f} +/- {r.err:.4f}")

print("\nSupplemental Material, Table S1: (alpha, beta) at fixed PDI")
PDIS = [1.075, 1.100, 1.125, 1.150]
floor = 18 - 12 * np.sqrt(2)
def pdi(a, b):
    return floor * (a + (1 - a) * b**2) / (a + (1 - a) * b)**2
print("  alpha  " + "  ".join(f"PDI={x:.3f}" for x in PDIS))
for a in np.round(np.arange(0.2, 0.91, 0.1), 1):
    vals = []
    for target in PDIS:
        bs = np.linspace(1.0, 2.0, 200001)
        v = pdi(a, bs)
        if v.max() < target:
            vals.append("  --  ")
        else:
            vals.append(f"{bs[np.argmin(np.abs(v - target))]:.3f} ")
    print(f"  {a:.1f}    " + "    ".join(vals))

print("\nSupplemental Material, Table S2: crossover-form fits")
ath = lambda l: 0.6359 + 0.070 * l
DG = dict(zip(PES, F["DG"]))
FL = pd.read_csv(os.path.join(V52, "flow_v52.csv"))
FL = FL[FL.strict & ~FL.xgrid & (FL.nrep >= 5)]  # filled symbols: states with all five realizations
def fcr(x, yf, yg, s, x0, w):
    H = 0.5 * (1 + np.tanh((x - x0) / w))
    return yf + (yg - yf + s * x) * H
LO = [-8, -6, -50, -0.1, 1e-4]; HI = [-1, -1, 200, 0.1, 0.2]
rows = []
for p in (0, 5, 10):
    d = FL[(FL.Pe == p) & (FL.gd > 5e-7)].copy()
    d["Dz"] = d.phi - ath(d.Lam) - DG[p]
    for g in sorted(d.gd.unique()):
        t = d[d.gd == g]
        x = t.Dz.values; y = np.log10(t.sig.values)
        pp, cv = curve_fit(fcr, x, y, p0=[y.min(), np.median(y[x > 0]), 10, 0, 0.01], bounds=(LO, HI), maxfev=40000)
        R2 = 1 - np.sum((y - fcr(x, *pp))**2) / np.sum((y - y.mean())**2)
        rows.append(dict(Pe=p, gd=g, yf=pp[0], yg=pp[1], s=pp[2], zc=pp[3], w=pp[4], R2=R2))
R = pd.DataFrame(rows)
print(R.round(4).to_string(index=False))
ref = pd.read_csv(os.path.join(ROOT, "data", "tables", "flow_curve_crossover_fits.csv"))
m = R.merge(ref, on=["Pe", "gd"], suffixes=("", "_ref"))
dev = max(float(np.max(np.abs(m[c] - m[c + "_ref"]))) for c in ["yf", "yg", "s", "zc", "w", "R2"])
print(f"  largest difference from the stored Table S2 fit: {dev:.2e}")
