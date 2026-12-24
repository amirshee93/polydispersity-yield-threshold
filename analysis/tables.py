"""Print the numerical tables of the manuscript and the Supplemental Material.

Main text, Appendix D, Table I : parameters of Eq. (1) at each Pe (joint fit, fit_v3_W_hybtie.json, derive_v3_W.json).
Main text, Appendix E, Table II: cage-energy onsets for the dynamical and thermodynamic forms of E_fv and the
                                 compressed-contact share E_stat/k_BT_eff at the onset (analysis/cage_theory.py),
                                 with the fitted Delta phi_G of Table I.
Supplemental Material, Table S1: pairs (alpha, beta) at fixed PDI, computed from the definition of the PDI.
Supplemental Material, Table S2: estimates of the crossover Peclet number Pe_c. The first three rows are the values
                                 reported in the manuscript; the predicted crossover is computed from the
                                 cage-energy balance (analysis/cage_theory.py).

Usage: python3 analysis/tables.py
"""
import os, sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
V53 = os.path.join(ROOT, "data", "shared", "ws", "fig4_alldata", "v53")
PES = [0, 1, 3, 5, 10, 15]
sys.path.insert(0, HERE)
import cage_theory as CT

F = json.load(open(os.path.join(V53, "fit_v3_W_hybtie.json")))["q"]
DER = json.load(open(os.path.join(V53, "derive_v3_W.json")))["hybtie"]
sdG = np.asarray(DER["sd"], float)
sdJ = np.asarray(DER["sdJ"], float)

print("Main text, Table I: parameters of Eq. (1)")
print(f"  delta_G = {F['d']:.2f}, s_G = {F['s']:.4f}")
print("  Pe   alpha_G/alpha_on   c_J     Delta phi_G        Delta phi_J")
for i, p in enumerate(PES):
    if p >= 10:
        ons = f"{F['DG'][i]:.4f} +/- {sdG[i]:.4f} (single onset)"
    else:
        ons = f"{F['DG'][i]:.4f} +/- {sdG[i]:.4f}   {F['DJ'][i]:.4f} +/- {sdJ[i]:.4f}"
    print(f"  {p:<4d} {F['a'][i]:<18.2f} {F['cJ'][i]:<7.3f} {ons}")

print("\nMain text, Table II: cage-energy balance (Appendix E)")
DG = dict(zip(PES, F["DG"]))
sd = dict(zip(PES, sdG))
print("  Pe   k_BT_eff/k_BT   cage-energy onset dyn   th      Eq. (1) Delta phi_G    E_stat/k_BT_eff dyn   th")
for r in CT.table_II():
    p = r["Pe"]
    print(f"  {p:<4d} {r['teff']:<15g} {r['onset_dyn']:+.4f}                  {r['onset_th']:+.4f}"
          f"   {DG[p]:+.4f} +/- {sd[p]:.4f}        {r['share_dyn']:.2f}              {r['share_th']:.2f}")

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

print("\nSupplemental Material, Table S2: estimates of the crossover Peclet number Pe_c")
print("  Delta phi_G = s_T ln(k_BT_eff / k_BT_c), fitted from main-text Eq. (1)   Pe_c = 4.2")
print("  Hill form in Pe, fitted from main-text Eq. (1)                            Pe_c = 4.0")
print("  interpolation in ln Pe, fitted from main-text Eq. (1)                     Pe_c = 4.0")
print(f"  predicted crossover of the cage-energy balance (dyn. / th.)               Pe_c = "
      f"{CT.crossover_Pe(CT.Efv_dyn):.1f} / {CT.crossover_Pe(CT.Efv_th):.1f}")
