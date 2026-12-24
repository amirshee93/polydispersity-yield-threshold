"""Cage-energy balance of Appendix E, shared by Fig. 8(c) and Table II.

Energies are in units of k_BT. The compressed-contact energy E_stat(x) is obtained from the
pre-shear master curves <U_c>(x) and Z(x) (data/shared/ws/fig4_alldata/v53/figs5/per_state.csv):
at each x the truncated-Gaussian contact relation is solved for u, the static part of the contact
force is u sqrt(k k_BT), and F_stat(x) = Z(x) u(x) sqrt(k k_BT), E_stat = F_stat^2 / (2 k).
F_stat is interpolated smoothly between the master-curve points, continued exponentially below the
lowest x and linearly above the highest x.

The free-volume gap is delta_fv = (phi_J^ath - phi_eff)_+ with phi_eff = (phi_J^ath + x) [d_BH(k_BT_eff)/r0]^3,
and the passive cage gap is delta_c = phi_J^ath - [phi_J^ath + Delta phi_G(0)] [d_BH(k_BT)/r0]^3.

Dynamical form:     E_fv = k_BT E_0 [w dc^2/(d^2 + s^2) + (1-w) dc^4/(d^4 + s^4)],  w = 0.25, s = 0.043
Thermodynamic form: E_fv = k_BT [E_0 + A ln(dc^3/(d^3 + s^3))],                  A = 2.19, s = 0.021
In both forms E_0 is fixed so that E_fv + E_stat = k_BT at the passive onset, where delta_fv = delta_c.
The onset at each Pe solves E_fv(x, Pe) + E_stat(x) = k_BT_eff = k_BT (1 + Pe^2/2).
"""
import json
import os

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.stats import norm

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
WS = os.path.join(ROOT, "data", "shared", "ws")

PES = [0, 1, 3, 5, 10, 15]
kT0 = 1e-4          # k_BT in units of epsilon
k_stiff = 2.0       # contact stiffness k in units of epsilon / a_0^2 (harmonic limit of the Morse repulsion)
LAM = 0.40
phiJ_ath_ref = 0.6359 + 0.070 * LAM

DYN = dict(w=0.25, s_fv=0.043)
TH = dict(A=2.19, s_fv=0.021)

Q = json.load(open(os.path.join(WS, "fig4_alldata", "v53", "fit_v3_W_hybtie.json")))["q"]
DG_meas = np.array(Q["DG"])

S = pd.read_csv(os.path.join(WS, "fig4_alldata", "v53", "figs5", "per_state.csv"))
S = S[(S.n >= 20) & (S.Pe <= 15)].copy()
M = S.groupby("x").agg(U=("Uc_kT", "mean"), Z=("Z", "mean")).reset_index().sort_values("x")

# Morse repulsion (nearly harmonic)
_lam = 0.01
_U0 = 1.0 / (np.exp(_lam) - 1.0) ** 2


def Urep(r):
    if r >= 1.0:
        return 0.0
    z = np.exp(-_lam * (r - 1.0))
    return _U0 * (z * z - 2.0 * z + 1.0)


_d_cache = {}


def dBH(T):
    key = round(float(T), 11)
    if key not in _d_cache:
        val, _ = quad(lambda r: 1.0 - np.exp(-Urep(r) / T), 0.0, 1.0, epsabs=1e-11, epsrel=1e-11)
        _d_cache[key] = val
    return _d_cache[key]


def u_of(U):
    return brentq(lambda u: 0.5 * (1.0 + u * u + u * norm.pdf(u) / norm.cdf(u)) - U, -20.0, 50.0)


xs = M.x.values
_us = np.array([u_of(U) for U in M.U])
Fstat_data = M.Z.values * np.maximum(_us, 0.0) * np.sqrt(k_stiff * kT0)
_hi = xs > 0.025
_slope_F, _ = np.polyfit(xs[_hi], Fstat_data[_hi], 1)
_F_interp = PchipInterpolator(xs, Fstat_data)
_s_lo = (np.log(Fstat_data[1]) - np.log(Fstat_data[0])) / (xs[1] - xs[0])


def Fstat_vec(x_arr):
    x_arr = np.atleast_1d(np.asarray(x_arr, float))
    out = np.empty_like(x_arr, dtype=float)
    lo = x_arr < xs.min()
    hi = x_arr > xs.max()
    mid = (~lo) & (~hi)
    out[lo] = Fstat_data[0] * np.exp(_s_lo * (x_arr[lo] - xs[0]))
    out[hi] = Fstat_data[-1] + _slope_F * (x_arr[hi] - xs[-1])
    out[mid] = _F_interp(x_arr[mid])
    return out


def Estat_vec(x_arr):
    return Fstat_vec(x_arr) ** 2 / (2.0 * k_stiff)


def Estat(x):
    """Compressed-contact energy in units of k_BT."""
    return float(Estat_vec([x])[0]) / kT0


def teff(pe):
    return 1.0 + 0.5 * pe ** 2


def gap(x, pe):
    d = dBH(teff(pe) * kT0)
    return max(phiJ_ath_ref - (phiJ_ath_ref + x) * d ** 3, 0.0)


x0 = DG_meas[0]
delta_c0 = phiJ_ath_ref - (phiJ_ath_ref + x0) * dBH(kT0) ** 3
Estat0 = Estat(x0)


def _dyn_bracket(g, w=DYN["w"], s=DYN["s_fv"]):
    return w * delta_c0 ** 2 / (g ** 2 + s ** 2) + (1 - w) * delta_c0 ** 4 / (g ** 4 + s ** 4)


def _th_log(g, s=TH["s_fv"]):
    return np.log(delta_c0 ** 3 / (g ** 3 + s ** 3))


E0_dyn = (1.0 - Estat0) / _dyn_bracket(gap(x0, 0))
E0_th = (1.0 - Estat0) - TH["A"] * _th_log(gap(x0, 0))


def Efv_dyn(x, pe):
    return E0_dyn * _dyn_bracket(gap(x, pe))


def Efv_th(x, pe):
    return E0_th + TH["A"] * _th_log(gap(x, pe))


def Efv(x, pe):
    """Dynamical form (used for Fig. 8(c))."""
    return Efv_dyn(x, pe)


def onset(Efv_fun, pe):
    return brentq(lambda x: Efv_fun(x, pe) + Estat(x) - teff(pe), -0.18, 0.15)


def crossover_Pe(Efv_fun):
    """Pe at which E_fv = E_stat at the onset of the cage-energy balance."""
    def diff(pe):
        x = onset(Efv_fun, pe)
        return Efv_fun(x, pe) - Estat(x)
    return brentq(diff, 0.5, 14.0)


def table_II():
    rows = []
    for pe in PES:
        xd = onset(Efv_dyn, pe)
        xt = onset(Efv_th, pe)
        rows.append(dict(Pe=pe, teff=teff(pe), onset_dyn=xd, onset_th=xt,
                         share_dyn=Estat(xd) / teff(pe), share_th=Estat(xt) / teff(pe)))
    return rows


if __name__ == "__main__":
    print("d_BH(kT) %.5f  delta_c %.5f  E_stat(passive onset) %.4f kT" % (dBH(kT0), delta_c0, Estat0))
    for r in table_II():
        print(r)
    print("Pe_c dyn %.2f  th %.2f" % (crossover_Pe(Efv_dyn), crossover_Pe(Efv_th)))
