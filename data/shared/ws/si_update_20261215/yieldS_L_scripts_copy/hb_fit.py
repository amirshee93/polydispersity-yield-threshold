"""Shared Herschel–Bulkley fit with relative-RMS acceptance.

    <sigma> = sigma_Y + K * gdot^n,  n in (0, 1]

Accept when
    RMS(residual) / mean(sigma) <= RMS_MAX
and reject sigma_Y below SIGMA_Y_FLOOR as fluid.
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import curve_fit

RMS_MAX = 0.05
SIGMA_Y_FLOOR = 1e-6
FIT_MIN_POINTS = 4
N_MIN = 1e-3
N_MAX = 1.0


def hb_model(gdot, sigma_y, k, n):
    return sigma_y + k * np.power(gdot, n)


def relative_rms(stress, yhat):
    denom = float(np.mean(stress))
    if not np.isfinite(denom) or denom <= 0:
        return np.inf
    return float(np.sqrt(np.mean((stress - yhat) ** 2)) / denom)


def fit_hb_rms(gdot, stress):
    """Return (sigma_Y, rel_rms, popt) or (nan, rel_rms_or_nan, None)."""
    gdot = np.asarray(gdot, float)
    stress = np.asarray(stress, float)
    ok = np.isfinite(gdot) & np.isfinite(stress) & (gdot > 0) & (stress > 0)
    gdot, stress = gdot[ok], stress[ok]
    if gdot.size < FIT_MIN_POINTS:
        return np.nan, np.nan, None
    idx = np.argsort(gdot)
    gdot, stress = gdot[idx], stress[idx]
    sy0 = float(np.min(stress))
    n0 = 0.5
    gmax = float(gdot[-1])
    k0 = max((float(stress[-1]) - sy0) / (gmax ** n0 if gmax > 0 else 1.0), 1e-12)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            popt, _ = curve_fit(
                hb_model, gdot, stress, p0=(sy0, k0, n0),
                bounds=([0.0, 0.0, N_MIN], [np.inf, np.inf, N_MAX]),
                maxfev=20000,
            )
    except Exception:
        return np.nan, np.nan, None
    sy, k, n = (float(v) for v in popt)
    err = relative_rms(stress, hb_model(gdot, *popt))
    if not (sy > 0 and np.isfinite(err) and err <= RMS_MAX):
        return np.nan, err, None
    return sy, err, popt


def accept_sigma_y(sy):
    return bool(np.isfinite(sy) and sy >= SIGMA_Y_FLOOR)
