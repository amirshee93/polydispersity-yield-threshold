#!/usr/bin/env python3
"""Deterministic species-resolved non-Gaussian parameter alpha_2(t), averaged over
time origins, particles and independent replicas.

alpha_2(t) = 3<dr^4> / (5<dr^2>^2) - 1   (3D)

Pipeline per replica (GSD trajectory, constant frame spacing):
  1. Unwrap: r_unwrapped = r + image * L  (GSD image flags; falls back to
     frame-to-frame minimum-image unwrapping if images are absent/zero).
  2. Subtract the global centre-of-mass displacement per frame (as in SI Sec. II).
  3. Lag grid: unique integer frame lags round(logspace(0, log10(nframes-1), N_LAG)),
     N_LAG=60 by default (fixed => deterministic).
  4. Origins for lag k: t0 = 0, s, 2s, ... with spacing s = max(ORIGIN_STRIDE, k//ORIGIN_FRAC)
     frames (default stride 5, frac 4: origins at least a quarter-lag apart, spread over
     the WHOLE trajectory rather than capped at the start). Lags with < MIN_ORIGINS
     origins are dropped.
  5. Per replica: <dr^2>, <dr^4> averaged over all origins and particles of a species.
Across replicas: the mean alpha_2 is computed from replica-pooled moments
(<dr^4>, <dr^2> averaged over replicas, then combined); the error is the standard
error of the per-replica alpha_2 values (std(ddof=1)/sqrt(n_rep)).
Output CSV columns: species,t,alpha2,alpha2_sem,n_replicas,n_origins_min
(compatible with fig5_1x3.py which needs t,species,alpha2).

Usage:
  python alpha2_multiorigin.py --glob 'runs/phi0.71_Pe10_a0.50_b1.60_r*/trajectory.gsd' \
      --dt-frame 10.0 --out alpha2_curves_phi_0.71_Pe_10.0_alpha_0.50_beta_1.600.csv
  python alpha2_multiorigin.py --selftest
"""
import argparse, glob, sys
import numpy as np

def lag_grid(nframes, n_lag=60):
    return np.unique(np.round(np.logspace(0, np.log10(nframes - 1), n_lag)).astype(int))

def unwrap(pos, img, box):
    L = np.asarray(box)[None, None, :3]
    if img is not None and np.any(img):
        return pos + img * L
    d = np.diff(pos, axis=0); d -= L * np.round(d / L)
    return np.concatenate([pos[:1], pos[:1] + np.cumsum(d, axis=0)])

def moments(r, typeid, ntypes, lags, stride=5, frac=4, min_origins=30):
    """r: (F,N,3) unwrapped. Returns m2,m4 (ntypes,nlag) and n_origins (nlag)."""
    r = r - r.mean(axis=1, keepdims=True)          # remove global COM drift
    F = r.shape[0]
    m2 = np.full((ntypes, len(lags)), np.nan); m4 = m2.copy(); no = np.zeros(len(lags), int)
    for j, k in enumerate(lags):
        s = max(stride, k // frac)
        t0 = np.arange(0, F - k, s)
        if len(t0) < min_origins: continue
        dr2 = ((r[t0 + k] - r[t0]) ** 2).sum(-1)      # (n_orig, N)
        no[j] = len(t0)
        for ty in range(ntypes):
            x = dr2[:, typeid == ty]
            if x.size: m2[ty, j] = x.mean(); m4[ty, j] = (x ** 2).mean()
    return m2, m4, no

def a2(m2, m4): return 3 * m4 / (5 * m2 ** 2) - 1

def load_gsd(path):
    import gsd.hoomd
    with gsd.hoomd.open(path) as t:
        f0 = t[0]
        pos = np.array([f.particles.position for f in t], float)
        img = np.array([f.particles.image for f in t], float)
        return pos, img, f0.configuration.box, f0.particles.typeid, list(f0.particles.types)

def run(files, dt_frame, n_lag, stride, frac, min_origins):
    M2, M4, A, NO, types = [], [], [], [], None
    for p in sorted(files):
        pos, img, box, tid, types = load_gsd(p)
        lags = lag_grid(pos.shape[0], n_lag)
        m2, m4, no = moments(unwrap(pos, img, box), tid, len(types), lags, stride, frac, min_origins)
        M2.append(m2); M4.append(m4); A.append(a2(m2, m4)); NO.append(no)
    M2, M4, A = map(np.array, (M2, M4, A))
    mean = a2(M2.mean(0), M4.mean(0))
    sem = A.std(0, ddof=1) / np.sqrt(len(A)) if len(A) > 1 else np.full_like(mean, np.nan)
    return types, lags * dt_frame, mean, sem, len(A), np.min(NO, 0)

def selftest():
    rng = np.random.default_rng(12345)
    F, N, L = 2000, 400, 20.0
    steps = rng.normal(0, 0.1, (F, N, 3)); steps[0] = 0
    true = rng.uniform(-L/2, L/2, (N, 3)) + np.cumsum(steps, 0)
    img = np.floor((true + L/2) / L); pos = true - img * L
    tid = np.repeat([0, 1], N // 2)
    lags = lag_grid(F)
    for name, im in (("image flags", img), ("min-image fallback", None)):
        m2, m4, no = moments(unwrap(pos, im, [L, L, L]), tid, 2, lags)
        a = a2(m2, m4); ok = np.isfinite(a)
        print(f"{name}: lags={ok[0].sum()}  max|alpha2|={np.nanmax(np.abs(a)):.4f}  "
              f"mean alpha2={np.nanmean(a):+.4f}  MSD slope={np.polyfit(np.log(lags[ok[0]]), np.log(m2[0][ok[0]]), 1)[0]:.3f}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--glob"); ap.add_argument("--out")
    ap.add_argument("--dt-frame", type=float, help="time between frames in tau_0 (= dump period * 0.01)")
    ap.add_argument("--n-lag", type=int, default=60); ap.add_argument("--origin-stride", type=int, default=5)
    ap.add_argument("--origin-frac", type=int, default=4); ap.add_argument("--min-origins", type=int, default=30)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest: selftest(); sys.exit()
    files = glob.glob(a.glob)
    if not files: sys.exit(f"no files match {a.glob}")
    types, t, mean, sem, nrep, nomin = run(files, a.dt_frame, a.n_lag, a.origin_stride, a.origin_frac, a.min_origins)
    with open(a.out, "w") as f:
        f.write("species,t,alpha2,alpha2_sem,n_replicas,n_origins_min\n")
        for ty, s in enumerate(types):
            for j in range(len(t)):
                if np.isfinite(mean[ty, j]):
                    f.write(f"{s},{t[j]:.6g},{mean[ty,j]:.8g},{sem[ty,j]:.8g},{nrep},{nomin[j]}\n")
    print(f"wrote {a.out} ({nrep} replicas)")
