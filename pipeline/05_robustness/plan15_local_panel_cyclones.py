"""BHM (§2 persistence Berger-Boos with physics-calibrated 2-D nuisance region; §3 S1 power with leave-one-window-out
reference sets) and Krichene (§3 CR1-studentized power, consistent construction). Output results/plan15_bhm_kr.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, os, sys, numpy as np, pandas as pd
from scipy import stats

sys.path.insert(0, f'{LIB}')
src = (
    open(f'{ROOT}/pipeline/04_inference_audit/burke_hsiang_miguel_placebo.py').read().split("# ---------- observed")[0]
)
exec(src)
exec(open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read().split("res = {}")[0].split('"""', 2)[2])
OUT = f'{RESULTS}'
s5 = specs[5]
R5 = s5.R_joint()


def rawX(w, s):
    cols = []
    for l in range(s.J + 1):
        t = w[s.lagrows[l]]
        cols += [t, t**2]
    return np.column_stack(cols)


def Fstat(X, yr, s, R):
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ (X.T @ yr)
    e = yr - X @ b
    S = np.zeros((s.G, X.shape[1]))
    np.add.at(S, s.gc, X * e[:, None])
    V = s.fac * XtXi @ (S.T @ S) @ XtXi
    r_ = R @ b
    return float(r_ @ np.linalg.solve(R @ V @ R.T, r_) / R.shape[0])


b5o, V5o, X5o, _ = s5.fit(t0)
X5 = [s5.X(w) for w in wins]
RX0 = rawX(t0, s5)
out = {'BHM': {}}
# §2
Rp = np.zeros((2, 12))
Rp[0, 2::2] = 1
Rp[1, 3::2] = 1
Fpo = s5.Ftest(b5o, V5o, Rp)[0]
Bpl = np.array([np.linalg.solve(X.T @ X, X.T @ s5.yr)[:2] for X in X5])
Spl = np.cov(Bpl.T)
bh0 = b5o[:2]
Lch = np.linalg.cholesky(Spl)
rad = np.sqrt(stats.chi2.ppf(0.999, 2))
g = np.linspace(-rad, rad, 21)
pts = [bh0 + Lch @ np.array([u, v]) for u in g for v in g if u * u + v * v <= rad * rad]
ps = []
for beta in pts:
    yr = s5.res((s5.y - RX0[:, :2] @ beta)[:, None])[:, 0]
    Fs = np.array([Fstat(X, yr, s5, Rp) for X in X5])
    ps.append(float((1 + np.sum(Fs >= Fpo)) / (n + 1)))
out['BHM']['persistence_physics_region'] = {
    'n_points': len(pts),
    'F_obs': float(Fpo),
    'beta_hat_lag0': bh0.tolist(),
    'physics_sd_lag0': np.sqrt(np.diag(Spl)).tolist(),
    'BB_p': float(min(1, max(ps) + 0.001)),
    'p_min': float(min(ps)),
}
print('BHM §2', out['BHM']['persistence_physics_region'], flush=True)
json.dump(out, open(f'{OUT}/plan15_bhm_kr.json', 'w'), indent=1, default=float)
# §3 S1 power, leave-one-window-out
g5 = RX0 @ b5o
pw = {}
for tag, k in (('seed12', 12), ('seed140', 140)):
    idx = rng(k).choice(n, size=100, replace=False)
    pw[tag] = {}
    for m in (1, 2):
        rej = []
        for j in idx:
            yr = s5.res((s5.y - m * g5 + m * (rawX(wins[j], s5) @ b5o))[:, None])[:, 0]
            Fs = np.array([Fstat(X, yr, s5, R5) for X in X5])
            rej.append((1 + np.sum(np.delete(Fs, j) >= Fs[j])) / n <= 0.05)
        r_ = float(np.mean(rej))
        pw[tag][f'{m}x'] = {'power': r_, 'mc_se': float(np.sqrt(r_ * (1 - r_) / 100))}
        print('BHM §3', tag, m, r_, flush=True)
out['BHM']['power_S1_lowo'] = pw
json.dump(out, open(f'{OUT}/plan15_bhm_kr.json', 'w'), indent=1, default=float)
# ===================== Krichene §3
del specs
src = open(f'{ROOT}/pipeline/03_case_studies/krichene.py').read().split("obs = analyse(P0)")[0]
exec(src)
Ps = [qmap(EXP[w]) for w in range(EXP.shape[0])]
nk = len(Ps)
Xr = [F.resid(F.X(P)) for P in Ps]
XtXi = [np.linalg.inv(X.T @ X) for X in Xr]
Aw = [X @ (Xi @ cL) for X, Xi in zip(Xr, XtXi)]


def tstud(j, yr):
    b = XtXi[j] @ (Xr[j].T @ yr)
    e = yr - Xr[j] @ b
    s = np.bincount(gi, weights=Aw[j] * e, minlength=G)
    return float((cL @ b) / np.sqrt(G / (G - 1) * (s @ s)))


Lo = float(cL @ np.linalg.lstsq(F.resid(F.X(P0)), yres, rcond=None)[0])
inc = np.diff(np.concatenate([[0.0], PUB_CUM]))
pub = inc * (Lo / inc.sum())
gres = F.resid((F.X(P0) @ pub)[:, None])[:, 0]
V = [F.resid((F.X(P) @ pub)[:, None])[:, 0] for P in Ps]
pk = {}
for m in (1, 2):
    rej = []
    for j in range(nk):
        yr = yres - m * gres + m * V[j]
        T = np.array([tstud(i, yr) for i in range(nk)])
        rej.append((1 + np.sum(np.abs(np.delete(T, j)) >= abs(T[j]))) / nk <= 0.05)
    r_ = float(np.mean(rej))
    pk[f'{m}x'] = {'power': r_, 'mc_se': float(np.sqrt(r_ * (1 - r_) / nk))}
    print('KR §3', m, r_, flush=True)
out['KR'] = {'power_stud_consistent': pk}
json.dump(out, open(f'{OUT}/plan15_bhm_kr.json', 'w'), indent=1, default=float)
print('done')
