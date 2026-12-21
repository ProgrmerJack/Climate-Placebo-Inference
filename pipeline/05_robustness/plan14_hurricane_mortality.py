"""Young & Hsiang: §1 null-imposed FPR of the published iid OLS inference (y* = y - X0 @ pub, pub as young_hsiang.py);
§2 consistent-construction power (all 116 windows as truths); §8 FPR under YH's own four randomization schemes, using the scheme draws
computed on the observed exposure (data/derived/yh_resampling_draws/p7_NY_<scheme>_lead_*.npy, column 5 = Omega172). For 'total' and 'within_panel'
(resampling from the pooled / per-state values), per-state quantile mapping makes the placebo value multisets identical to the observed
ones, so the scheme distribution is exact in law (checked below); 'within_month' and 'across_panel' are approximations.
p convention: two-sided, (1 + #|draw| >= |T|)/(N + 1). Output results/plan14_yh.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, json, glob, numpy as np, pandas as pd
from scipy import stats

src = open(f'{ROOT}/pipeline/03_case_studies/young_hsiang.py').read().split("obs, _ = analyse(W")[0]
exec(src)
exec(open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read().split("res = {}")[0].split('"""', 2)[2])
OUT = f'{RESULTS}'
X0 = F.resid_X(core.storm_X(ds, states, W))
b0, _ = F.solve(X0)
pub = np.zeros_like(b0)
pub[core.LEADS : core.LEADS + 173] = b0[core.LEADS : core.LEADS + 173]
pub *= 5.37 / pub.sum()
gobs = X0 @ pub
ystar = F.y - gobs
Ys = {}
n = EXP.shape[0]
T0, A, V, rej_obs, rej_star, mult_ok = [], [], [], [], [], []
for w in range(n):
    Wp = qmap(EXP[w])
    mult_ok.append(all(np.array_equal(np.sort(Wp[s]), np.sort(W[s])) for s in range(Wp.shape[0])))
    Xr = F.resid_X(core.storm_X(ds, states, Wp))
    XtXi = np.linalg.inv(Xr.T @ Xr)
    dof = F.n - F.pz - Xr.shape[1]
    out = []
    for y in (F.y, ystar):
        b = XtXi @ (Xr.T @ y)
        e = y - Xr @ b
        s2 = e @ e / dof
        est = cL @ b
        se = np.sqrt(s2 * (cL @ XtXi @ cL))
        out.append((est, se))
    T0.append(out[0][0])
    rej_obs.append(abs(out[0][0] / out[0][1]) > 1.96)
    rej_star.append(abs(out[1][0] / out[1][1]) > 1.96)
    A.append((Xr @ (XtXi @ cL)).astype(np.float32))
    V.append((Xr @ pub).astype(np.float32))
    if w % 20 == 0:
        print('window', w, flush=True)
T0 = np.array(T0)
A = np.array(A)
V = np.array(V)
Y = {
    'FPR_iid_yobs': rate(rej_obs),
    'FPR_iid_nullimposed': rate(rej_star),
    'multiset_identical_all_windows': bool(all(mult_ok)),
}
print('YH §1', Y, flush=True)
Ag = A @ gobs.astype(np.float32)
AV = A @ V.T
pw = {}
for m in (0, 1, 2, 4):
    rej = []
    for j in range(n):
        T = T0 - m * Ag + m * AV[:, j]
        rej.append((1 + np.sum(np.abs(np.delete(T, j)) >= abs(T[j]))) / n <= 0.05)
    r_ = float(np.mean(rej))
    pw[f'{m}x'] = {'power': r_, 'mc_se': float(np.sqrt(r_ * (1 - r_) / n)), 'n_truths': n}
Y['power_consistent'] = pw
print('YH §2', pw, flush=True)
sch = {}
for s in ('total', 'within_panel', 'within_month', 'across_panel'):
    D_ = np.vstack([np.load(f) for f in sorted(glob.glob(f'{DERIVED}/yh_resampling_draws/p7_NY_{s}_lead_*.npy'))])[:, 5]
    p = np.array([(1 + np.sum(np.abs(D_) >= abs(t))) / (len(D_) + 1) for t in T0])
    lo, hi = np.quantile(D_, [0.025, 0.975])
    sch[s] = {
        'exact_in_law': bool(s in ('total', 'within_panel') and all(mult_ok)),
        'n_draws': int(len(D_)),
        'draw_mean': float(D_.mean()),
        'draw_sd': float(D_.std(ddof=1)),
        'FPR_two_sided_abs': rate(p <= 0.05),
        'FPR_equal_tailed_posthoc': rate((T0 < lo) | (T0 > hi)),
        'p_obs_two_sided_abs': float((1 + np.sum(np.abs(D_) >= 5.367)) / (len(D_) + 1)),
    }
Y['own_schemes'] = sch
print('YH §8', sch, flush=True)
json.dump(Y, open(f'{OUT}/plan14_yh.json', 'w'), indent=1, default=float)
print('done')
