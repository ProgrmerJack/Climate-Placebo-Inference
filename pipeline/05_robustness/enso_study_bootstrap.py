"""Callahan & Mankin's own bootstrap inference on all 450 El Nino placebo windows (added after the country-clustered rates were known).
Their code (ENSO_Growth_Regression.R): 1,000 resamples of countries with replacement, regression refitted on each, 95% interval from the
2.5-97.5 percentiles of the cumulative effect. They also publish year-resampled and other variants as sensitivity checks; the year-resampled one is run here.
A resample is a set of integer observation weights, so each refit is a weighted least-squares fit with country fixed effects (exact).
Checks: (i) country resampling on the observed data against their published draws (s.d. 0.00884, interval -0.0820 to -0.0469 at teleconnection 1.18);
(ii) the weighted fit against an explicit refit on the stacked resample. Output results/enso_study_bootstrap.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, os, sys, numpy as np, pandas as pd
from scipy import stats

exec(
    open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read().split("res = {}")[0].split('"""', 2)[2]
)  # ci, rate, rng
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)
OUT = f'{RESULTS}'
NB = 1000
y = d.gr_pwt_frac.values
N = len(y)
p = len(names)
yc = pd.Categorical(d.year).codes
TY = yc.max() + 1


def raw_design(E, C):
    cols = []
    for l in range(NL + 1):
        e = E[pos - l]
        c = C[pos - l]
        cols += [e, e * tE, c, c * tC]
    return np.column_stack(cols)


r_ = rng(340)
Wc = np.array([np.bincount(r_.integers(0, G, G), minlength=G) for _ in range(NB)]).astype(
    float
)  # country multiplicities
r_ = rng(341)
Wt = np.array([np.bincount(r_.integers(0, TY, TY), minlength=TY) for _ in range(NB)]).astype(
    float
)  # year multiplicities
iu = np.triu_indices(p + 1)


def boot(E, C, kind):
    Z = np.column_stack([raw_design(E, C), y])
    ZZ = Z[:, iu[0]] * Z[:, iu[1]]
    if kind == 'country':  # within-country cross-products do not depend on the weights
        Zd = Z - pd.DataFrame(Z).groupby(gc).transform('mean').values
        Q = np.zeros((G, len(iu[0])))
        np.add.at(Q, gc, Zd[:, iu[0]] * Zd[:, iu[1]])
        M = Wc @ Q
    else:  # years: re-demean by country under the weights
        Qt = np.zeros((TY, len(iu[0])))
        np.add.at(Qt, yc, ZZ)
        M = Wt @ Qt
        full = np.zeros((G, TY, p + 1))
        full[gc, yc] = Z
        has = np.zeros((G, TY))
        has[gc, yc] = 1
        for a in range(0, NB, 100):
            w = Wt[a : a + 100]
            sZ = np.einsum('bt,gtk->bgk', w, full, optimize=True)
            n_ = w @ has.T
            inv = np.where(n_ > 0, 1 / np.maximum(n_, 1), 0.0)
            M[a : a + 100] -= np.einsum('bgk,bgl,bg->bkl', sZ, sZ, inv, optimize=True)[:, iu[0], iu[1]]
    A = np.zeros((NB, p + 1, p + 1))
    A[:, iu[0], iu[1]] = M
    A[:, iu[1], iu[0]] = M
    return np.linalg.solve(A[:, :p, :p], A[:, :p, p:])[:, :, 0] @ cL


res = {}
Bo = {k: boot(E0, C0, k) for k in ('country', 'year')}
res['observed'] = {
    k: {'mean': float(v.mean()), 'sd': float(v.std(ddof=1)), 'q': [float(x) for x in np.percentile(v, [2.5, 97.5])]}
    for k, v in Bo.items()
}
res['published_draws'] = {
    'country': {'sd': 0.00884, 'q': [-0.0820, -0.0469]},
    'year': {'sd': 0.01063, 'q': [-0.0817, -0.0387]},
}
# explicit refit on the stacked resample, first three draws of each kind
X = raw_design(E0, C0)
chk = []
for k, W_, code in (('country', Wc, gc), ('year', Wt, yc)):
    for b in range(3):
        idx = np.repeat(np.arange(N), W_[b][code].astype(int))
        Xs, ys, gs = X[idx], y[idx], gc[idx]
        dmx = Xs - pd.DataFrame(Xs).groupby(gs).transform('mean').values
        dmy = ys - pd.Series(ys).groupby(gs).transform('mean').values
        chk.append(abs(np.linalg.lstsq(dmx, dmy, rcond=None)[0] @ cL - Bo[k][b]))
res['max_diff_explicit_refit'] = float(max(chk))
assert res['max_diff_explicit_refit'] < 1e-9
print('observed', res['observed'], 'explicit refit diff', res['max_diff_explicit_refit'], flush=True)
rows = []
for i, (m, e, c) in enumerate(wins):
    e = e / e.std(ddof=1) * obsE_sd
    c = c / c.std(ddof=1) * obsC_sd
    L, _, se, _, _ = fit(e, c)
    row = [m, abs(L / se) > stats.t.ppf(0.975, G - 1)]
    for k in ('country', 'year'):
        q = np.percentile(boot(e, c, k), [2.5, 97.5])
        row.append(bool(q[0] > 0 or q[1] < 0))
    rows.append(row)
    if i % 50 == 0:
        print(i, flush=True)
T_ = pd.DataFrame(rows, columns=['model', 'cr1', 'country', 'year'])
res['FPR'] = {k: rate(T_[k]) for k in ('cr1', 'country', 'year')}
res['agreement_cr1_country'] = float((T_.cr1 == T_.country).mean())
res['n_boot'] = NB
res['reject'] = {k: T_[k].astype(int).tolist() for k in ('cr1', 'country', 'year')}
print(res['FPR'], res['agreement_cr1_country'], flush=True)
json.dump(res, open(f'{OUT}/enso_study_bootstrap.json', 'w'), indent=1, default=float)
