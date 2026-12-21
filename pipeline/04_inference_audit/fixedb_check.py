"""Sensitivity: BK NW lag-4 fixed-b with b = M/T, M = 5 (Kiefer & Vogelsang 2005 definition; Bartlett weights 1 - j/M),
vs b = 4/T, used first. Coefficients verified against KV (2005) Table I."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np, pandas as pd
from scipy import stats

src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)


def tstat(shock, h=6):
    s = pd.Series(shock, index=YRS)
    L = pd.Series(ly0, index=YRS)
    dy = L.diff()
    r = pd.Series(rec, index=YRS)
    tr = pd.Series(YRS - 1959, index=YRS, dtype=float)
    Y = L.shift(-h) - L.shift(1)
    X = pd.concat([s, s.shift(1), s.shift(2), dy.shift(1), dy.shift(2), r, r.shift(1), r.shift(2), tr], axis=1)
    M = pd.concat([Y, X], axis=1).dropna()
    Xv = np.column_stack([M.iloc[:, 1:].values, np.ones(len(M))])
    yv = M.iloc[:, 0].values
    T = len(M)
    XtXi = np.linalg.pinv(Xv.T @ Xv)
    bb = XtXi @ (Xv.T @ yv)
    zt = (Xv @ XtXi[:, 0]) * (yv - Xv @ bb)
    v = zt @ zt
    for j in range(1, 5):
        v += 2 * (1 - j / 5) * (zt[j:] @ zt[:-j])
    return abs(bb[0]) / np.sqrt(v * T / (T - Xv.shape[1])), T


cvf = lambda b: 1.96 + 2.9694 * b + 0.4160 * b**2 - 0.5324 * b**3
R = [tstat(s / s.std(ddof=1) * obs_sd) for _, s in wins]
out = {}
for lab, M in (('b=4/T (registered)', 4), ('b=5/T (KV definition)', 5)):
    k = sum(t > cvf(M / T) for t, T in R)
    n = len(R)
    out[lab] = {
        'FPR': k / n,
        'CI': [float(stats.beta.ppf(0.025, k, n - k + 1)), float(stats.beta.ppf(0.975, k + 1, n - k))],
        'cv_at_T': float(cvf(M / R[0][1])),
        'T': int(R[0][1]),
    }
print(json.dumps(out, indent=1))
json.dump(out, open(f'{RESULTS}/pi_fixedb_check.json', 'w'), indent=1)
