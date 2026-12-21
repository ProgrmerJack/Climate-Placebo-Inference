"""POST HOC diagnostic: cross-country co-movement of placebo vs observed temperature anomalies, after removing
year means (what year FE leave) — and its relation to per-model FPR of S2. Also model-equal-weight FPR."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, glob, os, sys, numpy as np, pandas as pd

sys.path.insert(0, f'{LIB}')
from bhm_common import *

r = json.load(open(f'{RESULTS}/plan12_bhm.json'))
W = 51
obs = D[(D.year >= 1960) & (D.year <= 2010)].pivot(index='year', columns='iso', values='UDel_temp_popweight')
obs = obs[[c for c in ISOS if c in obs]].dropna(axis=1)


def comove(
    M,
):  # M years x countries; detrend each country linearly, remove year means; return mean |pairwise corr| and share of variance in year mean
    t = np.arange(M.shape[0])
    V = np.vander(t, 2)
    A = M - V @ np.linalg.lstsq(V, M, rcond=None)[0]
    A = A / A.std(0, ddof=1)
    common = A.mean(1).var() / A.var(0).mean()
    R = A - A.mean(1, keepdims=True)
    C = np.corrcoef(R.T)
    iu = np.triu_indices_from(C, 1)
    return common, np.mean(C[iu] ** 2)


co, rr = comove(obs.values)
print('observed: common-share', round(co, 3), 'mean r^2 after year FE', round(rr, 4), 'countries', obs.shape[1])
cols = [ISOS.index(c) for c in obs.columns]
out = {}
for m in r['models']:
    T = np.load(f'{DERIVED}/bhm_country_tas/btas_{m}.npz')['T'][50:].astype(float)
    vals = [comove(T[i : i + W][:, cols]) for i in range(0, T.shape[0] - W + 1, W)]
    out[m] = np.mean(vals, 0)
# per-model FPR S2 needs per-window p-values: recompute from log not stored -> use stored range only; recompute quickly by-model FPR via saved json? not saved.
cs = np.array([v[0] for v in out.values()])
r2 = np.array([v[1] for v in out.values()])
print(
    'placebo common-share: median',
    round(np.median(cs), 3),
    'IQR',
    np.round(np.percentile(cs, [25, 75]), 3),
    'min/max',
    round(cs.min(), 3),
    round(cs.max(), 3),
)
print(
    'placebo mean r^2 after year FE: median', round(np.median(r2), 4), 'IQR', np.round(np.percentile(r2, [25, 75]), 4)
)
json.dump(
    {'obs': [co, rr], 'models': {m: list(map(float, v)) for m, v in out.items()}},
    open(f'{RESULTS}/plan12_bhm_fidelity_posthoc.json', 'w'),
    indent=1,
)
