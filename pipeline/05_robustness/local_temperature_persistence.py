"""Local temperature: can the record tell whether the damage behind a second high social cost of carbon lasts? A median value of US$417 per tonne (Ricke et al. 2018)
rests on the regression of Burke, Hsiang and Miguel (2015): a warm year lowers a country's growth in that year, and output never catches up. If growth rebounded
in the next year, the loss would be brief and the cost far lower. The question, the two cases and the tests were fixed before the results were seen.
'lasting': the study's same-year effect, no effect in later years; 'brief': the same-year effect, reversed in the following year. The observed same-year effect is
removed from growth, one of the two responses is planted through the simulated country temperatures of one climate, and the study's lag model is run for every
simulated climate on that same outcome. A test rejects if the climate that carries the response is among the 5% most extreme ones.
  'brief' is tested with the sums of the coefficients over all lags (zero if growth rebounds fully), 'lasting' with the sums over lags 1 and more (zero if it does not):
  joint F test as in the paper and, at 25 degrees C, the study's cumulative effect (t). Models with 1, 3 and 5 lags; five lags is the study's longest.
'p_real': the same tests on the observed temperatures. Usage: python ... <lags> | report; without arguments everything (each 2 to 6 minutes).
Output results/local_temperature_persistence.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, sys, numpy as np

exec(
    open(f'{ROOT}/pipeline/04_inference_audit/burke_hsiang_miguel_placebo.py')
    .read()
    .split('# ---------- observed')[0]
    .split('"""', 2)[2]
)  # wins (simulated country temperatures), t0 (observed), Spec
LAGS = ['1', '3', '5']


def raw(w, s):
    return np.column_stack([v for l in range(s.J + 1) for v in (w[s.lagrows[l]], w[s.lagrows[l]] ** 2)])


def statistics(X, Y, s, R, c):
    """joint F for R b = 0 and |t| for c'b = 0, clustered by country, for every column of the (residualized) outcomes Y"""
    o = np.argsort(s.gc, kind='stable')
    cut = np.r_[0, np.where(np.diff(s.gc[o]))[0] + 1]
    Xi = np.linalg.inv(X.T @ X)
    b = Xi @ (X.T @ Y)
    E = (Y - X @ b)[o]
    H = X[o] @ (Xi @ np.vstack([R, c]).T)
    S = np.stack([np.add.reduceat(H[:, [q]] * E, cut) for q in range(3)], 2)  # cluster x outcome x contrast
    V = s.fac * np.einsum('gji,gjk->jik', S, S)
    r = R @ b
    F = np.einsum('ij,jik,kj->j', r, np.linalg.inv(V[:, :2, :2]), r) / 2
    return F, np.abs(c @ b) / np.sqrt(V[:, 2, 2])


def run(J):
    s, main = Spec(J), Spec(0).fit(t0)[0]
    k = 2 * (J + 1)
    lasting, brief = np.zeros(k), np.zeros(k)
    lasting[:2] = main
    brief[:4] = np.r_[main, -main]
    truth = {'lasting': lasting, 'brief': brief}
    later = s.R_joint()
    later[:, :2] = 0  # sums over lags 1 and more
    cl = s.c_cum(25.0)
    cl[:2] = 0
    tests = {'brief': (s.R_joint(), s.c_cum(25.0)), 'lasting': (later, cl)}
    n, X, X0, R0 = len(wins), [s.X(w) for w in wins], s.X(t0), raw(t0, s)
    o = {'n_climates': n, 'observations': int(s.N), 'same_year_effect': main.tolist(), 'rejects': {}, 'p_real': {}}
    for t, b in truth.items():
        Y = s.res((s.y - R0 @ lasting)[:, None] + np.column_stack([raw(w, s) @ b for w in wins]))
        for h, (R, c) in tests.items():
            Z = np.array([statistics(x, Y, s, R, c) for x in X])  # climate x statistic x carrier
            own = Z[np.arange(n), :, np.arange(n)]
            share = np.mean(np.mean(Z >= own.T[None] - 1e-12, 0) <= 0.05, 1)
            o['rejects'][f'{h}_if_{t}_is_true'] = {'joint_F': float(share[0]), 't_at_25C': float(share[1])}
        print(J, t, o['rejects'], flush=True)
    for h, (R, c) in tests.items():
        y = s.res((s.y - R0 @ truth[h])[:, None])
        a = np.array([[v[0] for v in statistics(x, y, s, R, c)] for x in X])
        ob = np.array([v[0] for v in statistics(X0, y, s, R, c)])
        p = (1 + np.sum(a >= ob - 1e-12, 0)) / (n + 1)
        o['p_real'][h] = {'joint_F': float(p[0]), 't_at_25C': float(p[1])}
    b = np.linalg.lstsq(X0, s.yr, rcond=None)[0]
    o['observed_effect_at_25C'] = {'same_year': float(b[0] + 50 * b[1]), 'cumulative': float(s.c_cum(25.0) @ b)}
    print(J, o['p_real'], o['observed_effect_at_25C'], flush=True)
    return o


a = sys.argv[1:]
if a and a[0] != 'report':
    json.dump(run(int(a[0])), open(f'{RESULTS}/_persistence_{a[0]}.json', 'w'), indent=1)
else:
    if not a:
        for J in LAGS:
            json.dump(run(int(J)), open(f'{RESULTS}/_persistence_{J}.json', 'w'), indent=1)
    out = {f'{J}_lags': json.load(open(f'{RESULTS}/_persistence_{J}.json')) for J in LAGS}
    json.dump(out, open(f'{RESULTS}/local_temperature_persistence.json', 'w'), indent=1)
    [_os.remove(f'{RESULTS}/_persistence_{J}.json') for J in LAGS]
    print('done')
