"""POST HOC diagnostic: false-positive rate of the contemporaneous test in BHM's panel, by climate model (CMIP6 piControl, BHM weights).
Output results/plan12_bhm_bymodel_posthoc.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, os, sys, numpy as np, pandas as pd
from scipy import stats

sys.path.insert(0, f'{LIB}')
from bhm_common import *

OUT = f'{RESULTS}'


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


W, Y0 = 51, 1960
gate = json.load(open(f'{OUT}/pi_bk.json'))['gate']
passm = sorted(m for m, v in gate.items() if isinstance(v, dict) and v['pass'])
# observed country stats (1960-2010)
obs = D[(D.year >= Y0) & (D.year < Y0 + W)].dropna(subset=['UDel_temp_popweight'])
stat = {}
for c, g in obs.groupby('iso'):
    t = g.year.values.astype(float)
    x = g.UDel_temp_popweight.values
    r = x - np.polyval(np.polyfit(t, x, 1), t) if len(x) > 2 else x - x.mean()
    stat[c] = (x.mean(), r.std(ddof=1))
rowiso = D.iso.values
rowyr = D.year.values
inwin = (rowyr >= Y0) & (rowyr < Y0 + W)
col = {c: k for k, c in enumerate(ISOS)}
rowcol = np.array([col.get(c, -1) for c in rowiso])
wins, models, skipped = [], [], {}
for m in passm:
    fn = f'{DERIVED}/bhm_country_tas/btas_{m}.npz'
    if not os.path.exists(fn):
        skipped[m] = 'no file'
        continue
    z = np.load(fn)
    assert list(z['iso']) == ISOS
    T = z['T'][50:].astype(float)
    if not np.isfinite(T).all():
        skipped[m] = 'non-finite'
        continue
    tt = np.arange(W)
    for i in range(0, T.shape[0] - W + 1, W):
        S = T[i : i + W].copy()
        S -= np.vander(tt, 2) @ np.linalg.lstsq(np.vander(tt, 2), S, rcond=None)[0]
        full = np.full(len(D), np.nan)
        for c, k in col.items():
            if c not in stat:
                continue
            mu, sd = stat[c]
            a = S[:, k]
            a = a / a.std(ddof=1) * sd + mu
            rows = (rowiso == c) & inwin
            full[rows] = a[rowyr[rows] - Y0]
        wins.append(full)
        models.append(m)
if os.environ.get('SMOKE'):
    wins, models = wins[:8], models[:8]
models = np.array(models)
n = len(wins)
print('models used', len(set(models)), 'windows', n, 'skipped', skipped, flush=True)

import json

fid = json.load(open(f'{RESULTS}/plan12_bhm_fidelity_posthoc.json'))['models']
s0 = Spec(0)
P = []
for w in wins:
    b, V, X, e = s0.fit(w)
    P.append(s0.Ftest(b, V, s0.R_joint())[1])
P = np.array(P)
ms = sorted(set(models))
fpr = {m: float(np.mean(P[models == m] < 0.05)) for m in ms}
nw = {m: int(np.sum(models == m)) for m in ms}
print(
    'pooled',
    np.mean(P < 0.05),
    'model-equal-weight',
    np.mean(list(fpr.values())),
    'median model',
    np.median(list(fpr.values())),
)
cs = np.array([fid[m][0] for m in ms])
r2 = np.array([fid[m][1] for m in ms])
f = np.array([fpr[m] for m in ms])
from scipy import stats

print('spearman FPR vs common-share', stats.spearmanr(f, cs)[0], 'vs residual r2', stats.spearmanr(f, r2)[0])
near = [m for m in ms if abs(fid[m][1] - 0.0864) <= 0.01]
k = sum(np.sum(P[models == m] < 0.05) for m in near)
n = sum(nw[m] for m in near)
print('observed-like residual co-movement (|r2-obs|<=0.01):', len(near), 'models', n, 'windows FPR', k / n)
for m in sorted(ms, key=lambda m: -fpr[m])[:6]:
    print(m, nw[m], round(fpr[m], 3), np.round(fid[m], 3))
json.dump(
    {'pooled': float(np.mean(P < 0.05)), 'by_model': fpr, 'n_by_model': nw},
    open(f'{RESULTS}/plan12_bhm_bymodel_posthoc.json', 'w'),
    indent=1,
)
