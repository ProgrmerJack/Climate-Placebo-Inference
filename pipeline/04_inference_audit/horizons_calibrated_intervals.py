"""FPR by horizon / lag length (B) and physics-calibrated CIs by test inversion (C) for CM and BK.
Outputs results/plan12_BC.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np, pandas as pd
from scipy import stats

OUT = f'{RESULTS}'


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


GRID = np.round(np.arange(-3, 6.0001, 0.05), 2)


def calset(p):
    acc = GRID[p > 0.05]
    return {
        'lo': float(acc.min()) if len(acc) else None,
        'hi': float(acc.max()) if len(acc) else None,
        'contains_0': bool(p[np.argmin(np.abs(GRID))] > 0.05),
        'connected': bool(len(acc) == 0 or len(acc) == round((acc.max() - acc.min()) / 0.05) + 1),
        'p_at_0': float(p[np.argmin(np.abs(GRID))]),
        'p_at_1': float(p[np.argmin(np.abs(GRID - 1))]),
    }


res = {}
# ================= CM
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)
Ws = [(m, e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd) for m, e, c in wins]
# B: cumulative lags 0..k, CR1 country t (paper-style), t(G-1)
lagof = np.array([int(n[-1]) for n in names])


def ck(k):
    return np.where(lagof <= k, cL, 0.0)


Bcm = {}
for k in range(NL + 1):
    c = ck(k)
    rej = []
    for m, e, cc in Ws:
        X = design(e, cc)
        XtXi = np.linalg.inv(X.T @ X)
        b = XtXi @ (X.T @ yd)
        u = yd - X @ b
        a = X @ (XtXi @ c)
        s = np.bincount(gc, weights=a * u, minlength=G)
        se = np.sqrt(G / (G - 1) * (s @ s))
        rej.append(abs(c @ b / se) > stats.t.ppf(0.975, G - 1))
    kk = int(np.sum(rej))
    Bcm[k] = {'FPR': kk / len(rej), 'CI': ci(kk, len(rej)), 'n': len(rej)}
    print('CM lag', k, Bcm[k], flush=True)
res['B_CM'] = Bcm
res['B_CM_spearman'] = float(stats.spearmanr(range(NL + 1), [Bcm[k]['FPR'] for k in range(NL + 1)])[0])
# C: inversion (linear in y): T_j(m) = A_j.yd - m A_j.g ; T_obs(m) = Lo (1 - m)
X0 = design(E0, C0)
b0 = np.linalg.lstsq(X0, yd, rcond=None)[0]
Lo = float(cL @ b0)
pub = np.where([nm.startswith('e') for nm in names], b0, 0.0)
pub *= Lo / (pub @ cL)
gvec = X0 @ pub
A = np.array([X @ np.linalg.solve(X.T @ X, cL) for X in (design(e, c) for _, e, c in Ws)])
Ay, Ag = A @ yd, A @ gvec
n = len(A)
p = np.array([(1 + np.sum(np.abs(Ay - m * Ag) >= abs(Lo * (1 - m)) - 1e-15)) / (n + 1) for m in GRID])
tpub = Lo / 0.008839
res['C_CM'] = {
    'calibrated': calset(p),
    'published': [1 - 1.96 / abs(tpub), 1 + 1.96 / abs(tpub)],
    't_pub_boot': tpub,
    'Lo': Lo,
    'check_mean_Ag_over_Lo': float(np.mean(Ag) / Lo),
}
cs = res['C_CM']['calibrated']
if cs['lo'] is not None:
    res['C_CM']['width_ratio'] = (cs['hi'] - cs['lo']) / (2 * 1.96 / abs(tpub))
res['C_CM']['p_curve'] = p.tolist()
print('C_CM', {k: v for k, v in res['C_CM'].items() if k != 'p_curve'}, flush=True)
# ================= BK
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)
sh = [s / s.std(ddof=1) * obs_sd for _, s in wins]
HS = tuple(range(11))
Bb = np.array([lp(s, ly0, hs=HS) for s in sh])  # n x 11 x 2
Bbk = {}
for h in HS:
    rej = np.abs(Bb[:, h, 0] / Bb[:, h, 1]) > 1.96
    kk = int(rej.sum())
    Bbk[h] = {'FPR': kk / len(rej), 'CI': ci(kk, len(rej)), 'n': len(rej)}
print('BK by h', {h: round(v['FPR'], 3) for h, v in Bbk.items()}, flush=True)
res['B_BK'] = Bbk
res['B_BK_spearman'] = float(stats.spearmanr(HS, [Bbk[h]['FPR'] for h in HS])[0])
irf = pd.read_csv(f'{RAW}/bilal_kanzig/gshock_tsS.tab', sep='\t').blnrgdppc_world_pwt.values
s0 = np.nan_to_num(sh0)
gobs = np.array([sum(irf[min(t - tau, 10)] * s0[tau] for tau in range(t + 1)) for t in range(60)])
O6 = lp(sh0, ly0, hs=(6,))[0]
pb = []
for m in GRID:
    ym = ly0 - m * gobs
    to = lp(sh0, ym, hs=(6,))[0, 0]
    T = np.array([lp(s, ym, hs=(6,))[0, 0] for s in sh])
    pb.append((1 + np.sum(np.abs(T) >= abs(to))) / (len(T) + 1))
pb = np.array(pb)
tpub6 = O6[0] / O6[1]
res['C_BK'] = {
    'calibrated': calset(pb),
    'irf6': float(irf[6]),
    'obs_h6': O6.tolist(),
    't_pub_NW': float(tpub6),
    'published_in_irf_units': [float((O6[0] - 1.96 * O6[1]) / irf[6]), float((O6[0] + 1.96 * O6[1]) / irf[6])],
    'obs_over_irf6': float(O6[0] / irf[6]),
    'p_curve': pb.tolist(),
}
cs = res['C_BK']['calibrated']
if cs['lo'] is not None:
    res['C_BK']['width_ratio'] = (cs['hi'] - cs['lo']) / (2 * 1.96 * O6[1] / abs(irf[6]))
print('C_BK', {k: v for k, v in res['C_BK'].items() if k != 'p_curve'}, flush=True)
json.dump(res, open(f'{OUT}/plan12_BC.json', 'w'), indent=1, default=float)
