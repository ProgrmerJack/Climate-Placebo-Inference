"""Bilal & Kanzig's second main sample, 1860-2019 (43 countries, Barro-Ursua output, NOAA temperature), added after the results for their
1960-2019 sample were known. Model as their code s01L.do: cumulative growth of log world GDP per capita on the shock (lags 0-4), growth lags 1-4,
recession indicator lags 0-4 and a linear trend, Newey-West lag 4. Shock: residual of temperature on lags 2-7 (their h = 2, p = 6) estimated on 1850-2021.
Check: the estimates and standard errors at horizons 0-10 must equal the replication package's output (raw/bilal_kanzig/gshock_tsL.tab).
Placebos: control-run windows of 172 years (1850-2021), linearly detrended, filtered in the same way, shocks of 1860-2019 rescaled to the observed s.d.
Output results/bk_1860_2019.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, os, numpy as np, pandas as pd
from scipy import stats

exec(
    open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read().split("res = {}")[0].split('"""', 2)[2]
)  # ci, rate, pval, rng, wy, ew_p, mboot, ar1, detr, cbb
OUT = f'{RESULTS}'
Y0L, Y1L, F0, F1 = 1860, 2019, 1850, 2021
LW = F1 - F0 + 1
P, LNW = 4, 4
U = pd.read_stata(f'{RAW}/bilal_kanzig/micc_bu_ts.dta')
U.year = U.year.astype(int)
U = U.set_index('year')
YL = np.arange(Y0L, Y1L + 1)
nL = len(YL)
yfull = U.lnrgdppc_world_bud
lyL = yfull.reindex(YL).values.astype(float)
g0L = float(yfull[Y0L] - yfull[Y0L - 1])
recL = U.recessiondates.reindex(YL).values.astype(float)
shL0 = U.gtmp_noaa_aw_dtfe2s.reindex(YL).values.astype(float)
sdL = shL0.std(ddof=1)


def shift(v, k):
    return np.r_[np.full(k, np.nan), v[: len(v) - k]] if k > 0 else (np.r_[v[-k:], np.full(-k, np.nan)] if k < 0 else v)


def prep(h, ps=P, pg=P):
    """Regressors that do not depend on the shock or on the outcome, and the estimation sample, for horizon h."""
    fixed = np.column_stack([shift(recL, k) for k in range(P + 1)] + [np.arange(nL) + 1.0, np.ones(nL)])
    ok = np.isfinite(shift(lyL, -h) - shift(lyL, 1)) & np.isfinite(fixed).all(1)
    ok[: max(ps, pg)] = False
    return fixed, ok


PRE = {h: prep(h) for h in range(11)}


def outcome(ly, h):
    dy = np.r_[g0L if ly is lyL else ly[0] - lyL[0] + g0L, np.diff(ly)]
    return shift(ly, -h) - shift(ly, 1), np.column_stack([shift(dy, k) for k in range(1, P + 1)])


def lpl(s, ly=lyL, h=6, white=False, full=False):
    fixed, ok = PRE[h]
    Y, dyl = outcome(ly, h)
    X = np.column_stack([s] + [shift(s, k) for k in range(1, P + 1)] + [dyl, fixed])[ok]
    y = Y[ok]
    XtXi = np.linalg.pinv(X.T @ X)
    b = XtXi @ (X.T @ y)
    e = y - X @ b
    u = X * e[:, None]
    S = u.T @ u
    if not white:
        for j in range(1, LNW + 1):
            Gm = u[j:].T @ u[:-j]
            S += (1 - j / (LNW + 1)) * (Gm + Gm.T)
    V = XtXi @ S @ XtXi * len(y) / (len(y) - X.shape[1])
    r = (float(b[0]), float(np.sqrt(V[0, 0])))
    return r + (X, e, XtXi) if full else r


def filt6(x):
    X = np.column_stack([x[5 - j : len(x) - 2 - j] for j in range(6)] + [np.ones(len(x) - 7)])
    y = x[7:]
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def shockL(x):
    """172 annual values for 1850-2021 -> shocks for 1860-2019, rescaled to the observed s.d."""
    s = filt6(np.asarray(x, float))
    s = s[Y0L - (F0 + 7) : Y1L - (F0 + 7) + 1]
    return s / s.std(ddof=1) * sdL


res = {}
# ---------------- check against the package
pk = pd.read_csv(f'{RAW}/bilal_kanzig/gshock_tsL.tab', sep='\t')
mine = np.array([lpl(shL0, h=h) for h in range(11)])
dmax = float(np.abs(mine - pk[['blnrgdppc_world_bud', 'selnrgdppc_world_bud']].values).max())
assert dmax < 1e-4, dmax
t_ = filt6(U.gtmp_noaa_aw.loc[F0:F1].values.astype(float))[Y0L - (F0 + 7) : Y1L - (F0 + 7) + 1]
rsh = float(np.corrcoef(t_, shL0)[0, 1])
irfL = pk.blnrgdppc_world_bud.values
O, SE = lpl(shL0)
to = O / SE
res['check'] = {'max_abs_diff_vs_package': dmax, 'r_filter_vs_package_shock': rsh}
res['obs'] = {str(h): mine[h].tolist() for h in range(11)}
res['obs_r1'] = ar1(shL0)
res['n_h6'] = int(PRE[6][1].sum())
print('check', res['check'], 'h6', O, SE, 'r1', round(res['obs_r1'], 3), flush=True)
# ---------------- placebo windows
rows = []
step = LW // 6 + (LW % 6 > 2)
gate = {}
for fn in sorted(glob.glob(f'{PICTRL}/gmst_*.npy')):
    m = os.path.basename(fn)[5:-4]
    x = np.load(fn)[50:]
    if len(x) < LW:
        gate[m] = 'too short'
        continue
    ss = [(o, shockL(gmst_window(x[i : i + LW]))) for o in range(6) for i in range(o * step, len(x) - LW + 1, LW)]
    r1 = float(np.mean([ar1(s) for o, s in ss if o == 0]))
    gate[m] = {'r1': r1, 'pass': bool(abs(r1 - res['obs_r1']) <= 0.3)}
    if gate[m]['pass']:
        rows += [(m, o, s) for o, s in ss]
mods = np.array([r[0] for r in rows])
offs = np.array([r[1] for r in rows])
S = [r[2] for r in rows]
main = offs == 0
n = int(main.sum())
res['gate'] = gate
res['windows'] = {
    'nonoverlapping': n,
    'models': int(len(set(mods[main]))),
    'pooled_six_sets': len(S),
    'median_r1': float(np.median([ar1(s) for s, k in zip(S, main) if k])),
}
print(res['windows'], 'failing or short', [m for m, v in gate.items() if v == 'too short' or not v['pass']], flush=True)
B = np.array([[lpl(s, h=h) for h in range(11)] for s in S])
T = B[:, :, 0] / B[:, :, 1]
rej = np.abs(T) > 1.96
res['FPR_by_h'] = {str(h): rate(rej[main, h]) for h in range(11)}
res['FPR_any_h'] = rate(rej[main].any(1))
res['FPR_h6_pooled_six_sets'] = rate(rej[:, 6])
res['FPR_h6_by_set'] = [float(rej[offs == o, 6].mean()) for o in range(6)]
res['FPR_all_years_2_to_8'] = rate(rej[main][:, 2:9].all(1))
raw, stu = B[main, 6, 0], T[main, 6]
res['p'] = {
    h: {
        'raw': pval(B[main, int(h), 0], mine[int(h)][0]),
        'stud': pval(T[main, int(h)], mine[int(h)][0] / mine[int(h)][1]),
    }
    for h in ('0', '6', '10')
}
res['p_h6_by_set'] = [
    {'raw': pval(B[offs == o, 6, 0], O), 'stud': pval(T[offs == o, 6], to), 'n': int((offs == o).sum())}
    for o in range(6)
]
res['p_h6_pooled_six_sets'] = {'raw': pval(B[:, 6, 0], O), 'stud': pval(T[:, 6], to)}
res['WY'] = dict(zip(('p_adj', 'min_p_obs'), wy(raw, stu, O, to)))
res['sd_raw'] = float(raw.std(ddof=1))
res['robust'] = {
    'ew_p_raw': ew_p(raw, O, mods[main]),
    'ew_p_stud': ew_p(stu, to, mods[main]),
    'mboot_p_raw': mboot(raw, O, mods[main], 320),
    'mboot_p_stud': mboot(stu, to, mods[main], 320),
}
print(
    'FPR h6',
    res['FPR_by_h']['6'],
    'pooled',
    res['FPR_h6_pooled_six_sets'],
    'any',
    res['FPR_any_h'],
    '\np',
    res['p'],
    res['WY'],
    res['robust'],
    res['p_h6_by_set'],
    flush=True,
)
# ---------------- published effect removed from the outcome, and calibrated set
conv = lambda s: np.array([sum(irfL[min(t - k, 10)] * s[k] for k in range(t + 1)) for t in range(nL)])
gob = conv(shL0)
Sm = [s for s, k in zip(S, main) if k]
res['FPR_effect_removed'] = {str(m): rate([abs(np.divide(*lpl(s, lyL - m * gob))) > 1.96 for s in Sm]) for m in (1.0,)}
GRID = np.round(np.arange(-3, 6.0001, 0.05), 2)
pr, ps = [], []
for m in GRID:
    y = lyL - m * gob
    o_ = lpl(shL0, y)
    R = np.array([lpl(s, y) for s in Sm])
    pr.append(pval(R[:, 0], o_[0]))
    ps.append(pval(R[:, 0] / R[:, 1], o_[0] / o_[1]))
cs = lambda p: (lambda a: {'lo': float(a.min()), 'hi': float(a.max())} if len(a) else None)(GRID[np.array(p) > 0.05])
res['calibrated'] = {
    'raw': cs(pr),
    'stud': cs(ps),
    'published': [float(1 - 1.96 / abs(to)), float(1 + 1.96 / abs(to))],
    'p_curve_raw': pr,
    'p_curve_stud': ps,
}
print(
    'effect removed',
    res['FPR_effect_removed'],
    'sets',
    res['calibrated']['raw'],
    res['calibrated']['stud'],
    res['calibrated']['published'],
    flush=True,
)
# ---------------- power (consistent construction), 100 truths
Gs = [conv(s) for s in Sm]
pw = {}
for m in (1, 2):
    rj = []
    for j in rng(321).choice(n, min(100, n), replace=False):
        y = lyL - m * gob + m * Gs[j]
        R = np.array([np.divide(*lpl(s, y)) for s in Sm])
        rj.append((1 + np.sum(np.abs(np.delete(R, j)) >= abs(R[j]))) / n <= 0.05)
    pw[f'{m}x'] = float(np.mean(rj))
res['power_stud'] = pw
print('power', pw, flush=True)
# ---------------- nulls from the observed record
r = rng(322)
phi = ar1(shL0)
lad = {}
for kind in ('white', 'ar1', 'block5'):
    R = []
    for _ in range(1000):
        if kind == 'white':
            x = r.normal(0, 1, nL)
        elif kind == 'ar1':
            x = np.zeros(nL + 100)
            u = r.normal(0, 1, nL + 100)
            for t in range(1, nL + 100):
                x[t] = phi * x[t - 1] + u[t]
            x = x[100:]
        else:
            x = shL0[cbb(nL, 5, r)]
        x = detr(x)
        R.append(lpl(x / x.std(ddof=1) * sdL))
    R = np.array(R)
    lad[kind] = {
        'FPR': rate(np.abs(R[:, 0] / R[:, 1]) > 1.96),
        'p_raw': pval(R[:, 0], O),
        'p_stud': pval(R[:, 0] / R[:, 1], to),
    }
res['ladder'] = lad
print('ladder', {k: (v['FPR']['FPR'], v['p_raw'], v['p_stud']) for k, v in lad.items()}, flush=True)
# ---------------- remedies at h = 6 (as remedies.py): fixed-b, EWC, lag-augmented
Tn = int(PRE[6][1].sum())
bb = 5 / Tn
cv = 1.96 + 2.9694 * bb + 0.4160 * bb**2 - 0.5324 * bb**3
nu = int(np.floor(0.4 * Tn ** (2 / 3)))


def ewc(s):
    b, _, X, e, XtXi = lpl(s, full=True)
    z = X @ XtXi[:, 0] * e
    TT = len(z)
    j = np.arange(1, nu + 1)[:, None]
    La = np.sqrt(2 / TT) * (np.cos(np.pi * j * (np.arange(1, TT + 1) - 0.5) / TT) @ z)
    return abs(b) / np.sqrt(TT * np.mean(La**2)) > stats.t.ppf(0.975, nu)


res['remedies'] = {
    'fixed_b_5_over_T': rate(np.abs(stu) > cv),
    'EWC': rate([ewc(s) for s in Sm]),
    'white_se_lag_augmented': rate([abs(np.divide(*lpl(s, white=True))) > 1.96 for s in Sm]),
}
print('remedies', {k: v['FPR'] for k, v in res['remedies'].items()}, 'cv', cv, 'nu', nu, flush=True)
json.dump(res, open(f'{OUT}/bk_1860_2019.json', 'w'), indent=1, default=float)
print('done')
