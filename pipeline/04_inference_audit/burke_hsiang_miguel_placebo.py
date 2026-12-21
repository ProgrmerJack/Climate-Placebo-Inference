"""Case BHM (false-positive rates, physics test, power, rates by lag length, calibrated set for S3): physics placebo temperatures (CMIP6 piControl, BHM weights) through BHM's lag models.
Output results/plan12_bhm.json."""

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
res = {'n_windows': n, 'models': sorted(set(models)), 'skipped': skipped}
specs = {J: Spec(J) for J in (0, 1, 3, 5)}
for J, s in specs.items():
    assert np.all(rowyr[s.idx - J] >= Y0) and np.all(rowyr[s.idx] < Y0 + W), J
t0 = D.UDel_temp_popweight.values


def remedies(s, b, X, e, R):
    XtXi = np.linalg.inv(X.T @ X)
    sc = X * e[:, None]
    q = R.shape[0]

    def F(V, df2):
        r = R @ b
        return float(r @ np.linalg.solve(R @ V @ R.T, r) / q), df2

    Sc = np.zeros((s.G, X.shape[1]))
    np.add.at(Sc, s.gc, sc)
    yc = pd.Categorical(s.year).codes
    Ty = yc.max() + 1
    St = np.zeros((Ty, X.shape[1]))
    np.add.at(St, yc, sc)
    Vc = s.G / (s.G - 1) * XtXi @ (Sc.T @ Sc) @ XtXi
    Vt = Ty / (Ty - 1) * XtXi @ (St.T @ St) @ XtXi
    Vh = XtXi @ (sc.T @ sc) @ XtXi
    out = {}
    f, d2 = F(Vc + Vt - Vh, min(s.G, Ty) - 1)
    out['twoway'] = stats.f.sf(f, q, d2) < 0.05
    Sdk = St.T @ St
    for l in range(1, 6):
        Gm = St[l:].T @ St[:-l]
        Sdk += (1 - l / 6) * (Gm + Gm.T)
    f, d2 = F(XtXi @ Sdk @ XtXi, Ty - 1)
    out['DK5'] = stats.f.sf(f, q, d2) < 0.05
    return out


# ---------- observed
O = {}
for J, s in specs.items():
    b, V, X, e = s.fit(t0)
    O[J] = (b, V)
b5o, V5o = O[5]
b0o, V0o = O[0]
obsS1 = specs[5].Ftest(b5o, V5o, specs[5].R_joint())[0]
obsS2 = specs[0].Ftest(b0o, V0o, specs[0].R_joint())[0]
obsS2b = b0o[1] / np.sqrt(V0o[1, 1])
obsS3 = specs[5].ttest(b5o, V5o, specs[5].c_cum(25.0))
res['obs'] = {'S1_F': float(obsS1), 'S2_F': float(obsS2), 'S2b_t': float(obsS2b), 'S3': [float(v) for v in obsS3]}
# ---------- placebo loop
st = {k: [] for k in ('S1F', 'S1p', 'S2F', 'S2p', 'S2bt', 'S2bp', 'S3e', 'S3p', 'B1p', 'B3p')}
rem = {'S1': [], 'S2': []}
X5 = []  # residualized J=5 regressors per window (for power and C)
for w in wins:
    for J, s in specs.items():
        b, V, X, e = s.fit(w)
        if J == 0:
            F, p = s.Ftest(b, V, s.R_joint())
            st['S2F'].append(F)
            st['S2p'].append(p)
            t = b[1] / np.sqrt(V[1, 1])
            st['S2bt'].append(t)
            st['S2bp'].append(2 * stats.t.sf(abs(t), s.G - 1))
            rem['S2'].append(remedies(s, b, X, e, s.R_joint()))
        elif J == 5:
            F, p = s.Ftest(b, V, s.R_joint())
            st['S1F'].append(F)
            st['S1p'].append(p)
            est, se, t, p3 = s.ttest(b, V, s.c_cum(25.0))
            st['S3e'].append(est)
            st['S3p'].append(p3)
            rem['S1'].append(remedies(s, b, X, e, s.R_joint()))
            X5.append(X.astype(np.float32))
        else:
            st[f'B{J}p'].append(s.Ftest(b, V, s.R_joint())[1])
st = {k: np.array(v) for k, v in st.items()}


def rate(rej):
    k = int(np.sum(rej))
    return {'FPR': k / len(rej), 'CI': ci(k, len(rej)), 'n': len(rej)}


res['FPR'] = {
    'S1_joint_lag5': rate(st['S1p'] < 0.05),
    'S2_joint_lag0': rate(st['S2p'] < 0.05),
    'S2b_temp2': rate(st['S2bp'] < 0.05),
    'S3_cum25': rate(st['S3p'] < 0.05),
}
res['remedies'] = {S: {k: rate(np.array([r[k] for r in rem[S]])) for k in ('twoway', 'DK5')} for S in ('S1', 'S2')}
res['B_BHM'] = {
    'J0': rate(st['S2p'] < 0.05),
    'J1': rate(st['B1p'] < 0.05),
    'J3': rate(st['B3p'] < 0.05),
    'J5': rate(st['S1p'] < 0.05),
}
res['B_BHM_spearman'] = float(
    stats.spearmanr([0, 1, 3, 5], [res['B_BHM'][k]['FPR'] for k in ('J0', 'J1', 'J3', 'J5')])[0]
)
pp = lambda Tpl, To: float((1 + np.sum(np.abs(Tpl) >= abs(To))) / (len(Tpl) + 1))
res['p_phys'] = {
    'S1': pp(st['S1F'], obsS1),
    'S2': pp(st['S2F'], obsS2),
    'S2b': pp(st['S2bt'], obsS2b),
    'S3': pp(st['S3e'], obsS3[0]),
}
by = {m: float(np.mean(st['S2p'][models == m] < 0.05)) for m in sorted(set(models))}
res['FPR_S2_by_model_range'] = [min(by.values()), max(by.values())]


def negctl(T):
    rej = np.array(
        [
            (1 + np.sum(np.abs(T[models != models[j]]) >= abs(T[j]))) / (np.sum(models != models[j]) + 1) <= 0.05
            for j in range(n)
        ]
    )
    r = rate(rej)
    r['size_valid'] = bool(r['FPR'] <= 0.075 and r['CI'][1] <= 0.10)
    return r


res['negctl'] = {'S1': negctl(st['S1F']), 'S2': negctl(st['S2F'])}
print({k: v for k, v in res.items() if k not in ('models',)}, flush=True)
# ---------- power of the physics test for S1 (planted m x observed J=5 coefficients on a held-out window's placebo temperature)
s5 = specs[5]
R5 = s5.R_joint()
X5 = np.array(X5)
G_ = s5.G
gc = s5.gc
fac = s5.fac


def F_all(yr):
    Fs = np.empty(n)
    for j in range(n):
        X = X5[j].astype(float)
        XtXi = np.linalg.inv(X.T @ X)
        b = XtXi @ (X.T @ yr)
        e = yr - X @ b
        S = np.zeros((G_, X.shape[1]))
        np.add.at(S, gc, X * e[:, None])
        V = fac * XtXi @ (S.T @ S) @ XtXi
        r = R5 @ b
        Fs[j] = r @ np.linalg.solve(R5 @ V @ R5.T, r) / 2
    return Fs


def rawX(w, s):
    cols = []
    for l in range(s.J + 1):
        t = w[s.lagrows[l]]
        cols += [t, t**2]
    return np.column_stack(cols)


rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 12])))
idx = rng.choice(n, size=min(100, n), replace=False)
pw = {}
for mult in ((1,) if os.environ.get('SMOKE') else (1, 2, 4)):
    rej = []
    for j in (idx[:2] if os.environ.get('SMOKE') else idx):
        ypl = s5.y + mult * rawX(wins[j], s5) @ b5o
        Fs = F_all(s5.res(ypl[:, None])[:, 0])
        oth = Fs[models != models[j]]
        rej.append((1 + np.sum(oth >= Fs[j])) / (len(oth) + 1) <= 0.05)
    pw[f'{mult}x'] = float(np.mean(rej))
    print('power', mult, pw[f'{mult}x'], flush=True)
res['power_S1'] = pw
# ---------- C: calibrated set for S3 (cumulative 5-lag effect at 25C), profile = observed J=5 coefficients
GRID = np.round(np.arange(-3, 6.0001, 0.05), 2)
c25 = s5.c_cum(25.0)
A = np.array(
    [X5[j].astype(float) @ np.linalg.solve(X5[j].astype(float).T @ X5[j].astype(float), c25) for j in range(n)]
)
Xo = s5.X(t0)
go = Xo @ b5o
yr = s5.yr
Ay, Ag = A @ yr, A @ go
Eo = float(c25 @ b5o)
p = np.array([(1 + np.sum(np.abs(Ay - m * Ag) >= abs(Eo * (1 - m)) - 1e-15)) / (n + 1) for m in GRID])
acc = GRID[p > 0.05]
tS3 = obsS3[2]
res['C_BHM_S3'] = {
    'calibrated': {
        'lo': float(acc.min()) if len(acc) else None,
        'hi': float(acc.max()) if len(acc) else None,
        'contains_0': bool(p[np.argmin(np.abs(GRID))] > 0.05),
        'p_at_0': float(p[np.argmin(np.abs(GRID))]),
    },
    'published': [1 - 1.96 / abs(tS3), 1 + 1.96 / abs(tS3)],
    'p_curve': p.tolist(),
}
if len(acc):
    res['C_BHM_S3']['width_ratio'] = float((acc.max() - acc.min()) / (2 * 1.96 / abs(tS3)))
print('C', {k: v for k, v in res['C_BHM_S3'].items() if k != 'p_curve'}, flush=True)
json.dump(
    res,
    open(f'{OUT}/plan12_bhm.json' if not os.environ.get('SMOKE') else f'{RESULTS}/smoke.json', 'w'),
    indent=1,
    default=float,
)
