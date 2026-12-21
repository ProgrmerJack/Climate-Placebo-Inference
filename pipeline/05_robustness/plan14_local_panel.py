"""BHM (local temperature panel): §1 null-imposed FPR (S1, S2), §2 consistent-construction power for S1 (seed-12 and seed-140
100-truth sets), §3 persistence test (lags 1-5 joint F, lag-0 temperature terms imputed at s x observed J=5 values; Berger-Boos),
§5 null ladder (G1 iid, G2 country AR(1) with resampled cross-country innovation years, G3 circular block bootstrap of observed years),
§7 equal-model-weight p, model bootstrap, per-model heterogeneity. Placebo windows rebuilt exactly as burke_hsiang_miguel_placebo.py.
Output results/plan14_bhm.json."""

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
sys.path.insert(0, f'{LIB}')
src = (
    open(f'{ROOT}/pipeline/04_inference_audit/burke_hsiang_miguel_placebo.py').read().split("# ---------- observed")[0]
)
exec(src)
exec(
    open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read().split("res = {}")[0].split('"""', 2)[2]
)  # helpers (ci, rate, pval, rng, ew_p, mboot, hetero, cbb, detr)
s0_, s5 = specs[0], specs[5]
R5 = s5.R_joint()
R0 = s0_.R_joint()


def rawX(w, s):
    cols = []
    for l in range(s.J + 1):
        t = w[s.lagrows[l]]
        cols += [t, t**2]
    return np.column_stack(cols)


b5o, V5o, X5o, _ = s5.fit(t0)
b0o, V0o, X0o, _ = s0_.fit(t0)
F1o = s5.Ftest(b5o, V5o, R5)[0]
F2o = s0_.Ftest(b0o, V0o, R0)[0]
g5 = rawX(t0, s5) @ b5o
g0 = rawX(t0, s0_) @ b0o  # fitted temperature effects (raw, in y units)
X5 = [s5.X(w) for w in wins]
X0l = [s0_.X(w) for w in wins]


def Fstat(X, yr, s, R):
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ (X.T @ yr)
    e = yr - X @ b
    S = np.zeros((s.G, X.shape[1]))
    np.add.at(S, s.gc, X * e[:, None])
    V = s.fac * XtXi @ (S.T @ S) @ XtXi
    r_ = R @ b
    return float(r_ @ np.linalg.solve(R @ V @ R.T, r_) / R.shape[0])


fc1, fc0 = stats.f.isf(0.05, 2, s5.G - 1), stats.f.isf(0.05, 2, s0_.G - 1)
B = {}
# §1
y5s = s5.res((s5.y - g5)[:, None])[:, 0]
y0s = s0_.res((s0_.y - g0)[:, None])[:, 0]
F1 = np.array([Fstat(X, s5.yr, s5, R5) for X in X5])
F2 = np.array([Fstat(X, s0_.yr, s0_, R0) for X in X0l])
F1s = np.array([Fstat(X, y5s, s5, R5) for X in X5])
F2s = np.array([Fstat(X, y0s, s0_, R0) for X in X0l])
B['FPR_yobs'] = {'S1': rate(F1 > fc1), 'S2': rate(F2 > fc0)}
B['nullimposed_FPR'] = {'S1': rate(F1s > fc1), 'S2': rate(F2s > fc0)}
print(
    'BHM §1',
    {
        k: {kk: round(vv['FPR'], 3) for kk, vv in v.items()}
        for k, v in (('yobs', B['FPR_yobs']), ('null', B['nullimposed_FPR']))
    },
    flush=True,
)
# §2 power for S1, consistent construction
pw = {}
for tag, k in (('seed12', 12), ('seed140', 140)):
    idx = rng(k).choice(n, size=100, replace=False)
    pw[tag] = {}
    for m in (0, 1, 2):
        rej = []
        for j in idx:
            ypl = s5.y - m * g5 + m * (rawX(wins[j], s5) @ b5o)
            yr = s5.res(ypl[:, None])[:, 0]
            Fs = np.array([Fstat(X, yr, s5, R5) for X in X5])
            oth = Fs[models != models[j]]
            rej.append((1 + np.sum(oth >= Fs[j])) / (len(oth) + 1) <= 0.05)
        r_ = float(np.mean(rej))
        pw[tag][f'{m}x'] = {'power': r_, 'mc_se': float(np.sqrt(r_ * (1 - r_) / 100))}
        print('BHM §2', tag, m, r_, flush=True)
B['power_consistent_S1'] = pw
# §3 persistence: joint F on sums of lags 1-5 (temp, temp2) in J=5 model; lag-0 temp terms imputed at s x observed
Rp = np.zeros((2, 12))
Rp[0, 2::2] = 1
Rp[1, 3::2] = 1
Fpo = s5.Ftest(b5o, V5o, Rp)[0]
c0 = np.zeros(12)
c0[0] = 1
c0[1] = 50.0  # lag-0 marginal effect at 25 C
tj = float(c0 @ b5o / np.sqrt(c0 @ V5o @ c0))
lag0fit = rawX(t0, s5)[:, :2] @ b5o[:2]
sgrid = np.round(np.arange(1 - 3.29 / abs(tj), 1 + 3.29 / abs(tj) + 1e-9, 0.05), 3)
ps = []
for s in sgrid:
    yr = s5.res((s5.y - s * lag0fit)[:, None])[:, 0]
    Fs = np.array([Fstat(X, yr, s5, Rp) for X in X5])
    ps.append(float((1 + np.sum(Fs >= Fpo)) / (n + 1)))
B['persistence'] = {
    'F_obs': float(Fpo),
    'p_F_obs_analytic': float(stats.f.sf(Fpo, 2, s5.G - 1)),
    'lag0_t25': tj,
    's_grid': [float(sgrid[0]), float(sgrid[-1])],
    'p_at_s1': ps[int(np.argmin(np.abs(sgrid - 1)))],
    'BB_p': float(min(1, max(ps) + 0.001)),
}
print('BHM §3', B['persistence'], flush=True)
# §5 ladder: observed country anomaly matrix 1960-2010 (detrended), sd and mean per country
isos_ = [c for c in ISOS if c in stat]
yrs = np.arange(Y0, Y0 + W)
M = np.full((W, len(isos_)), np.nan)
for k, c in enumerate(isos_):
    g = obs[obs.iso == c]
    t = g.year.values.astype(float)
    x = g.UDel_temp_popweight.values
    r_ = x - np.polyval(np.polyfit(t, x, 1), t) if len(x) > 2 else x - x.mean()
    M[g.year.values - Y0, k] = r_
sdv = np.array([stat[c][1] for c in isos_])
muv = np.array([stat[c][0] for c in isos_])
phis = np.array(
    [
        (
            np.corrcoef(
                M[:-1, k][np.isfinite(M[:-1, k]) & np.isfinite(M[1:, k])],
                M[1:, k][np.isfinite(M[:-1, k]) & np.isfinite(M[1:, k])],
            )[0, 1]
            if np.sum(np.isfinite(M[:-1, k]) & np.isfinite(M[1:, k])) > 5
            else 0.0
        )
        for k in range(len(isos_))
    ]
)
phis = np.nan_to_num(np.clip(phis, -0.95, 0.95))
Uinn = (M[1:] - phis * M[:-1]) / (
    sdv * np.sqrt(1 - phis**2)
)  # standardized innovations, years x countries (NaN where missing)
r = rng(143)


def fillna(A_):
    A_ = A_.copy()
    m_ = ~np.isfinite(A_)
    A_[m_] = r.normal(0, 1, m_.sum()) * np.broadcast_to(sdv, A_.shape)[m_]
    return A_


def gen(kind):
    if kind == 'G1':
        S = r.normal(0, 1, (W, len(isos_))) * sdv
    elif kind == 'G2':
        S = np.zeros((W + 50, len(isos_)))
        for t in range(1, W + 50):
            u = Uinn[r.integers(0, W - 1)]
            u = np.where(np.isfinite(u), u, r.normal(0, 1, len(isos_)))
            S[t] = phis * S[t - 1] + u * sdv * np.sqrt(1 - phis**2)
        S = S[50:]
    else:
        S = fillna(M)[cbb(W, 5, r)]
    tt = np.arange(W)
    S = S - np.vander(tt, 2) @ np.linalg.lstsq(np.vander(tt, 2), S, rcond=None)[0]
    S = S / S.std(0, ddof=1) * sdv + muv
    full = np.full(len(D), np.nan)
    for k, c in enumerate(isos_):
        rows = (rowiso == c) & inwin
        full[rows] = S[rowyr[rows] - Y0, k]
    return full


lad = {}
for kind in ('G1', 'G2', 'G3'):
    a1, a2 = [], []
    for _ in range(600):
        w = gen(kind)
        a1.append(Fstat(s5.X(w), s5.yr, s5, R5))
        a2.append(Fstat(s0_.X(w), s0_.yr, s0_, R0))
    a1, a2 = np.array(a1), np.array(a2)
    lad[kind] = {
        'FPR_S1': rate(a1 > fc1),
        'FPR_S2': rate(a2 > fc0),
        'p_obs_S1': float((1 + np.sum(a1 >= F1o)) / 601),
        'p_obs_S2': float((1 + np.sum(a2 >= F2o)) / 601),
        'picontrol_vs_null_S1': rate([(1 + np.sum(a1 >= v)) / 601 <= 0.05 for v in F1]),
        'picontrol_vs_null_S2': rate([(1 + np.sum(a2 >= v)) / 601 <= 0.05 for v in F2]),
    }
    print(
        'BHM §5',
        kind,
        lad[kind]['FPR_S1']['FPR'],
        lad[kind]['FPR_S2']['FPR'],
        lad[kind]['p_obs_S1'],
        lad[kind]['p_obs_S2'],
        lad[kind]['picontrol_vs_null_S1']['FPR'],
        lad[kind]['picontrol_vs_null_S2']['FPR'],
        flush=True,
    )
lad['G4_picontrol'] = {
    'FPR_S1': rate(F1 > fc1),
    'FPR_S2': rate(F2 > fc0),
    'p_obs_S1': float((1 + np.sum(F1 >= F1o)) / (n + 1)),
    'p_obs_S2': float((1 + np.sum(F2 >= F2o)) / (n + 1)),
}
B['ladder'] = lad
# §7 (F statistics are non-negative; pval on |F| is the one-sided upper-tail p used throughout)
B['robust'] = {
    'ew_p_S1': ew_p(F1, F1o, models),
    'ew_p_S2': ew_p(F2, F2o, models),
    'mboot_p_S1': mboot(F1, F1o, models, 144),
    'mboot_p_S2': mboot(F2, F2o, models, 144),
    'hetero_S1': hetero(F1, models, 145),
    'hetero_S2': hetero(F2, models, 145),
}
print('BHM §7', B['robust'], flush=True)
json.dump(B, open(f'{OUT}/plan14_bhm.json', 'w'), indent=1, default=float)
print('done')
