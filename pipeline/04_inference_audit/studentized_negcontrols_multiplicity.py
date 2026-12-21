"""Studentized physics p, real-exposure negative control, observed-like subsets,
volcanic sensitivity (BK), Holm, familywise any-horizon FPR, t-LAHR remedy (CM), mechanism LPM. Output results/plan13.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, os, numpy as np, pandas as pd
from scipy import stats

OUT = f'{RESULTS}'


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


def rate(rej):
    rej = np.asarray(rej, bool)
    k = int(rej.sum())
    return {'FPR': k / len(rej), 'CI': ci(k, len(rej)), 'n': int(len(rej))}


def pval(T, to):
    T = np.asarray(T)
    return float((1 + np.sum(np.abs(T) >= abs(to) - 1e-12)) / (len(T) + 1))


def negctl(T, models):
    T = np.asarray(T)
    models = np.asarray(models)
    rej = [pval(T[models != models[j]], T[j]) <= 0.05 for j in range(len(T))]
    r = rate(rej)
    r['size_valid'] = bool(r['FPR'] <= 0.075 and r['CI'][1] <= 0.10)
    return r


def lpm(rej, x):
    X = np.column_stack([np.ones(len(x)), x])
    y = np.asarray(rej, float)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    e = y - X @ b
    XtXi = np.linalg.inv(X.T @ X)
    V = XtXi @ (X.T * e**2) @ X @ XtXi * len(y) / (len(y) - 2)
    return {'slope': float(b[1]), 'se_HC1': float(np.sqrt(V[1, 1]))}


res = {}
# ======================================================= CM
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)
Lo, No, seo, _, _ = fit(E0, C0)
to_cm = Lo / seo
mods = np.array([m for m, _, _ in wins])


def sc(e, c):
    return e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd


TS, TU, LS, rejk = [], [], [], []
lagof = np.array([int(nm[-1]) for nm in names])
for m, e, c in wins:
    es, cs = sc(e, c)
    L, N, se, X, XtXi = fit(es, cs)
    TS.append(L / se)
    LS.append(L)
    Lu, _, seu, _, _ = fit(e, c)
    TU.append(Lu / seu)
    b = XtXi @ (X.T @ yd)
    u = yd - X @ b
    rk = []
    for k in range(NL + 1):
        ck = np.where(lagof <= k, cL, 0.0)
        a = X @ (XtXi @ ck)
        s = np.bincount(gc, weights=a * u, minlength=G)
        rk.append(abs(ck @ b) / np.sqrt(G / (G - 1) * (s @ s)) > stats.t.ppf(0.975, G - 1))
    rejk.append(rk)
TS, TU, LS, rejk = map(np.array, (TS, TU, LS, rejk))
rej5 = rejk[:, NL]
res['CM'] = {
    't_obs_cr1': float(to_cm),
    'p_stud_scaled': pval(TS, to_cm),
    'p_stud_unscaled': pval(TU, to_cm),
    'p_raw_scaled': pval(LS, Lo),
    'max_abs_diff_t_scaled_vs_unscaled': float(np.max(np.abs(TS - TU))),
    'negctl_stud': negctl(TS, mods),
    'familywise_any_k': rate(rejk.any(1)),
    'FPR_check_L': rate(rej5),
}


# observed-like subset
def r1(x):
    return float(np.corrcoef(x[:-1], x[1:])[0, 1])


r1o, sko = r1(E0), float(stats.skew(E0))
r1w = np.array([r1(e) for _, e, _ in wins])
skw = np.array([stats.skew(e) for _, e, _ in wins])
sub = (np.abs(r1w - r1o) <= 0.10) & (np.abs(skw - sko) <= 0.5)
res['CM']['obslike'] = {
    'n': int(sub.sum()),
    'r1_obs': r1o,
    'skew_obs': sko,
    'FPR': rate(rej5[sub]) if sub.sum() else None,
    'p_raw': pval(LS[sub], Lo) if sub.sum() else None,
    'p_stud': pval(TS[sub], to_cm) if sub.sum() else None,
}
res['CM']['mechanism_LPM_rej_on_r1'] = lpm(rej5, r1w)
# real-exposure negative control: observed ENSO 1871-1959
rc = pd.read_csv(f'{DERIVED}/enso_reconstruction/enso_recon_1871_2019.csv', index_col=0)
neg = []
for y0 in range(1871, 1901):
    seg = rc.loc[y0 : y0 + 59]
    assert len(seg) == 60 and seg.index.max() <= 1959
    e, c = seg.E_mapped.values.copy(), seg.C_mapped.values.copy()
    t = np.arange(60)
    e -= np.polyval(np.polyfit(t, e, 1), t)
    c -= np.polyval(np.polyfit(t, c, 1), t)
    es, cs = sc(e, c)
    L, N, se, _, _ = fit(es, cs)
    neg.append(
        {
            'start': y0,
            'rej_cr1': bool(abs(L / se) > stats.t.ppf(0.975, G - 1)),
            'p_raw': pval(LS, L),
            'p_stud': pval(TS, L / se),
        }
    )
nd = pd.DataFrame(neg)
res['CM']['real_exposure_negctl'] = {
    'n_windows': len(nd),
    'FPR_cr1': float(nd.rej_cr1.mean()),
    'share_p_raw_le05': float((nd.p_raw <= 0.05).mean()),
    'share_p_stud_le05': float((nd.p_stud <= 0.05).mean()),
    'mean_p_raw': float(nd.p_raw.mean()),
    'mean_p_stud': float(nd.p_stud.mean()),
    'consistent_raw': bool((nd.p_raw <= 0.05).mean() <= 0.15 and nd.p_raw.mean() >= 0.3),
    'consistent_stud': bool((nd.p_stud <= 0.05).mean() <= 0.15 and nd.p_stud.mean() >= 0.3),
}
# t-LAHR
gr = d.gr_pwt_frac.values
dd = d[['iso', 'year']].copy()
dd['g'] = gr
g1 = dd.groupby('iso').g.shift(1).values
g2 = dd.groupby('iso').g.shift(2).values
ok1 = dd.groupby('iso').year.shift(1).values == dd.year.values - 1
ok2 = dd.groupby('iso').year.shift(2).values == dd.year.values - 2
samp = (d.year.values >= 1967) & ok1 & ok2 & np.isfinite(g1) & np.isfinite(g2)
gs = g[samp]
ys = d.year.values[samp]
ycode = pd.Categorical(ys).codes
Ty = ycode.max() + 1
dms = lambda M: M - pd.DataFrame(M).groupby(gs).transform('mean').values
names7 = [f'{v}{l}' for l in range(NL + 2) for v in ('e', 'et', 'c', 'ct')]
cL7 = np.array(
    [
        (
            TP
            if n.startswith('et') and int(n[2:]) <= NL
            else (1.0 if n.startswith('e') and not n.startswith('et') and int(n[1:]) <= NL else 0.0)
        )
        for n in names7
    ]
)
ys_ = dms(gr[samp][:, None])[:, 0]
possub = pos[samp]
tEs, tCs = tE[samp], tC[samp]


def lahr(E, C):
    cols = []
    for l in range(NL + 2):
        e = E[possub - l]
        c = C[possub - l]
        cols += [e, e * tEs, c, c * tCs]
    X = dms(np.column_stack(cols + [g1[samp], g2[samp]]))
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ (X.T @ ys_)
    u = ys_ - X @ b
    cc = np.concatenate([cL7, [0, 0]])
    a = X @ (XtXi @ cc)
    s = np.bincount(ycode, weights=a * u, minlength=Ty)
    return cc @ b, np.sqrt(Ty / (Ty - 1) * (s @ s))


assert possub.min() - (NL + 1) >= 0
lr = []
for m, e, c in wins:
    es, cs = sc(e, c)
    b_, s_ = lahr(es, cs)
    lr.append(abs(b_ / s_) > stats.t.ppf(0.975, Ty - 1))
bo, so = lahr(E0, C0)
res['CM']['tLAHR'] = {
    'FPR': rate(lr),
    'obs_est': float(bo),
    'obs_t': float(bo / so),
    'n_obs': int(samp.sum()),
    'T_years': int(Ty),
    'restores_size': bool(np.mean(lr) <= 0.075 and rate(lr)['CI'][1] <= 0.10),
}
print('CM', json.dumps(res['CM'], default=float)[:1500], flush=True)
# ======================================================= BK
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)
modsb = np.array([m for m, _ in wins])
sh = [s / s.std(ddof=1) * obs_sd for _, s in wins]
B = np.array([lp(s, ly0, hs=tuple(range(11))) for s in sh])
O = lp(sh0, ly0, hs=tuple(range(11)))
T6, T10 = B[:, 6, 0] / B[:, 6, 1], B[:, 10, 0] / B[:, 10, 1]
rejh = np.abs(B[:, :, 0] / B[:, :, 1]) > 1.96
r1b = np.array([pd.Series(s).autocorr(1) for s in sh])
res['BK'] = {
    't_obs_h6': float(O[6, 0] / O[6, 1]),
    'p_stud_h6': pval(T6, O[6, 0] / O[6, 1]),
    'p_raw_h6': pval(B[:, 6, 0], O[6, 0]),
    'p_stud_h10': pval(T10, O[10, 0] / O[10, 1]),
    'p_raw_h10': pval(B[:, 10, 0], O[10, 0]),
    'obs_h10': O[10].tolist(),
    'negctl_stud_h6': negctl(T6, modsb),
    'familywise_any_h': rate(rejh.any(1)),
    'FPR_check_h6': rate(rejh[:, 6]),
    'mechanism_LPM_rej_on_r1': lpm(rejh[:, 6], r1b),
}
subb = np.abs(r1b - r1_obs) <= 0.10
res['BK']['obslike'] = {
    'n': int(subb.sum()),
    'r1_obs': float(r1_obs),
    'median_r1_all': float(np.median(r1b)),
    'FPR_h6': rate(rejh[subb, 6]),
    'p_raw_h6': pval(B[subb, 6, 0], O[6, 0]),
    'p_stud_h6': pval(T6[subb], O[6, 0] / O[6, 1]),
}
# real-exposure: Berkeley Earth 1850-1949
a = np.loadtxt(f'{RAW}/observations/BerkeleyEarth_Land_and_Ocean_summary.txt', comments='%')
be = pd.Series(a[:, 1], index=a[:, 0].astype(int))
negb = []
for y0 in range(1850, 1888):
    x = be.loc[y0 : y0 + 62].values
    assert len(x) == 63 and y0 + 62 <= 1949
    s = fe2(gmst_window(x))
    s = s / s.std(ddof=1) * obs_sd
    r = lp(s, ly0, hs=(6,))[0]
    negb.append(
        {
            'start': y0,
            'rej_nw': bool(abs(r[0] / r[1]) > 1.96),
            'p_raw': pval(B[:, 6, 0], r[0]),
            'p_stud': pval(T6, r[0] / r[1]),
        }
    )
nb = pd.DataFrame(negb)
res['BK']['real_exposure_negctl'] = {
    'n_windows': len(nb),
    'FPR_nw': float(nb.rej_nw.mean()),
    'share_p_raw_le05': float((nb.p_raw <= 0.05).mean()),
    'share_p_stud_le05': float((nb.p_stud <= 0.05).mean()),
    'mean_p_raw': float(nb.p_raw.mean()),
    'mean_p_stud': float(nb.p_stud.mean()),
    'consistent_raw': bool((nb.p_raw <= 0.05).mean() <= 0.15 and nb.p_raw.mean() >= 0.3),
    'consistent_stud': bool((nb.p_stud <= 0.05).mean() <= 0.15 and nb.p_stud.mean() >= 0.3),
}
# volcanic sensitivity
VY = [1963, 1964, 1982, 1983, 1991, 1992]


def lpv(shock, ly, h=6):
    s = pd.Series(shock, index=YRS)
    L = pd.Series(ly, index=YRS)
    dy = L.diff()
    r = pd.Series(rec, index=YRS)
    tr = pd.Series(YRS - 1959, index=YRS, dtype=float)
    Y = L.shift(-h) - L.shift(1)
    Dv = pd.concat([pd.Series((YRS == v).astype(float), index=YRS) for v in VY], axis=1)
    X = pd.concat([s, s.shift(1), s.shift(2), dy.shift(1), dy.shift(2), r, r.shift(1), r.shift(2), tr, Dv], axis=1)
    M = pd.concat([Y, X], axis=1).dropna()
    Xv = np.column_stack([M.iloc[:, 1:].values, np.ones(len(M))])
    yv = M.iloc[:, 0].values
    Xv = Xv[:, np.abs(Xv).sum(0) > 0]
    b = np.linalg.lstsq(Xv, yv, rcond=None)[0]
    e = yv - Xv @ b
    XtXi = np.linalg.pinv(Xv.T @ Xv)
    u = Xv * e[:, None]
    Sm = u.T @ u
    for j in range(1, 5):
        Gm = u[j:].T @ u[:-j]
        Sm += (1 - j / 5) * (Gm + Gm.T)
    V = XtXi @ Sm @ XtXi * len(M) / (len(M) - Xv.shape[1])
    return b[0], np.sqrt(V[0, 0])


Vb = np.array([lpv(s, ly0) for s in sh])
Vo = lpv(sh0, ly0)
res['BK']['volcanic'] = {
    'obs_h6': [float(Vo[0]), float(Vo[1])],
    'FPR_h6': rate(np.abs(Vb[:, 0] / Vb[:, 1]) > 1.96),
    'p_raw_h6': pval(Vb[:, 0], Vo[0]),
    'p_stud_h6': pval(Vb[:, 0] / Vb[:, 1], Vo[0] / Vo[1]),
}
print('BK', json.dumps(res['BK'], default=float)[:1800], flush=True)
# ======================================================= Krichene studentized (same quantile-mapping key order as krichene.py)
src = open(f'{ROOT}/pipeline/03_case_studies/krichene.py').read().split("obs = analyse(P0)")[0]
exec(src)


def tL(P):
    Xr = F.resid(F.X(P))
    XtXi = np.linalg.inv(Xr.T @ Xr)
    b = XtXi @ (Xr.T @ yres)
    e = yres - Xr @ b
    a = Xr @ (XtXi @ cL)
    s = np.bincount(gi, weights=a * e, minlength=G)
    return cL @ b, (cL @ b) / np.sqrt(G / (G - 1) * (s @ s))


Lk, tk = tL(P0)
TK = np.array([tL(qmap(EXP[w]))[1] for w in range(EXP.shape[0])])
res['KR'] = {'L_obs': float(Lk), 't_obs_cr1': float(tk), 'p_stud': pval(TK, tk)}
print('KR', res['KR'], flush=True)
# ======================================================= Holm
yh = json.load(open(f'{OUT}/pi_yh.json'))
kr = json.load(open(f'{OUT}/pi_kr.json'))


def find(d, key):
    if isinstance(d, dict):
        for k, v in d.items():
            if k == key:
                return v
            r_ = find(v, key)
            if r_ is not None:
                return r_
    return None


raw = {
    'CM_L': 0.008869179600886918,
    'BK_h6': res['BK']['p_raw_h6'],
    'BHM_S1': 0.5373134328358209,
    'BHM_S2': 0.003316749585406302,
    'KR_L': 0.11842105263157894,
    'YH_L': 0.5470085470085471,
}
stud = {
    'CM_L': res['CM']['p_stud_scaled'],
    'BK_h6': res['BK']['p_stud_h6'],
    'BHM_S1': 0.5373134328358209,
    'BHM_S2': 0.003316749585406302,
    'KR_L': res['KR']['p_stud'],
    'YH_L': 0.5470085470085471,
}


def holm(p):
    k = sorted(p, key=p.get)
    m = len(k)
    out = {}
    run = 0
    for i, key in enumerate(k):
        run = max(run, min(1, (m - i) * p[key]))
        out[key] = run
    return out


res['Holm'] = {
    'raw_inputs': raw,
    'raw_adjusted': holm(raw),
    'stud_inputs': stud,
    'stud_adjusted': holm(stud),
    'note': 'KR_L and YH_L raw p from pi_kr.json and pi_yh.json (mapped L); YH has no studentized p (non-identifying test); BHM S1/S2 are F-based',
}
print('Holm', res['Holm'], flush=True)
json.dump(res, open(f'{OUT}/plan13.json', 'w'), indent=1, default=float)
