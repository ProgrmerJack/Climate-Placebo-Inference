"""Fidelity-matched placebo populations (§2) and §3 (resolution and fragility of physics p-values) for CM, BK and BHM.
Dense window set = union of the six non-overlapping offset sets (offset = 0, step, ..., 5*step; step = window length / 6, rounded);
offset 0 is the window set of the main analysis ("registered" in the result keys). Output results/plan17_dense.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, os, sys, numpy as np, pandas as pd
from scipy import stats, optimize

OUT = f'{RESULTS}'


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


def pval(T, to, w=None):
    hit = (np.abs(np.asarray(T)) >= abs(to) - 1e-12).astype(float)
    if w is None:
        return float((1 + hit.sum()) / (len(hit) + 1))
    w = np.asarray(w, float)
    w = w / w.sum() * (w.sum() ** 2 / (w**2).sum())
    return float((1 + (w * hit).sum()) / (1 + w.sum()))


def rate(rej, w=None):
    rej = np.asarray(rej, bool)
    if w is None:
        k = int(rej.sum())
        return {'FPR': k / len(rej), 'CI': ci(k, len(rej)), 'n': int(len(rej))}
    w = np.asarray(w, float)
    ne = w.sum() ** 2 / (w**2).sum()
    f = float((w * rej).sum() / w.sum())
    ke = f * ne
    lo = float(stats.beta.ppf(0.025, ke, ne - ke + 1)) if ke > 0 else 0.0
    hi = float(stats.beta.ppf(0.975, ke + 1, ne - ke)) if ke < ne else 1.0
    return {'FPR': f, 'CI': [lo, hi], 'n_eff': float(ne)}


def wy(Traw, Tstud, oraw, ostud):
    n = len(Traw)
    ar, as_ = np.abs(Traw), np.abs(Tstud)
    pr = np.array([(1 + np.sum(np.delete(ar, j) >= ar[j] - 1e-12)) / n for j in range(n)])
    ps = np.array([(1 + np.sum(np.delete(as_, j) >= as_[j] - 1e-12)) / n for j in range(n)])
    mo = min(pval(Traw, oraw), pval(Tstud, ostud))
    return float((1 + np.sum(np.minimum(pr, ps) <= mo + 1e-12)) / (n + 1)), float(mo)


def skew(x):
    return float(stats.skew(x))


def ar(x, k=1):
    x = np.asarray(x, float)
    return float(np.corrcoef(x[:-k], x[k:])[0, 1])


def detr(x):
    t = np.arange(len(x))
    return x - np.polyval(np.polyfit(t, x, 1), t)


def matched(Dg, dobs, stats_fn):
    """Dg: n x q diagnostics; dobs: q; stats_fn(mask_or_weights) -> dict. Returns the §2 matched analyses."""
    n, q = Dg.shape
    S = np.cov(Dg.T)
    Si = np.linalg.inv(S)
    z = Dg - dobs
    md = np.einsum('ij,jk,ik->i', z, Si, z)
    out = {'balance': {'obs': dobs.tolist(), 'median_all': np.median(Dg, 0).tolist()}}
    for tag, frac in (('nearest20', 0.2), ('nearest10', 0.1)):
        k = int(round(frac * n))
        sel = np.argsort(md)[:k]
        mask = np.zeros(n, bool)
        mask[sel] = True
        o = stats_fn(mask=mask)
        o['n'] = k
        o['median_matched'] = np.median(Dg[mask], 0).tolist()
        out[tag] = o
    # entropy balancing on standardized diagnostics
    zs = z / Dg.std(0)
    f = lambda lam: np.log(np.mean(np.exp(zs @ lam - np.max(zs @ lam)))) + np.max(zs @ lam)
    g = (
        lambda lam: (np.exp(zs @ lam - np.max(zs @ lam))[:, None] * zs).sum(0)
        / np.exp(zs @ lam - np.max(zs @ lam)).sum()
    )
    r = optimize.minimize(f, np.zeros(q), jac=g, method='BFGS', options={'gtol': 1e-10, 'maxiter': 2000})
    w = np.exp(zs @ r.x - np.max(zs @ r.x))
    w /= w.sum()
    imb = float(np.max(np.abs((w[:, None] * zs).sum(0))))
    feas = bool(imb < 1e-4)
    o = stats_fn(weights=w) if feas else {}
    o.update(
        {
            'feasible': feas,
            'max_std_imbalance': imb,
            'ESS': float(1 / (w**2).sum()),
            'weighted_mean': (w[:, None] * Dg).sum(0).tolist(),
        }
    )
    out['entropy_balance'] = o
    one = {}
    for j in range(q):
        k = int(round(0.2 * n))
        sel = np.argsort(np.abs(Dg[:, j] - dobs[j]))[:k]
        mask = np.zeros(n, bool)
        mask[sel] = True
        one[j] = stats_fn(mask=mask)
    out['one_at_a_time_nearest20'] = one
    return out


def resolution(T_by, obs_by, offs, n_reg_check=None):
    """T_by: dict name -> array over dense windows; offs: offset class per window (0 = main analysis)."""
    o = {}
    for nm, T in T_by.items():
        to = obs_by[nm]
        k = int(np.sum(np.abs(T) >= abs(to) - 1e-12))
        per = [pval(T[offs == c], to) for c in range(6)]
        kr = int(np.sum(np.abs(T[offs == 0]) >= abs(to) - 1e-12))
        nr = int(np.sum(offs == 0))
        o[nm] = {
            'dense_p': pval(T, to),
            'dense_k': k,
            'dense_n': int(len(T)),
            'offset_p': per,
            'offset_range': [min(per), max(per)],
            'registered_p': per[0],
            'registered_k': kr,
            'registered_n': nr,
            'registered_CP_k_over_n': ci(kr, nr),
            'p_if_one_more_exceedance_registered': float((kr + 2) / (nr + 1)),
        }
    return o


res = {}
# =========================================================== CM
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("wins, gate = [], {}")[0]
exec(src)
gate = json.load(open(f'{OUT}/pi_cm.json'))['gate']
passm = sorted(m for m, v in gate.items() if isinstance(v, dict) and v['pass'])
rows = []
for m in passm:
    z = np.load(f'{PICTRL}/enso_{m}.npz')
    E, C = z['E'][50:], z['C'][50:]
    for o in range(6):
        for i in range(o * 10, len(E) - 59, 60):
            e, c = detr(E[i : i + 60].copy()), detr(C[i : i + 60].copy())
            rows.append((m, o, e, c))
offs = np.array([r[1] for r in rows])
n = len(rows)
print('CM dense windows', n, 'main analysis', int((offs == 0).sum()), flush=True)
Lo, No, seo, _, _ = fit(E0, C0)
tcrit = stats.t.ppf(0.975, G - 1)
L, S_ = [], []
for _, _, e, c in rows:
    l, _, se, _, _ = fit(e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd)
    L.append(l)
    S_.append(l / se)
L, S_ = np.array(L), np.array(S_)
Dg = np.array([[skew(e), skew(c), ar(e), ar(c)] for _, _, e, c in rows])
dobs = np.array([skew(detr(E0)), skew(detr(C0)), ar(detr(E0)), ar(detr(C0))])


def cm_stats(mask=None, weights=None):
    if mask is not None:
        return {
            'p_raw': pval(L[mask], Lo),
            'p_stud': pval(S_[mask], Lo / seo),
            'FPR_cr1': rate(np.abs(S_[mask]) > tcrit),
        }
    return {
        'p_raw': pval(L, Lo, weights),
        'p_stud': pval(S_, Lo / seo, weights),
        'FPR_cr1': rate(np.abs(S_) > tcrit, weights),
    }


reg = offs == 0
res['CM'] = {
    'diag_names': ['skew_E', 'skew_C', 'ar1_E', 'ar1_C'],
    'n_dense': n,
    'registered_check': {'p_raw': pval(L[reg], Lo), 'p_stud': pval(S_[reg], Lo / seo), 'n': int(reg.sum())},
    'obs_diag_percentile_in_dense': [float(np.mean(Dg[:, j] <= dobs[j])) for j in range(4)],
    'all_dense': cm_stats(mask=np.ones(n, bool)),
    'resolution': resolution({'raw': L, 'stud': S_}, {'raw': Lo, 'stud': Lo / seo}, offs),
    'WY_dense': wy(L, S_, Lo, Lo / seo),
    'WY_registered': wy(L[reg], S_[reg], Lo, Lo / seo),
}
print(
    'CM',
    {
        k: v
        for k, v in res['CM'].items()
        if k in ('registered_check', 'all_dense', 'WY_dense', 'WY_registered', 'obs_diag_percentile_in_dense')
    },
    flush=True,
)
res['CM']['matched'] = matched(Dg, dobs, cm_stats)
print(
    'CM matched',
    {
        k: {kk: vv for kk, vv in v.items() if kk in ('p_raw', 'p_stud', 'FPR_cr1', 'n', 'ESS', 'feasible')}
        for k, v in res['CM']['matched'].items()
        if k in ('nearest20', 'nearest10', 'entropy_balance')
    },
    flush=True,
)
json.dump(res, open(f'{OUT}/plan17_dense.json', 'w'), indent=1, default=float)
# =========================================================== BK
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("wins, gate = [], {}")[0]
exec(src)
_p14 = open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read()
exec('def lpn(shock, ly, h=6):' + _p14.split('def lpn(shock, ly, h=6):')[1].split('modsb = np.array')[0])
gate = json.load(open(f'{OUT}/pi_bk.json'))['gate']
passm = sorted(m for m, v in gate.items() if isinstance(v, dict) and v['pass'])
rows = []
for m in passm:
    x = np.load(f'{PICTRL}/gmst_{m}.npy')[50:]
    for o in range(6):
        for i in range(o * 10, len(x) - 62, 63):
            w = x[i : i + 63]
            rows.append((m, o, fe2(gmst_window(w))))
offs = np.array([r[1] for r in rows])
n = len(rows)
print('BK dense windows', n, 'main analysis', int((offs == 0).sum()), flush=True)
O6, S6 = lpn(sh0, ly0)
R = np.array([lpn(s / s.std(ddof=1) * obs_sd, ly0) for _, _, s in rows])
Tb, Ts = R[:, 0], R[:, 0] / R[:, 1]
so = sh0[np.isfinite(sh0)]
Dg = np.array([[ar(s), ar(s, 2), skew(s), float(stats.kurtosis(s))] for _, _, s in rows])
dobs = np.array([ar(so), ar(so, 2), skew(so), float(stats.kurtosis(so))])


def bk_stats(mask=None, weights=None):
    if mask is not None:
        return {'p_raw': pval(Tb[mask], O6), 'p_stud': pval(Ts[mask], O6 / S6), 'FPR_nw': rate(np.abs(Ts[mask]) > 1.96)}
    return {
        'p_raw': pval(Tb, O6, weights),
        'p_stud': pval(Ts, O6 / S6, weights),
        'FPR_nw': rate(np.abs(Ts) > 1.96, weights),
    }


reg = offs == 0
res['BK'] = {
    'diag_names': ['ar1', 'ar2', 'skew', 'exkurt'],
    'n_dense': n,
    'registered_check': {'p_raw': pval(Tb[reg], O6), 'p_stud': pval(Ts[reg], O6 / S6), 'n': int(reg.sum())},
    'obs_diag_percentile_in_dense': [float(np.mean(Dg[:, j] <= dobs[j])) for j in range(4)],
    'all_dense': bk_stats(mask=np.ones(n, bool)),
    'resolution': resolution({'raw': Tb, 'stud': Ts}, {'raw': O6, 'stud': O6 / S6}, offs),
    'WY_dense': wy(Tb, Ts, O6, O6 / S6),
    'WY_registered': wy(Tb[reg], Ts[reg], O6, O6 / S6),
}
print(
    'BK',
    {
        k: v
        for k, v in res['BK'].items()
        if k in ('registered_check', 'all_dense', 'WY_dense', 'WY_registered', 'obs_diag_percentile_in_dense')
    },
    flush=True,
)
res['BK']['matched'] = matched(Dg, dobs, bk_stats)
print(
    'BK matched',
    {
        k: {kk: vv for kk, vv in v.items() if kk in ('p_raw', 'p_stud', 'FPR_nw', 'n', 'ESS', 'feasible')}
        for k, v in res['BK']['matched'].items()
        if k in ('nearest20', 'nearest10', 'entropy_balance')
    },
    flush=True,
)
json.dump(res, open(f'{OUT}/plan17_dense.json', 'w'), indent=1, default=float)
# =========================================================== BHM
sys.path.insert(0, f'{LIB}')
from bhm_common import *

W, Y0 = 51, 1960
obsd = D[(D.year >= Y0) & (D.year < Y0 + W)].dropna(subset=['UDel_temp_popweight'])
stat = {}
for c, g in obsd.groupby('iso'):
    t = g.year.values.astype(float)
    x = g.UDel_temp_popweight.values
    r = x - np.polyval(np.polyfit(t, x, 1), t) if len(x) > 2 else x - x.mean()
    stat[c] = (x.mean(), r.std(ddof=1))
rowiso = D.iso.values
rowyr = D.year.values
inwin = (rowyr >= Y0) & (rowyr < Y0 + W)
colk = {c: k for k, c in enumerate(ISOS)}
fill_rows = np.where(inwin & np.isin(rowiso, [c for c in stat if c in colk]))[0]
fill_k = np.array([colk[c] for c in rowiso[fill_rows]])
fill_t = rowyr[fill_rows] - Y0
mu = np.array([stat[c][0] if c in stat else np.nan for c in ISOS])
sdv = np.array([stat[c][1] if c in stat else np.nan for c in ISOS])
om = D[(D.year >= 1960) & (D.year <= 2010)].pivot(index='year', columns='iso', values='UDel_temp_popweight')
om = om[[c for c in ISOS if c in om]].dropna(axis=1)
cols = [ISOS.index(c) for c in om.columns]


def comove(M):
    t = np.arange(M.shape[0])
    V = np.vander(t, 2)
    A = M - V @ np.linalg.lstsq(V, M, rcond=None)[0]
    A = A / A.std(0, ddof=1)
    common = A.mean(1).var() / A.var(0).mean()
    Rr = A - A.mean(1, keepdims=True)
    Cc = np.corrcoef(Rr.T)
    iu = np.triu_indices_from(Cc, 1)
    ar1m = float(np.mean([ar(A[:, j]) for j in range(A.shape[1])]))
    return [float(common), float(np.mean(Cc[iu] ** 2)), ar1m]


gate = json.load(open(f'{OUT}/pi_bk.json'))['gate']
passm = sorted(m for m, v in gate.items() if isinstance(v, dict) and v['pass'])
s0 = Spec(0)
R0 = s0.R_joint()
t0 = D.UDel_temp_popweight.values
b, V, X, e = s0.fit(t0)
F_obs = s0.Ftest(b, V, R0)[0]
F, Pv, Dg, offs = [], [], [], []
tt = np.arange(W)
for m in passm:
    fn = f'{DERIVED}/bhm_country_tas/btas_{m}.npz'
    if not os.path.exists(fn):
        continue
    T = np.load(fn)['T'][50:].astype(float)
    if not np.isfinite(T).all():
        continue
    for o in range(6):
        for i in range(o * 9, T.shape[0] - W + 1, W):
            S = T[i : i + W].copy()
            S -= np.vander(tt, 2) @ np.linalg.lstsq(np.vander(tt, 2), S, rcond=None)[0]
            Ssc = S / S.std(0, ddof=1) * sdv + mu
            full = np.full(len(D), np.nan)
            full[fill_rows] = Ssc[fill_t, fill_k]
            bb, VV, _, _ = s0.fit(full)
            f_, p_ = s0.Ftest(bb, VV, R0)
            F.append(f_)
            Pv.append(p_)
            Dg.append(comove(S[:, cols]))
            offs.append(o)
F, Pv, Dg, offs = np.array(F), np.array(Pv), np.array(Dg), np.array(offs)
n = len(F)
print('BHM dense windows', n, 'main analysis', int((offs == 0).sum()), flush=True)
dobs = np.array(comove(om.values))


def bhm_stats(mask=None, weights=None):
    if mask is not None:
        return {'p_S2': pval(F[mask], F_obs), 'FPR_S2': rate(Pv[mask] < 0.05)}
    return {'p_S2': pval(F, F_obs, weights), 'FPR_S2': rate(Pv < 0.05, weights)}


reg = offs == 0
res['BHM'] = {
    'diag_names': ['common_share', 'mean_r2_after_yearFE', 'mean_ar1'],
    'n_dense': n,
    'registered_check': {'p_S2': pval(F[reg], F_obs), 'n': int(reg.sum()), 'FPR_S2': rate(Pv[reg] < 0.05)},
    'obs_diag_percentile_in_dense': [float(np.mean(Dg[:, j] <= dobs[j])) for j in range(3)],
    'all_dense': bhm_stats(mask=np.ones(n, bool)),
    'resolution': resolution({'S2': F}, {'S2': F_obs}, offs),
}
print(
    'BHM',
    {k: v for k, v in res['BHM'].items() if k in ('registered_check', 'all_dense', 'obs_diag_percentile_in_dense')},
    flush=True,
)
res['BHM']['matched'] = matched(Dg, dobs, bhm_stats)
print(
    'BHM matched',
    {
        k: {kk: vv for kk, vv in v.items() if kk in ('p_S2', 'FPR_S2', 'n', 'ESS', 'feasible')}
        for k, v in res['BHM']['matched'].items()
        if k in ('nearest20', 'nearest10', 'entropy_balance')
    },
    flush=True,
)


# =========================================================== §3 (d), (e): Holm
def holm(ps):
    ks = list(ps)
    order = sorted(ks, key=lambda k: ps[k])
    out = {}
    run = 0
    for i, k in enumerate(order):
        run = max(run, min(1.0, (len(ks) - i) * ps[k]))
        out[k] = run
    return out


b12 = json.load(open(f'{OUT}/plan12_bhm.json'))['p_phys']
yh = json.load(open(f'{OUT}/pi_yh.json'))['mapped']['L']['p_phys']
kr_wy = json.load(open(f'{OUT}/plan14_kr.json'))['WY']['p_adj']
kr_raw = json.load(open(f'{OUT}/pi_kr.json'))['mapped']['L']['p_phys']
bk_raw = json.load(open(f'{OUT}/pi_bk.json'))['scaled']['p_phys_h6']
rc = res['CM']['resolution']['raw']
res['holm'] = {
    'registered_six': holm(
        {
            'CM': json.load(open(f'{OUT}/plan14_cmbk.json'))['CM']['WY']['p_adj'],
            'BK': json.load(open(f'{OUT}/plan14_cmbk.json'))['BK']['WY']['p_adj'],
            'BHM_S2': b12['S2'],
            'KR': kr_wy,
            'BHM_S1': b12['S1'],
            'YH': yh,
        }
    ),
    'dense_substituted_six': holm(
        {
            'CM': res['CM']['WY_dense'][0],
            'BK': res['BK']['WY_dense'][0],
            'BHM_S2': res['BHM']['resolution']['S2']['dense_p'],
            'KR': kr_wy,
            'BHM_S1': b12['S1'],
            'YH': yh,
        }
    ),
    'raw_only_registered': holm(
        {'CM': rc['registered_p'], 'BK': bk_raw, 'BHM_S2': b12['S2'], 'KR': kr_raw, 'BHM_S1': b12['S1'], 'YH': yh}
    ),
    'raw_only_one_more_exceedance': holm(
        {
            'CM': rc['p_if_one_more_exceedance_registered'],
            'BK': bk_raw,
            'BHM_S2': b12['S2'],
            'KR': kr_raw,
            'BHM_S1': b12['S1'],
            'YH': yh,
        }
    ),
    'raw_only_dense': holm(
        {
            'CM': rc['dense_p'],
            'BK': res['BK']['resolution']['raw']['dense_p'],
            'BHM_S2': res['BHM']['resolution']['S2']['dense_p'],
            'KR': kr_raw,
            'BHM_S1': b12['S1'],
            'YH': yh,
        }
    ),
}
print('holm', res['holm'], flush=True)
json.dump(res, open(f'{OUT}/plan17_dense.json', 'w'), indent=1, default=float)
print('done', flush=True)
