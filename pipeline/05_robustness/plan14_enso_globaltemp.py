"""CM and BK: §1 null-imposed FPR, §2 consistent-construction power, §3 CM persistence
(Berger-Boos, lag-0 free), §4 CMIP6 historical pseudo-observed windows, §5 null ladder (G1 iid, G2 AR/VAR(1), G3 circular block
bootstrap), §6 Westfall-Young min-p over {raw, studentized}, §7 equal-model-weight p, model bootstrap, per-model heterogeneity.
Output results/plan14_cmbk.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, os, numpy as np, pandas as pd
from scipy import stats

OUT = f'{RESULTS}'
HIST = f'{DERIVED}/cmip6_historical'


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


def rng(k):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, k])))


def wy(Traw, Tstud, oraw, ostud):
    """Westfall-Young single-step min-p over two statistics, leave-one-out p for each placebo window."""
    n = len(Traw)
    ar, as_ = np.abs(Traw), np.abs(Tstud)
    pr = np.array([(1 + np.sum(np.delete(ar, j) >= ar[j] - 1e-12)) / n for j in range(n)])
    ps = np.array([(1 + np.sum(np.delete(as_, j) >= as_[j] - 1e-12)) / n for j in range(n)])
    mo = min(pval(Traw, oraw), pval(Tstud, ostud))
    return float((1 + np.sum(np.minimum(pr, ps) <= mo + 1e-12)) / (n + 1)), float(mo)


def ew_p(T, to, models):
    models = np.asarray(models)
    w = np.array([1.0 / np.sum(models == m) for m in models])
    return float(np.sum(w * (np.abs(T) >= abs(to) - 1e-12)) / np.sum(w))


def mboot(T, to, models, k, B=4000):
    models = np.asarray(models)
    um = np.unique(models)
    idx = {m: np.where(models == m)[0] for m in um}
    r = rng(k)
    ps = []
    for _ in range(B):
        sel = np.concatenate([idx[m] for m in r.choice(um, len(um), replace=True)])
        ps.append(pval(T[sel], to))
    return [float(np.percentile(ps, 2.5)), float(np.median(ps)), float(np.percentile(ps, 97.5))]


def hetero(T, models, k, B=2000):
    models = np.asarray(models)
    a = np.abs(T)
    GE = a[None, :] >= a[:, None] - 1e-12

    def rej(lab):
        D = lab[:, None] != lab[None, :]
        p = (1 + (GE & D).sum(1)) / (1 + D.sum(1))
        return p <= 0.05

    def disp(lab, rj):
        um = np.unique(lab)
        return float(
            np.sum([(rj[lab == m].sum() - rj.mean() * np.sum(lab == m)) ** 2 / max(np.sum(lab == m), 1) for m in um])
        )

    r0 = rej(models)
    d0 = disp(models, r0)
    r = rng(k)
    ds = []
    for _ in range(B):
        lab = r.permutation(models)
        ds.append(disp(lab, rej(lab)))
    byr = {m: float(r0[models == m].mean()) for m in np.unique(models)}
    return {
        'pooled_rate': float(r0.mean()),
        'equal_model_weight_rate': float(np.mean(list(byr.values()))),
        'dispersion_p': float((1 + np.sum(np.array(ds) >= d0)) / (B + 1)),
        'by_model_min': min(byr.values()),
        'by_model_max': max(byr.values()),
    }


def ar1(x):
    return float(np.corrcoef(x[:-1], x[1:])[0, 1])


def detr(x):
    t = np.arange(len(x))
    return x - np.polyval(np.polyfit(t, x, 1), t)


def cbb(n, block, r):
    starts = r.integers(0, n, int(np.ceil(n / block)))
    return np.concatenate([(np.arange(s, s + block) % n) for s in starts])[:n]


res = {}
# ======================================================================== CM
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)


def sc(e, c):
    return e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd


mods = np.array([m for m, _, _ in wins])
Ws = [sc(e, c) for _, e, c in wins]
n = len(Ws)
X0 = design(E0, C0)
b0 = np.linalg.lstsq(X0, yd, rcond=None)[0]
Lo = float(cL @ b0)
pub = np.where([nm.startswith('e') for nm in names], b0, 0.0)
pub *= Lo / (pub @ cL)
gobs = X0 @ pub
tcrit = stats.t.ppf(0.975, G - 1)


def cr1(X, y, c):
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ (X.T @ y)
    u = y - X @ b
    a = X @ (XtXi @ c)
    s = np.bincount(gc, weights=a * u, minlength=G)
    return float(c @ b), float(np.sqrt(G / (G - 1) * (s @ s)))


Xs = [design(e, c) for e, c in Ws]
A = np.array([X @ np.linalg.solve(X.T @ X, cL) for X in Xs])
CM = {}
# §1 null-imposed FPR over m grid
CM['nullimposed_FPR'] = {}
for m in (0, 0.5, 1, 1.5, 2):
    y = yd - m * gobs
    CM['nullimposed_FPR'][str(m)] = rate([abs(np.divide(*cr1(X, y, cL))) > tcrit for X in Xs])
print('CM §1', {k: round(v['FPR'], 3) for k, v in CM['nullimposed_FPR'].items()}, flush=True)
# §2 power, consistent construction: all windows as truths, raw statistic
T0 = A @ yd
Ag = A @ gobs
V = np.array([X @ pub for X in Xs])  # V[j] = planted effect through window j
AV = A @ V.T  # AV[k, j] = estimate in window k of effect planted via j
pw = {}
for m in (0, 1, 2):
    rej = []
    for j in range(n):
        T = T0 - m * Ag + m * AV[:, j]
        rej.append((1 + np.sum(np.abs(np.delete(T, j)) >= abs(T[j]))) / n <= 0.05)
    r_ = np.mean(rej)
    pw[f'{m}x'] = {'power': float(r_), 'mc_se': float(np.sqrt(r_ * (1 - r_) / n)), 'n_truths': n}
CM['power_consistent'] = pw
print('CM §2', pw, flush=True)
# §3 persistence: lags 1-5 cumulative at Peru, lag-0 E coefficients imputed at s x observed; Berger-Boos
lagof = np.array([int(nm[-1]) for nm in names])
c15 = np.where(lagof >= 1, cL, 0.0)
i0 = [i for i, nm in enumerate(names) if nm in ('e0', 'et0')]
N0, seN0 = cr1(X0, yd, cN)
t0 = N0 / seN0
L15o, se15o = cr1(X0, yd, c15)
A15 = np.array([X @ np.linalg.solve(X.T @ X, c15) for X in Xs])
sgrid = np.round(np.arange(1 - 3.29 / abs(t0), 1 + 3.29 / abs(t0) + 1e-9, 0.05), 3)
praw, pstu = [], []
for s in sgrid:
    y = yd - s * (X0[:, i0] @ b0[i0])
    praw.append(pval(A15 @ y, L15o))
    TT = []
    for X in Xs:
        e_, se_ = cr1(X, y, c15)
        TT.append(e_ / se_)
    pstu.append(pval(TT, L15o / se15o))
CM['persistence'] = {
    'L15_obs': L15o,
    't15_obs': L15o / se15o,
    'lag0_t': t0,
    's_grid': [float(sgrid[0]), float(sgrid[-1])],
    'p_raw_at_s1': float(praw[int(np.argmin(np.abs(sgrid - 1)))]),
    'p_stud_at_s1': float(pstu[int(np.argmin(np.abs(sgrid - 1)))]),
    'BB_p_raw': float(min(1, max(praw) + 0.001)),
    'BB_p_stud': float(min(1, max(pstu) + 0.001)),
}
print('CM §3', CM['persistence'], flush=True)
# studentized placebo stats on y_obs (for §5-7)
TS = np.array([np.divide(*cr1(X, yd, cL)) for X in Xs])
to_s = Lo / cr1(X0, yd, cL)[1]
# §4 historical pseudo-observed windows
hist = []
for fn in sorted(glob.glob(f'{HIST}/enso_*.npz')):
    z = np.load(fn)
    yrs = z['years']
    sel = (yrs >= 1880) & (yrs <= 1939)
    if sel.sum() != 60:
        continue
    e, c = sc(detr(z['E'][sel]), detr(z['C'][sel]))
    X = design(e, c)
    est, se = cr1(X, yd, cL)
    hist.append(
        {
            'model': os.path.basename(fn)[5:-4].rsplit('_', 1)[0],
            'raw': est,
            'stud': est / se,
            'r1': ar1(e),
            'skew': float(stats.skew(e)),
        }
    )
hd = pd.DataFrame(hist)


def histsum(hd, Traw, Tstud, k):
    pr = np.array([pval(Traw, v) for v in hd.raw])
    ps = np.array([pval(Tstud, v) for v in hd.stud])
    hm = hd.model.values
    um = np.unique(hm)
    r = rng(k)
    bs = {'raw': [], 'stud': []}
    for _ in range(4000):
        sel = np.concatenate([np.where(hm == m)[0] for m in r.choice(um, len(um), replace=True)])
        bs['raw'].append(np.mean(pr[sel] <= 0.05))
        bs['stud'].append(np.mean(ps[sel] <= 0.05))
    out = {'n_windows': int(len(hd)), 'n_models': int(len(um))}
    for nm, p in (('raw', pr), ('stud', ps)):
        sh = float(np.mean(p <= 0.05))
        lo, hi = np.percentile(bs[nm], [2.5, 97.5])
        out[nm] = {
            'share_p_le05': sh,
            'model_boot_CI': [float(lo), float(hi)],
            'mean_p': float(p.mean()),
            'reading': (
                'consistent' if (sh <= 0.075 and hi <= 0.15) else ('inconsistent' if lo > 0.05 else 'inconclusive')
            ),
        }
    out['KS_raw'] = [float(v) for v in stats.ks_2samp(hd.raw, Traw)]
    out['KS_stud'] = [float(v) for v in stats.ks_2samp(hd.stud, Tstud)]
    return out


CM['historical'] = histsum(hd, T0, TS, 146) if len(hd) else None
if len(hd):
    CM['historical']['FPR_study'] = rate(np.abs(hd.stud.values) > tcrit)
    CM['historical']['median_skew'] = float(hd['skew'].median())
print('CM §4', CM['historical'], flush=True)
# §5 null ladder
r = rng(141)
EC = np.column_stack([E0, C0])
cov = np.cov(EC.T)
Y1 = EC[1:]
Y0_ = EC[:-1]
Phi = np.linalg.lstsq(np.column_stack([Y0_, np.ones(59)]), Y1, rcond=None)[0]
Ures = Y1 - np.column_stack([Y0_, np.ones(59)]) @ Phi
Su = np.cov(Ures.T)


def gen(kind):
    if kind == 'G1':
        x = r.multivariate_normal([0, 0], cov, 60)
    elif kind == 'G2':
        x = np.zeros((160, 2))
        u = r.multivariate_normal([0, 0], Su, 160)
        for t in range(1, 160):
            x[t] = Phi[:2].T @ x[t - 1] + u[t]
        x = x[100:]
    else:
        x = EC[cbb(60, 5, r)]
    return sc(detr(x[:, 0]), detr(x[:, 1]))


lad = {}
for kind in ('G1', 'G2', 'G3'):
    raw, stu = [], []
    for _ in range(1000):
        e, c = gen(kind)
        X = design(e, c)
        est, se = cr1(X, yd, cL)
        raw.append(est)
        stu.append(est / se)
    raw, stu = np.array(raw), np.array(stu)
    lad[kind] = {
        'FPR_study': rate(np.abs(stu) > tcrit),
        'p_obs_raw': pval(raw, Lo),
        'p_obs_stud': pval(stu, to_s),
        'sd_raw': float(raw.std(ddof=1)),
        'picontrol_vs_null': {
            'raw': rate([pval(raw, v) <= 0.05 for v in T0]),
            'stud': rate([pval(stu, v) <= 0.05 for v in TS]),
        },
        'historical_vs_null': (
            {'raw': rate([pval(raw, v) <= 0.05 for v in hd.raw]), 'stud': rate([pval(stu, v) <= 0.05 for v in hd.stud])}
            if len(hd)
            else None
        ),
    }
    print(
        'CM §5',
        kind,
        {
            k2: (
                v
                if not isinstance(v, dict)
                else {kk: (vv['FPR'] if isinstance(vv, dict) and 'FPR' in vv else vv) for kk, vv in v.items()}
            )
            for k2, v in lad[kind].items()
        },
        flush=True,
    )
lad['G4_picontrol'] = {
    'FPR_study': rate(np.abs(TS) > tcrit),
    'p_obs_raw': pval(T0, Lo),
    'p_obs_stud': pval(TS, to_s),
    'sd_raw': float(T0.std(ddof=1)),
}
CM['ladder'] = lad
# §6 Westfall-Young; §7 robustness
CM['WY'] = dict(zip(('p_adj', 'min_p_obs'), wy(T0, TS, Lo, to_s)))
CM['robust'] = {
    'ew_p_raw': ew_p(T0, Lo, mods),
    'ew_p_stud': ew_p(TS, to_s, mods),
    'mboot_p_raw': mboot(T0, Lo, mods, 144),
    'mboot_p_stud': mboot(TS, to_s, mods, 144),
    'hetero_raw': hetero(T0, mods, 145),
    'hetero_stud': hetero(TS, mods, 145),
}
print('CM §6-7', CM['WY'], CM['robust'], flush=True)
res['CM'] = CM
json.dump(res, open(f'{OUT}/plan14_cmbk.json', 'w'), indent=1, default=float)
# ======================================================================== BK
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)


def lpn(shock, ly, h=6):
    """numpy replica of pi_bk.lp for one horizon (verified against lp below)."""
    s = np.asarray(shock, float)
    L = np.asarray(ly, float)
    n_ = len(L)
    dy = np.r_[np.nan, np.diff(L)]
    sh_ = lambda v, k: np.r_[np.full(k, np.nan), v[: n_ - k]] if k > 0 else np.r_[v[-k:], np.full(-k, np.nan)]
    Y = sh_(L, -h) - sh_(L, 1)
    tr = (YRS - 1959).astype(float)
    X = np.column_stack([s, sh_(s, 1), sh_(s, 2), sh_(dy, 1), sh_(dy, 2), rec, sh_(rec, 1), sh_(rec, 2), tr])
    ok = np.isfinite(Y) & np.isfinite(X).all(1)
    Xv = np.column_stack([X[ok], np.ones(ok.sum())])
    yv = Y[ok]
    b = np.linalg.lstsq(Xv, yv, rcond=None)[0]
    e = yv - Xv @ b
    XtXi = np.linalg.pinv(Xv.T @ Xv)
    u = Xv * e[:, None]
    Sm = u.T @ u
    for j in range(1, 5):
        Gm = u[j:].T @ u[:-j]
        Sm += (1 - j / 5) * (Gm + Gm.T)
    V_ = XtXi @ Sm @ XtXi * len(yv) / (len(yv) - Xv.shape[1])
    return float(b[0]), float(np.sqrt(V_[0, 0]))


modsb = np.array([m for m, _ in wins])
sh = [s / s.std(ddof=1) * obs_sd for _, s in wins]
nb = len(sh)
for s in sh[:5]:
    assert np.allclose(lpn(s, ly0), lp(s, ly0, hs=(6,))[0], rtol=1e-8), 'lpn mismatch'
assert np.allclose(lpn(sh0, ly0), lp(sh0, ly0, hs=(6,))[0], rtol=1e-8)
O6, S6 = lpn(sh0, ly0)
to6 = O6 / S6
irf = pd.read_csv(f'{RAW}/bilal_kanzig/gshock_tsS.tab', sep='\t').blnrgdppc_world_pwt.values
conv = lambda s: np.array([sum(irf[min(t - tau, 10)] * s[tau] for tau in range(t + 1)) for t in range(60)])
gobs = conv(np.nan_to_num(sh0))
BK = {}
BK['nullimposed_FPR'] = {}
for m in (0, 0.5, 1, 1.5, 2):
    y = ly0 - m * gobs
    BK['nullimposed_FPR'][str(m)] = rate([abs(np.divide(*lpn(s, y))) > 1.96 for s in sh])
print('BK §1', {k: round(v['FPR'], 3) for k, v in BK['nullimposed_FPR'].items()}, flush=True)
R6 = np.array([lpn(s, ly0) for s in sh])
T0b, TSb = R6[:, 0], R6[:, 0] / R6[:, 1]
G_ = [conv(s) for s in sh]
pwb = {}
for tag, k in (('seed41', 41), ('seed140', 140)):
    idx = rng(k).choice(nb, 100, replace=False)
    pwb[tag] = {}
    for m in (0, 1, 2):
        rej = []
        for j in idx:
            y = ly0 - m * gobs + m * G_[j]
            T = np.array([lpn(s, y)[0] for s in sh])
            rej.append((1 + np.sum(np.abs(np.delete(T, j)) >= abs(T[j]))) / nb <= 0.05)
        r_ = float(np.mean(rej))
        pwb[tag][f'{m}x'] = {'power': r_, 'mc_se': float(np.sqrt(r_ * (1 - r_) / 100))}
        print('BK §2', tag, m, r_, flush=True)
BK['power_consistent'] = pwb
# §4 historical
hb = []
for fn in sorted(glob.glob(f'{HIST}/gmst_*.npz')):
    z = np.load(fn)
    yrs = z['years']
    sel = (yrs >= 1880) & (yrs <= 1942)
    if sel.sum() != 63:
        continue
    s = fe2(gmst_window(z['T'][sel]))
    s = s / s.std(ddof=1) * obs_sd
    est, se = lpn(s, ly0)
    hb.append({'model': os.path.basename(fn)[5:-4].rsplit('_', 1)[0], 'raw': est, 'stud': est / se, 'r1': ar1(s)})
hbd = pd.DataFrame(hb)
BK['historical'] = histsum(hbd, T0b, TSb, 147) if len(hbd) else None
if len(hbd):
    BK['historical']['FPR_study'] = rate(np.abs(hbd.stud.values) > 1.96)
    BK['historical']['median_r1'] = float(hbd.r1.median())
print('BK §4', BK['historical'], flush=True)
# §5 ladder
r = rng(142)
s0 = sh0[np.isfinite(sh0)]
phi = ar1(s0)


def genb(kind):
    if kind == 'G1':
        x = r.normal(0, 1, 60)
    elif kind == 'G2':
        x = np.zeros(160)
        u = r.normal(0, 1, 160)
        for t in range(1, 160):
            x[t] = phi * x[t - 1] + u[t]
        x = x[100:]
    else:
        x = np.r_[np.full(60 - len(s0), np.nan), s0[cbb(len(s0), 5, r)]] if len(s0) < 60 else s0[cbb(60, 5, r)]
    x = np.where(np.isfinite(x), x, np.nan)
    f = np.isfinite(x)
    x[f] = detr(x[f])
    return x / np.nanstd(x, ddof=1) * obs_sd


ladb = {}
for kind in ('G1', 'G2', 'G3'):
    R_ = np.array([lpn(genb(kind), ly0) for _ in range(1000)])
    raw, stu = R_[:, 0], R_[:, 0] / R_[:, 1]
    ladb[kind] = {
        'FPR_study': rate(np.abs(stu) > 1.96),
        'p_obs_raw': pval(raw, O6),
        'p_obs_stud': pval(stu, to6),
        'sd_raw': float(raw.std(ddof=1)),
        'picontrol_vs_null': {
            'raw': rate([pval(raw, v) <= 0.05 for v in T0b]),
            'stud': rate([pval(stu, v) <= 0.05 for v in TSb]),
        },
        'historical_vs_null': (
            {
                'raw': rate([pval(raw, v) <= 0.05 for v in hbd.raw]),
                'stud': rate([pval(stu, v) <= 0.05 for v in hbd.stud]),
            }
            if len(hbd)
            else None
        ),
    }
    print('BK §5', kind, ladb[kind]['FPR_study']['FPR'], ladb[kind]['p_obs_raw'], ladb[kind]['p_obs_stud'], flush=True)
ladb['G4_picontrol'] = {
    'FPR_study': rate(np.abs(TSb) > 1.96),
    'p_obs_raw': pval(T0b, O6),
    'p_obs_stud': pval(TSb, to6),
    'sd_raw': float(T0b.std(ddof=1)),
}
BK['ladder'] = ladb
BK['WY'] = dict(zip(('p_adj', 'min_p_obs'), wy(T0b, TSb, O6, to6)))
BK['robust'] = {
    'ew_p_raw': ew_p(T0b, O6, modsb),
    'ew_p_stud': ew_p(TSb, to6, modsb),
    'mboot_p_raw': mboot(T0b, O6, modsb, 144),
    'mboot_p_stud': mboot(TSb, to6, modsb, 144),
    'hetero_raw': hetero(T0b, modsb, 145),
    'hetero_stud': hetero(TSb, modsb, 145),
}
print('BK §6-7', BK['WY'], BK['robust'], flush=True)
res['BK'] = BK
json.dump(res, open(f'{OUT}/plan14_cmbk.json', 'w'), indent=1, default=float)
print('done')
