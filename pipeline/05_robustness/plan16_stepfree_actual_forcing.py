"""§1 step-free random-position forced checks (permuted forced increments; rolled detrended
forcing; one offset per window shared across E and C; 20 seeds) for CM and BK; §2 BK actual-position forcing (1957-2019 multi-model
forced GMST added to historical internal residual windows and to piControl windows); §3 CM quantile-mapped placebo E.
Output results/plan16.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, os, numpy as np, pandas as pd
from scipy import stats

exec(open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read().split("res = {}")[0].split('"""', 2)[2])
_p15 = open(f'{ROOT}/pipeline/05_robustness/plan15_forced_validation_persistence.py').read()
exec(_p15[_p15.index('def load_hist') : _p15.index('def validate')])  # load_hist, forced
OUT = f'{RESULTS}'
HIST = f'{DERIVED}/cmip6_historical'
ACT = f'{DERIVED}/cmip6_hist_ssp245'
res = {}


def placed(f, L, kind, off):
    """forced window f (length L) placed at a random position without a level step."""
    if kind == 'incperm':
        d = np.diff(f)
        d = np.roll(d, off)
        g = np.r_[0.0, np.cumsum(d)]
        return g - g.mean()
    t = np.arange(L)
    fd = f - np.polyval(np.polyfit(t, f, 1), t)
    return np.roll(fd, off)


def check(stats_fn, mem, keys, yrs, starts, L, Fk, Traw, Tstud, seeds, B=1000):
    out = {}
    for kind in ('incperm', 'rolldetr'):
        per_seed = []
        for sd in seeds:
            r = rng(sd)
            rows = []
            for st in starts:
                i0 = int(np.where(yrs == st)[0][0])
                for name, (model, y, d) in mem.items():
                    ser, ok = {}, True
                    off = int(r.integers(1, L - 1))
                    for k in keys:
                        s = pd.Series(d[k], index=y).reindex(yrs).values
                        if not np.isfinite(s[i0 : i0 + L]).all():
                            ok = False
                            break
                        s = s - np.nanmean(s)
                        f = Fk[k][i0 : i0 + L]
                        ser[k] = (s - Fk[k])[i0 : i0 + L] + placed(f, L, kind, off)
                    if not ok:
                        continue
                    raw, stu = stats_fn(ser)
                    rows.append((st, model, pval(Traw, raw) <= 0.05, pval(Tstud, stu) <= 0.05))
            D_ = pd.DataFrame(rows, columns=['start', 'model', 'raw', 'stud'])
            um = D_.model.unique()
            o = {}
            for col in ('raw', 'stud'):
                ks = {key: (g_[col].sum(), len(g_)) for key, g_ in D_.groupby(['start', 'model'])}
                rr = rng(sd + 100)
                bs = []
                for _ in range(B):
                    ss = rr.choice(starts, len(starts))
                    mm = rr.choice(um, len(um))
                    num = den = 0
                    for s_ in ss:
                        for m_ in mm:
                            kv = ks.get((s_, m_))
                            if kv:
                                num += kv[0]
                                den += kv[1]
                    bs.append(num / den)
                o[col] = (
                    float(D_.groupby('start')[col].mean().mean()),
                    float(np.percentile(bs, 2.5)),
                    float(np.percentile(bs, 97.5)),
                )
            per_seed.append(o)
        agg = {}
        for col in ('raw', 'stud'):
            m_ = float(np.mean([o[col][0] for o in per_seed]))
            lo = float(np.mean([o[col][1] for o in per_seed]))
            hi = float(np.mean([o[col][2] for o in per_seed]))
            agg[col] = {
                'mean': m_,
                'joint_CI_avg': [lo, hi],
                'seed_range': [float(min(o[col][0] for o in per_seed)), float(max(o[col][0] for o in per_seed))],
                'reading': (
                    'consistent' if (m_ <= 0.075 and hi <= 0.15) else ('inconsistent' if lo > 0.05 else 'inconclusive')
                ),
            }
        out[kind] = agg
        print(kind, agg, flush=True)
    return out


# ================================================================ CM
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)


def sc(e, c):
    return e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd


Ws = [sc(e, c) for _, e, c in wins]
n = len(Ws)
tcrit = stats.t.ppf(0.975, G - 1)


def cr1(X, y, c):
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ (X.T @ y)
    u = y - X @ b
    a = X @ (XtXi @ c)
    s = np.bincount(gc, weights=a * u, minlength=G)
    return float(c @ b), float(np.sqrt(G / (G - 1) * (s @ s)))


Xs = [design(e, c) for e, c in Ws]
T0 = np.array([cr1(X, yd, cL)[0] for X in Xs])
TS = np.array([np.divide(*cr1(X, yd, cL)) for X in Xs])
X0 = design(E0, C0)
Lo, seo = cr1(X0, yd, cL)
memE = load_hist('enso', ('E', 'C'))
yrsE = np.arange(1871, 1951)
FE = {k: forced(memE, k, yrsE) for k in ('E', 'C')}


def cmstat(ser):
    e, c = sc(detr(ser['E']), detr(ser['C']))
    est, se = cr1(design(e, c), yd, cL)
    return est, est / se


res['CM_stepfree'] = check(
    cmstat, memE, ('E', 'C'), yrsE, list(range(1871, 1892)), 60, FE, T0, TS, list(range(160, 180))
)
json.dump(res, open(f'{OUT}/plan16.json', 'w'), indent=1, default=float)
# §3 quantile-mapped placebo E (and C)
sE, sC = np.sort(E0), np.sort(C0)


def qm(x, ref):
    return ref[np.argsort(np.argsort(x))]


q = {}
for tag, mapC in (('E_mapped', False), ('E_and_C_mapped', True)):
    R_ = [cr1(design(qm(e, sE), qm(c, sC) if mapC else c), yd, cL) for e, c in Ws]
    raw = np.array([r[0] for r in R_])
    stu = np.array([r[0] / r[1] for r in R_])
    q[tag] = {'p_raw': pval(raw, Lo), 'p_stud': pval(stu, Lo / seo), 'FPR_cr1': rate(np.abs(stu) > tcrit)}
res['CM_quantile_mapped'] = q
print('CM §3', q, flush=True)
json.dump(res, open(f'{OUT}/plan16.json', 'w'), indent=1, default=float)
# ================================================================ BK
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)
_p14 = open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read()
exec('def lpn(shock, ly, h=6):' + _p14.split('def lpn(shock, ly, h=6):')[1].split('modsb = np.array')[0])
sh = [s / s.std(ddof=1) * obs_sd for _, s in wins]
R6 = np.array([lpn(s, ly0) for s in sh])
T0b, TSb = R6[:, 0], R6[:, 0] / R6[:, 1]
memT = load_hist('gmst', ('T',))
yrsT = np.arange(1870, 1951)
FT = {'T': forced(memT, 'T', yrsT)}


def bkstat(ser):
    s = fe2(gmst_window(ser['T']))
    s = s / s.std(ddof=1) * obs_sd
    est, se = lpn(s, ly0)
    return est, est / se


res['BK_stepfree'] = check(bkstat, memT, ('T',), yrsT, list(range(1870, 1889)), 63, FT, T0b, TSb, list(range(160, 180)))
json.dump(res, open(f'{OUT}/plan16.json', 'w'), indent=1, default=float)
# §2 actual-position forcing
act = {}
for fn in sorted(glob.glob(f'{ACT}/gmst_*.npz')):
    z = np.load(fn)
    if len(z['years']) == 63 and z['years'][0] == 1957:
        act[os.path.basename(fn)[5:-4]] = z['T'] - z['T'].mean()
Fobs = np.mean(list(act.values()), axis=0)
A2 = {'n_models_forcing': len(act), 'Fobs_sd': float(Fobs.std()), 'Fobs_range': [float(Fobs.min()), float(Fobs.max())]}
rows = []
for st in range(1870, 1889):
    i0 = int(np.where(yrsT == st)[0][0])
    for name, (model, y, d) in memT.items():
        s = pd.Series(d['T'], index=y).reindex(yrsT).values
        if not np.isfinite(s[i0 : i0 + 63]).all():
            continue
        resid = (s - np.nanmean(s) - FT['T'])[i0 : i0 + 63]
        est, tst = bkstat({'T': resid + Fobs})
        rows.append((st, model, est, pval(T0b, est) <= 0.05, pval(TSb, tst) <= 0.05))
D_ = pd.DataFrame(rows, columns=['start', 'model', 'est', 'raw', 'stud'])
um = D_.model.unique()
r = rng(190)
for col in ('raw', 'stud'):
    ks = {key: (g_[col].sum(), len(g_)) for key, g_ in D_.groupby(['start', 'model'])}
    bs = []
    for _ in range(2000):
        ss = r.choice(range(1870, 1889), 19)
        mm = r.choice(um, len(um))
        num = den = 0
        for s_ in ss:
            for m_ in mm:
                kv = ks.get((s_, m_))
                if kv:
                    num += kv[0]
                    den += kv[1]
        bs.append(num / den)
    m_ = float(D_.groupby('start')[col].mean().mean())
    lo, hi = np.percentile(bs, [2.5, 97.5])
    A2[f'hist_resid_{col}'] = {
        'mean': m_,
        'joint_CI': [float(lo), float(hi)],
        'reading': (
            'calibrated' if (m_ <= 0.075 and hi <= 0.15) else ('anti-conservative' if lo > 0.05 else 'inconclusive')
        ),
    }
A2['hist_resid_mean_est'] = float(D_.est.mean())
A2['n_windows'] = int(len(D_))
bkgate = json.load(open(f'{OUT}/pi_bk.json'))['gate']
prow = []
for m in sorted(m for m, v in bkgate.items() if isinstance(v, dict) and v['pass']):
    x = np.load(f'{PICTRL}/gmst_{m}.npy')[50:]
    for i in range(0, len(x) - 62, 63):
        est, tst = bkstat({'T': x[i : i + 63] - x[i : i + 63].mean() + Fobs})
        prow.append((m, est, pval(T0b, est) <= 0.05, pval(TSb, tst) <= 0.05))
P_ = pd.DataFrame(prow, columns=['model', 'est', 'raw', 'stud'])
um = P_.model.unique()
for col in ('raw', 'stud'):
    bs = []
    for _ in range(2000):
        mm = r.choice(um, len(um))
        sub = pd.concat([P_[P_.model == m_] for m_ in mm])
        bs.append(sub[col].mean())
    m_ = float(P_[col].mean())
    lo, hi = np.percentile(bs, [2.5, 97.5])
    A2[f'picontrol_plus_Fobs_{col}'] = {
        'mean': m_,
        'model_CI': [float(lo), float(hi)],
        'reading': (
            'calibrated' if (m_ <= 0.075 and hi <= 0.15) else ('anti-conservative' if lo > 0.05 else 'inconclusive')
        ),
    }
A2['picontrol_plus_Fobs_mean_est'] = float(P_.est.mean())
A2['picontrol_plus_Fobs_n'] = int(len(P_))
res['BK_actual_position'] = A2
print('BK §2', A2, flush=True)
json.dump(res, open(f'{OUT}/plan16.json', 'w'), indent=1, default=float)
print('done')
