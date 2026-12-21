"""CM and BK: §1 forced-simulation validation over all window starts, forced/internal
decomposition (internal-only; forced at random positions), leave-own-model-out nulls, joint model x start resampling; §2 CM persistence
Berger-Boos with a physics-calibrated 2-D nuisance region (and C-effects-imputed sensitivity); §3 studentized power (CM, BK).
Output results/plan15_cmbk.json."""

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
HIST = f'{DERIVED}/cmip6_historical'
OUT = f'{RESULTS}'
res = {}


def load_hist(prefix, keys):
    mem = {}
    for fn in sorted(glob.glob(f'{HIST}/{prefix}_*.npz')):
        z = np.load(fn)
        model = os.path.basename(fn)[len(prefix) + 1 : -4].rsplit('_', 1)[0]
        mem[os.path.basename(fn)[:-4]] = (model, z['years'], {k: z[k].astype(float) for k in keys})
    return mem


def forced(mem, k, yrs):
    bym = {}
    for model, y, d in mem.values():
        s = pd.Series(d[k], index=y).reindex(yrs)
        s = s - s.mean()
        bym.setdefault(model, []).append(s.values)
    return np.nanmean([np.nanmean(v, axis=0) for v in bym.values()], axis=0)


def validate(stats_fn, mem, keys, yrs, starts, L, Fk, Traw, Tstud, pcmods, k_rand):
    """stats_fn(dict of window series) -> (raw, stud). Returns per-variant per-start shares and leave-own-model-out shares."""
    r = rng(k_rand)
    out = {}
    for var in ('original', 'internal', 'randpos'):
        rows = []
        for st in starts:
            i0 = int(np.where(yrs == st)[0][0])
            for name, (model, y, d) in mem.items():
                ser = {}
                ok = True
                for k in keys:
                    s = pd.Series(d[k], index=y).reindex(yrs).values
                    if not np.isfinite(s[i0 : i0 + L]).all():
                        ok = False
                        break
                    s = s - np.nanmean(s)
                    f = Fk[k]
                    if var == 'original':
                        w = s[i0 : i0 + L]
                    elif var == 'internal':
                        w = (s - f)[i0 : i0 + L]
                    else:
                        w = (s - f)[i0 : i0 + L] + np.roll(f[i0 : i0 + L], int(r.integers(1, L)))
                    ser[k] = w
                if not ok:
                    continue
                raw, stu = stats_fn(ser)
                oth = pcmods != model
                rows.append(
                    {
                        'start': st,
                        'model': model,
                        'p_raw': pval(Traw, raw),
                        'p_stud': pval(Tstud, stu),
                        'p_raw_lomo': pval(Traw[oth], raw),
                        'p_stud_lomo': pval(Tstud[oth], stu),
                    }
                )
        D_ = pd.DataFrame(rows)
        o = {'n_windows_per_start': int(D_.groupby('start').size().median()), 'n_models': int(D_.model.nunique())}
        um = D_.model.unique()
        idxs = {}
        for col in ('p_raw', 'p_stud', 'p_raw_lomo', 'p_stud_lomo'):
            by = D_.groupby('start')[col].apply(lambda v: float(np.mean(v <= 0.05)))
            cell = {(s_, m_): (g_[col].values <= 0.05) for (s_, m_), g_ in D_.groupby(['start', 'model'])}
            ksum = {key: (v.sum(), len(v)) for key, v in cell.items()}
            rr = rng(k_rand + 7)
            bs = []
            for _ in range(4000):
                ss = rr.choice(starts, len(starts))
                mm = rr.choice(um, len(um))
                num = den = 0
                for s_ in ss:
                    for m_ in mm:
                        kv = ksum.get((s_, m_))
                        if kv:
                            num += kv[0]
                            den += kv[1]
                bs.append(num / den)
            m_ = float(by.mean())
            lo, hi = np.percentile(bs, [2.5, 97.5])
            o[col] = {
                'by_start': {int(k): float(v) for k, v in by.items()},
                'min': float(by.min()),
                'max': float(by.max()),
                'mean': m_,
                'joint_CI': [float(lo), float(hi)],
                'reading': (
                    'consistent' if (m_ <= 0.075 and hi <= 0.15) else ('inconsistent' if lo > 0.05 else 'inconclusive')
                ),
            }
        out[var] = o
        print(
            var,
            {
                c: (
                    round(o[c]['mean'], 3),
                    [round(x, 3) for x in o[c]['joint_CI']],
                    o[c]['reading'],
                    round(o[c]['min'], 3),
                    round(o[c]['max'], 3),
                )
                for c in ('p_raw', 'p_stud', 'p_raw_lomo', 'p_stud_lomo')
            },
            flush=True,
        )
    return out


# =================================================================== CM
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)


def sc(e, c):
    return e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd


mods = np.array([m for m, _, _ in wins])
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
A = np.array([X @ np.linalg.solve(X.T @ X, cL) for X in Xs])
X0 = design(E0, C0)
b0 = np.linalg.lstsq(X0, yd, rcond=None)[0]
Lo = float(cL @ b0)
pub = np.where([nm.startswith('e') for nm in names], b0, 0.0)
pub *= Lo / (pub @ cL)
gobs = X0 @ pub
T0 = A @ yd
TS = np.array([np.divide(*cr1(X, yd, cL)) for X in Xs])
to_s = Lo / cr1(X0, yd, cL)[1]
CM = {}
memE = load_hist('enso', ('E', 'C'))
yrsE = np.arange(1871, 1951)
FE = {k: forced(memE, k, yrsE) for k in ('E', 'C')}
CM['forced_sd'] = {'E': float(np.nanstd(FE['E'])), 'C': float(np.nanstd(FE['C']))}


def cmstat(ser):
    e, c = sc(detr(ser['E']), detr(ser['C']))
    est, se = cr1(design(e, c), yd, cL)
    return est, est / se


CM['validation'] = validate(cmstat, memE, ('E', 'C'), yrsE, list(range(1871, 1892)), 60, FE, T0, TS, mods, 150)
res['CM'] = CM
json.dump(res, open(f'{OUT}/plan15_cmbk.json', 'w'), indent=1, default=float)
# §2 persistence, physics-calibrated 2-D nuisance region
lagof = np.array([int(nm[-1]) for nm in names])
c15 = np.where(lagof >= 1, cL, 0.0)
i0 = [i for i, nm in enumerate(names) if nm in ('e0', 'et0')]
ic = [i for i, nm in enumerate(names) if nm.startswith('c')]
Bpl = np.array([np.linalg.solve(X.T @ X, X.T @ yd)[i0] for X in Xs])
Spl = np.cov(Bpl.T)
bh0 = b0[i0]
Lch = np.linalg.cholesky(Spl)
rad = np.sqrt(stats.chi2.ppf(0.999, 2))
g = np.linspace(-rad, rad, 21)
pts = [bh0 + Lch @ np.array([u, v]) for u in g for v in g if u * u + v * v <= rad * rad]
L15o, se15o = cr1(X0, yd, c15)
A15 = np.array([X @ np.linalg.solve(X.T @ X, c15) for X in Xs])


def bb(ybase):
    pr, ps = [], []
    for beta in pts:
        y = ybase - X0[:, i0] @ beta
        pr.append(pval(A15 @ y, L15o))
        ps.append(pval([np.divide(*cr1(X, y, c15)) for X in Xs], L15o / se15o))
    return {
        'n_points': len(pts),
        'BB_p_raw': float(min(1, max(pr) + 0.001)),
        'BB_p_stud': float(min(1, max(ps) + 0.001)),
        'argmax_raw': [float(x) for x in pts[int(np.argmax(pr))]],
        'argmax_stud': [float(x) for x in pts[int(np.argmax(ps))]],
    }


CM['persistence_physics_region'] = {
    'beta_hat_lag0': bh0.tolist(),
    'physics_sd_lag0': np.sqrt(np.diag(Spl)).tolist(),
    **bb(yd),
}
CM['persistence_physics_region_Cimputed'] = bb(yd - X0[:, ic] @ b0[ic])
print('CM §2', CM['persistence_physics_region'], CM['persistence_physics_region_Cimputed'], flush=True)
# §3 studentized power, consistent construction
V = [X @ pub for X in Xs]
pw = {}
for m in (1, 2):
    rej = []
    for j in range(n):
        y = yd - m * gobs + m * V[j]
        T = np.array([np.divide(*cr1(X, y, cL)) for X in Xs])
        rej.append((1 + np.sum(np.abs(np.delete(T, j)) >= abs(T[j]))) / n <= 0.05)
    r_ = float(np.mean(rej))
    pw[f'{m}x'] = {'power': r_, 'mc_se': float(np.sqrt(r_ * (1 - r_) / n))}
    print('CM §3', m, r_, flush=True)
CM['power_stud_consistent'] = pw
res['CM'] = CM
json.dump(res, open(f'{OUT}/plan15_cmbk.json', 'w'), indent=1, default=float)
# =================================================================== BK
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)
_p14 = open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read()
exec('def lpn(shock, ly, h=6):' + _p14.split('def lpn(shock, ly, h=6):')[1].split('modsb = np.array')[0])
modsb = np.array([m for m, _ in wins])
sh = [s / s.std(ddof=1) * obs_sd for _, s in wins]
nb = len(sh)
assert np.allclose(lpn(sh0, ly0), lp(sh0, ly0, hs=(6,))[0], rtol=1e-8)
R6 = np.array([lpn(s, ly0) for s in sh])
T0b, TSb = R6[:, 0], R6[:, 0] / R6[:, 1]
BK = {}
memT = load_hist('gmst', ('T',))
yrsT = np.arange(1870, 1951)
FT = {'T': forced(memT, 'T', yrsT)}
BK['forced_sd'] = float(np.nanstd(FT['T']))


def bkstat(ser):
    s = fe2(gmst_window(ser['T']))
    s = s / s.std(ddof=1) * obs_sd
    est, se = lpn(s, ly0)
    return est, est / se


BK['validation'] = validate(bkstat, memT, ('T',), yrsT, list(range(1870, 1889)), 63, FT, T0b, TSb, modsb, 152)
res['BK'] = BK
json.dump(res, open(f'{OUT}/plan15_cmbk.json', 'w'), indent=1, default=float)
irf = pd.read_csv(f'{RAW}/bilal_kanzig/gshock_tsS.tab', sep='\t').blnrgdppc_world_pwt.values
conv = lambda s: np.array([sum(irf[min(t - tau, 10)] * s[tau] for tau in range(t + 1)) for t in range(60)])
gob = conv(np.nan_to_num(sh0))
Gw = [conv(s) for s in sh]
pwb = {}
for tag, k in (('seed41', 41), ('seed140', 140)):
    idx = rng(k).choice(nb, 100, replace=False)
    pwb[tag] = {}
    for m in (1, 2):
        rej = []
        for j in idx:
            y = ly0 - m * gob + m * Gw[j]
            R_ = np.array([lpn(s, y) for s in sh])
            T = R_[:, 0] / R_[:, 1]
            rej.append((1 + np.sum(np.abs(np.delete(T, j)) >= abs(T[j]))) / nb <= 0.05)
        r_ = float(np.mean(rej))
        pwb[tag][f'{m}x'] = {'power': r_, 'mc_se': float(np.sqrt(r_ * (1 - r_) / 100))}
        print('BK §3', tag, m, r_, flush=True)
BK['power_stud_consistent'] = pwb
res['BK'] = BK
json.dump(res, open(f'{OUT}/plan15_cmbk.json', 'w'), indent=1, default=float)
print('done')
