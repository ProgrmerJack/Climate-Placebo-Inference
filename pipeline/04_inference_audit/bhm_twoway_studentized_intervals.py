"""Corrections and sensitivity analyses (post hoc):
(1) two-way clustered FPR for BHM S1/S2 with the cgmreg.ado convention (each component scaled by Gk/(Gk-1)*(N-1)/(N-K)),
    plus the variant without the small-sample factor (N-1)/(N-K) for comparison.
(2) studentized test inversion (statistic = estimate / own-window SE) for CM (CR1 country), BK (NW lag 4) and BHM S3 (CR1 country),
    reported alongside the raw-estimate inversion (primary).
Output results/plan12_fix.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, os, sys, numpy as np, pandas as pd
from scipy import stats

OUT = f'{RESULTS}'
GRID = np.round(np.arange(-3, 6.0001, 0.05), 2)


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


def setinfo(p):
    acc = GRID[p > 0.05]
    return {
        'lo': float(acc.min()) if len(acc) else None,
        'hi': float(acc.max()) if len(acc) else None,
        'p_at_0': float(p[np.argmin(np.abs(GRID))]),
        'connected': bool(len(acc) == 0 or len(acc) == round((acc.max() - acc.min()) / 0.05) + 1),
    }


res = {}
# ======================= BHM
src = open(f'{ROOT}/pipeline/04_inference_audit/burke_hsiang_miguel_placebo.py').read().split("res = {'n_windows'")[0]
exec(src)


def twoway(s, X, e, R, b, ssf):
    XtXi = np.linalg.inv(X.T @ X)
    sc = X * e[:, None]
    q = R.shape[0]
    yc = pd.Categorical(s.year).codes
    Ty = yc.max() + 1
    Sc = np.zeros((s.G, X.shape[1]))
    np.add.at(Sc, s.gc, sc)
    St = np.zeros((Ty, X.shape[1]))
    np.add.at(St, yc, sc)
    cid = pd.Categorical(pd.Series(s.iso).astype(str) + '_' + pd.Series(s.year).astype(str)).codes
    Gi = cid.max() + 1
    Si = np.zeros((Gi, X.shape[1]))
    np.add.at(Si, cid, sc)
    k = (s.N - 1) / (s.N - s.K) if ssf else 1.0
    V = (
        XtXi
        @ (
            s.G / (s.G - 1) * k * Sc.T @ Sc
            + Ty / (Ty - 1) * k * St.T @ St
            - (Gi / (Gi - 1) * k if ssf else 1.0) * Si.T @ Si
        )
        @ XtXi
    )
    r = R @ b
    F = r @ np.linalg.solve(R @ V @ R.T, r) / q
    return stats.f.sf(F, q, min(s.G, Ty) - 1) < 0.05


s0, s5 = Spec(0), Spec(5)
rej = {k: [] for k in ('S1_cgm', 'S1_reg', 'S2_cgm', 'S2_reg')}
for w in wins:
    for s, lab in ((s5, 'S1'), (s0, 'S2')):
        b, V, X, e = s.fit(w)
        rej[f'{lab}_cgm'].append(twoway(s, X, e, s.R_joint(), b, True))
        rej[f'{lab}_reg'].append(twoway(s, X, e, s.R_joint(), b, False))
res['BHM_twoway'] = {
    k: {'FPR': float(np.mean(v)), 'CI': ci(int(np.sum(v)), len(v)), 'n': len(v)} for k, v in rej.items()
}
print(res['BHM_twoway'], flush=True)
# studentized inversion, BHM S3: est_j(m) = a_j.(yr - m g); score sums linear in m
c25 = s5.c_cum(25.0)
t0 = D.UDel_temp_popweight.values
bo, Vo, Xo, eo = s5.fit(t0)
go = Xo @ bo
yr = s5.yr


def stud_lin(Xs, gcodes, G, fac, yv, gv, c, Xobs):
    """returns arrays of (est_y, est_g, s_y, s_g) per window, s_* = cluster score-sum vectors of the c-combination influence."""
    out = []
    for X in Xs:
        XtXi = np.linalg.inv(X.T @ X)
        a = X @ (XtXi @ c)
        ey = yv - X @ (XtXi @ (X.T @ yv))
        eg = gv - X @ (XtXi @ (X.T @ gv))
        out.append(
            (
                a @ yv,
                a @ gv,
                np.bincount(gcodes, weights=a * ey, minlength=G),
                np.bincount(gcodes, weights=a * eg, minlength=G),
            )
        )
    return out


def pcurve(W, Wobs, fac):
    p = []
    for m in GRID:

        def t(w):
            est = w[0] - m * w[1]
            s_ = w[2] - m * w[3]
            return est / np.sqrt(fac * (s_ @ s_))

        to = t(Wobs)
        T = np.array([t(w) for w in W])
        p.append((1 + np.sum(np.abs(T) >= abs(to) - 1e-12)) / (len(T) + 1))
    return np.array(p)


Xs5 = [s5.X(w) for w in wins]
Wb = stud_lin(Xs5, s5.gc, s5.G, s5.fac, yr, go, c25, None)
Wbo = stud_lin([Xo], s5.gc, s5.G, s5.fac, yr, go, c25, None)[0]
pb = pcurve(Wb, Wbo, s5.fac)
tS3 = Wbo[0] / np.sqrt(s5.fac * Wbo[2] @ Wbo[2])
res['C_stud_BHM_S3'] = {'calibrated': setinfo(pb), 'published': [1 - 1.96 / abs(tS3), 1 + 1.96 / abs(tS3)]}
cs = res['C_stud_BHM_S3']['calibrated']
res['C_stud_BHM_S3']['width_ratio'] = (cs['hi'] - cs['lo']) / (2 * 1.96 / abs(tS3)) if cs['lo'] is not None else None
print('BHM stud', res['C_stud_BHM_S3'], flush=True)
del Xs5
# ======================= CM
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)
Ws = [(m_, e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd) for m_, e, c in wins]
X0 = design(E0, C0)
b0 = np.linalg.lstsq(X0, yd, rcond=None)[0]
Lo = float(cL @ b0)
pub = np.where([nm.startswith('e') for nm in names], b0, 0.0)
pub *= Lo / (pub @ cL)
gvec = X0 @ pub
facCM = G / (G - 1)
Wc = stud_lin((design(e, c) for _, e, c in Ws), gc, G, facCM, yd, gvec, cL, None)
Wco = stud_lin([X0], gc, G, facCM, yd, gvec, cL, None)[0]
pc = pcurve(Wc, Wco, facCM)
tcr1 = Wco[0] / np.sqrt(facCM * Wco[2] @ Wco[2])
res['C_stud_CM'] = {
    'calibrated': setinfo(pc),
    't_obs_cr1': float(tcr1),
    'published_boot': [1 - 1.96 / 6.940922808553571, 1 + 1.96 / 6.940922808553571],
}
cs = res['C_stud_CM']['calibrated']
res['C_stud_CM']['width_ratio_vs_boot'] = (cs['hi'] - cs['lo']) / (2 * 1.96 / 6.940922808553571)
print('CM stud', res['C_stud_CM'], flush=True)
# ======================= BK (full recompute with NW t)
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)
sh = [s / s.std(ddof=1) * obs_sd for _, s in wins]
irf = pd.read_csv(f'{RAW}/bilal_kanzig/gshock_tsS.tab', sep='\t').blnrgdppc_world_pwt.values
s0_ = np.nan_to_num(sh0)
gobs = np.array([sum(irf[min(t - tau, 10)] * s0_[tau] for tau in range(t + 1)) for t in range(60)])
pk = []
for m in GRID:
    ym = ly0 - m * gobs
    o = lp(sh0, ym, hs=(6,))[0]
    to = o[0] / o[1]
    T = np.array([(lambda r: r[0] / r[1])(lp(s, ym, hs=(6,))[0]) for s in sh])
    pk.append((1 + np.sum(np.abs(T) >= abs(to))) / (len(T) + 1))
pk = np.array(pk)
O6 = lp(sh0, ly0, hs=(6,))[0]
res['C_stud_BK'] = {
    'calibrated': setinfo(pk),
    'published_in_irf_units': sorted([float((O6[0] - 1.96 * O6[1]) / irf[6]), float((O6[0] + 1.96 * O6[1]) / irf[6])]),
}
cs = res['C_stud_BK']['calibrated']
res['C_stud_BK']['width_ratio'] = (
    (cs['hi'] - cs['lo']) / (2 * 1.96 * O6[1] / abs(irf[6])) if cs['lo'] is not None else None
)
print('BK stud', res['C_stud_BK'], flush=True)
json.dump(res, open(f'{OUT}/plan12_fix.json', 'w'), indent=1, default=float)
