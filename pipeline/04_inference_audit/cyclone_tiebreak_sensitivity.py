"""Tie-break variants for the cyclone quantile mapping.
YH: random tie-break among placebo zeros -> FPR (iid, CR1) and p_phys for L, N.
Krichene: (a) random; (b) own-basin (synthetic year's exposure in the country's dominant observed basin) -> FPR (iid, CR1),
p_phys for L, N. Their meboot FPR is not rerun (cost); CR1 reported by its own name. Output results/pi_tiebreak.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, os, json, numpy as np, pandas as pd
from scipy import stats

res = {}


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


# ---------------- YH
sys.path.insert(0, f'{LIB}')
import yh_core as core

z = np.load(f'{DERIVED}/storm_placebo/placebo_YH.npz', allow_pickle=True)
d, states, W = core.load()
ds = core.sample_rows(d)
F = core.Fit(ds, ds.tdths_ttpop.values, core.controls(ds, 8))
perm = np.array([int(np.argmin(np.abs(W - z['observed_paper'][i][None, :].astype(float)).sum(1))) for i in range(36)])
EXP = np.zeros_like(z['exposure'], dtype=float)
EXP[:, perm, :] = z['exposure']
rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 51])))


def qmap_random(P):
    out = np.zeros_like(P)
    for s in range(P.shape[0]):
        key = np.lexsort((rng.random(P.shape[1]), P[s]))
        out[s, key] = np.sort(W[s])
    return out


cL, cN = core.omega_vec(172), core.omega_vec(0)
G = len(set(F.groups))


def yh_stats(Wp):
    Xr = F.resid_X(core.storm_X(ds, states, Wp))
    XtXi = np.linalg.inv(Xr.T @ Xr)
    b = XtXi @ (Xr.T @ F.y)
    e = F.y - Xr @ b
    s2 = e @ e / (F.n - F.pz - Xr.shape[1])
    o = {}
    for nm, c in (('L', cL), ('N', cN)):
        est = c @ b
        o[nm] = (
            est,
            abs(est) / np.sqrt(s2 * (c @ XtXi @ c)) > 1.96,
            abs(est) / np.sqrt(core.cluster_var(c, Xr, e, XtXi, F.groups)) > stats.t.ppf(0.975, G - 1),
        )
    return o


obs = {'L': 5.367226544703723, 'N': 0.03389550265890003}
R = [yh_stats(qmap_random(EXP[w])) for w in range(EXP.shape[0])]
n = len(R)
res['YH_random'] = {}
for nm in ('L', 'N'):
    est = np.array([r[nm][0] for r in R])
    ki = sum(r[nm][1] for r in R)
    kc = sum(r[nm][2] for r in R)
    res['YH_random'][nm] = {
        'FPR_iid': ki / n,
        'FPR_iid_CI': ci(ki, n),
        'FPR_cr1': kc / n,
        'p_phys': float((1 + np.sum(np.abs(est) >= abs(obs[nm]))) / (n + 1)),
    }
print('YH_random', res['YH_random'], flush=True)
# ---------------- Krichene
sys.path.insert(0, f'{LIB}')
os.chdir(f'{LIB}')
import kr_common as kc_

Fk = kc_.Panel(8)
P0 = Fk.P
zk = np.load(f'{DERIVED}/storm_placebo/placebo_Krichene.npz', allow_pickle=True)
cmap = [list(zk['countries']).index(c) for c in kc_.L_COUNTRIES]
EXK = zk['exposure'][:, cmap, :].transpose(0, 2, 1).astype(float)
EXB = zk['exposure_by_basin'][:, cmap, :, :].transpose(0, 2, 1, 3).astype(float)
own = np.argmax(EXB.sum(axis=(0, 1)), axis=1)  # dominant basin per country (from synthetic exposure)


def qmap_k(P, mode, w):
    out = np.zeros_like(P)
    for c in range(P.shape[1]):
        sec = (
            rng.random(P.shape[0]) if mode == 'random' else EXB[w, :, :, own[c]].sum(1) + 1e-9 * rng.random(P.shape[0])
        )
        key = np.lexsort((sec, P[:, c]))
        out[key, c] = np.sort(P0[:, c])
    return out


cLk = np.ones(9)
cNk = np.zeros(9)
cNk[0] = 1
df = Fk.df
gi = pd.Categorical(df.ISO).codes
Gk = gi.max() + 1
yres = Fk.resid(Fk.y[:, None])[:, 0]


def kr_stats(P):
    Xr = Fk.resid(Fk.X(P))
    XtXi = np.linalg.inv(Xr.T @ Xr)
    b = XtXi @ (Xr.T @ yres)
    e = yres - Xr @ b
    s2 = e @ e / (Fk.n - Fk.Q.shape[1] - Xr.shape[1])
    o = {}
    for nm, c in (('L', cLk), ('N', cNk)):
        a = Xr @ (XtXi @ c)
        est = c @ b
        sc = np.bincount(gi, weights=a * e, minlength=Gk)
        o[nm] = (
            est,
            abs(est) / np.sqrt(s2 * (c @ XtXi @ c)) > 1.96,
            abs(est) / np.sqrt(Gk / (Gk - 1) * (sc @ sc)) > stats.t.ppf(0.975, Gk - 1),
        )
    return o


obsk = {'L': -0.023729178468245127, 'N': -0.002031828758270329}
for mode in ('random', 'ownbasin'):
    R = [kr_stats(qmap_k(EXK[w], mode, w)) for w in range(EXK.shape[0])]
    n = len(R)
    key = f'KR_{mode}'
    res[key] = {}
    for nm in ('L', 'N'):
        est = np.array([r[nm][0] for r in R])
        ki = sum(r[nm][1] for r in R)
        kc = sum(r[nm][2] for r in R)
        res[key][nm] = {
            'FPR_iid': ki / n,
            'FPR_cr1': kc / n,
            'FPR_cr1_CI': ci(kc, n),
            'p_phys': float((1 + np.sum(np.abs(est) >= abs(obsk[nm]))) / (n + 1)),
        }
    print(key, res[key], flush=True)
json.dump(res, open(f'{RESULTS}/pi_tiebreak.json', 'w'), indent=1, default=float)
