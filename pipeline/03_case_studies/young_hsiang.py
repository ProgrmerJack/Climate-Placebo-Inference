"""Case YH: synthetic-TC (STORM + Holland engine) placebo storm histories, per-state quantile
mapping onto observed maxs (primary) / unscaled (sensitivity). Ties among placebo zeros broken by the synthetic month's
US-wide maximum exposure (so mapped-in low winds fall in months with storm activity nearby), then by a seeded random key.
Quantities: FPR of iid OLS (published) and remedies (CR1 state, Driscoll-Kraay, wild cluster restricted bootstrap by state),
p_phys for L = Omega172 and N = beta0, power / Type-M (leave-one-window-out). Output results/pi_yh.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, json, numpy as np, pandas as pd
from scipy import stats

sys.path.insert(0, f'{LIB}')
import yh_core as core

OUT = f'{RESULTS}'
z = np.load(f'{DERIVED}/storm_placebo/placebo_YH.npz', allow_pickle=True)
d, states, W = core.load()
ds = core.sample_rows(d)
F = core.Fit(ds, ds.tdths_ttpop.values, core.controls(ds, 8))
obs_paper = z['observed_paper'].astype(float)
perm = np.array(
    [int(np.argmin(np.abs(W - obs_paper[i][None, :]).sum(1))) for i in range(36)]
)  # placebo row i -> core row perm[i]
assert len(set(perm)) == 36 and np.allclose(W[perm], obs_paper, atol=1e-4), 'state order mismatch'
EXP = np.zeros_like(z['exposure'], dtype=float)
EXP[:, perm, :] = z['exposure']  # windows x core-states x months
rng0 = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 11])))


def qmap(P):
    basin = P.max(axis=0)
    out = np.zeros_like(P)
    for s in range(P.shape[0]):
        key = np.lexsort((rng0.random(P.shape[1]), basin, P[s]))  # primary P[s], then basin activity, then random
        out[s, key] = np.sort(W[s])
    return out


cL, cN = core.omega_vec(172), core.omega_vec(0)
g = pd.Categorical(F.groups).codes
G = g.max() + 1
Ind = np.zeros((F.n, G))
Ind[np.arange(F.n), g] = 1
webb = np.array([-np.sqrt(1.5), -1, -np.sqrt(0.5), np.sqrt(0.5), 1, np.sqrt(1.5)])
LBW = int(np.floor(4 * (720 / 100) ** (2 / 9)))


def analyse(Wp, rng, boot=True):
    Xr = F.resid_X(core.storm_X(ds, states, Wp))
    XtXi = np.linalg.inv(Xr.T @ Xr)
    b = XtXi @ (Xr.T @ F.y)
    e = F.y - Xr @ b
    dof = F.n - F.pz - Xr.shape[1]
    s2 = e @ e / dof
    out = {}
    for nm, c in (('L', cL), ('N', cN)):
        a = Xr @ (XtXi @ c)
        est = c @ b
        se_iid = np.sqrt(s2 * (c @ XtXi @ c))
        se_cr1 = np.sqrt(core.cluster_var(c, Xr, e, XtXi, F.groups))
        se_dk = np.sqrt(core.dk_var(c, Xr, e, XtXi, F.time, LBW))
        r = {
            'est': float(est),
            'rej_iid': bool(abs(est / se_iid) > 1.96),
            'rej_cr1': bool(abs(est / se_cr1) > stats.t.ppf(0.975, G - 1)),
            'rej_dk': bool(abs(est / se_dk) > 1.96),
            'a': a,
        }
        if boot:
            br = b - (XtXi @ c) * (c @ b) / (c @ XtXi @ c)
            er = F.y - Xr @ br
            s_g = Ind.T @ (a * er)
            H = Xr.T @ (Ind * er[:, None])
            P = (Ind * a[:, None]).T @ Xr @ XtXi @ H
            w = webb[rng.integers(0, 6, (999, G))]
            ts = (w @ s_g) / np.sqrt(G / (G - 1) * ((w * s_g - w @ P.T) ** 2).sum(1))
            sg = Ind.T @ (a * e)
            t_obs = est / np.sqrt(G / (G - 1) * (sg @ sg))
            r['rej_wcr'] = bool((1 + np.sum(np.abs(ts) >= abs(t_obs))) / 1000 <= 0.05)
        out[nm] = r
    return out, Xr


obs, _ = analyse(W, np.random.default_rng(0), boot=False)
res = {'obs': {k: v['est'] for k, v in obs.items()}, 'n_windows': int(EXP.shape[0]), 'DK_bandwidth': LBW}
X0 = F.resid_X(core.storm_X(ds, states, W))
b0, _ = F.solve(X0)
pub = np.zeros_like(b0)
pub[core.LEADS : core.LEADS + 173] = b0[core.LEADS : core.LEADS + 173]
pub *= 5.37 / pub.sum()
flat = np.zeros_like(b0)
flat[core.LEADS : core.LEADS + 173] = 5.37 / 173
for variant in ('mapped', 'unscaled'):
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 12 if variant == 'mapped' else 13])))
    R, A, Xraws = [], [], []
    for w in range(EXP.shape[0]):
        Wp = qmap(EXP[w]) if variant == 'mapped' else EXP[w]
        r, _ = analyse(Wp, rng)
        R.append(r)
        A.append(np.column_stack([r['L'].pop('a'), r['N'].pop('a')]).astype(np.float32))
        if variant == 'mapped':
            Xraws.append(Wp)
    out = {}
    for nm in ('L', 'N'):
        est = np.array([r[nm]['est'] for r in R])
        n = len(est)
        o = {'p_phys': float((1 + np.sum(np.abs(est) >= abs(res['obs'][nm]))) / (n + 1)), 'sd': float(est.std(ddof=1))}
        for m in ('iid', 'cr1', 'dk', 'wcr'):
            k = int(sum(r[nm][f'rej_{m}'] for r in R))
            ci = (
                stats.beta.ppf([0.025, 0.975], [k, k + 1], [n - k + 1, n - k])
                if 0 < k < n
                else [0.0, float(stats.beta.ppf(0.975, 1, n))] if k == 0 else [float(stats.beta.ppf(0.025, n, 1)), 1.0]
            )
            o[f'FPR_{m}'] = k / n
            o[f'FPR_{m}_CI'] = [float(ci[0]), float(ci[1])]
        out[nm] = o
    if variant == 'mapped':
        A = np.array(A)
        pw = {}
        for pname, prof in (('pub', pub), ('flat', flat)):
            for mult in (1, 2):
                rej, Tt = [], []
                for j in range(len(Xraws)):
                    v = F.resid_X(core.storm_X(ds, states, Xraws[j]) @ (prof * mult)[:, None])[:, 0]
                    T = A[:, :, 0] @ (F.y + v).astype(np.float32)
                    tt = T[j]
                    oth = np.delete(T, j)
                    rej.append((1 + np.sum(np.abs(oth) >= abs(tt))) / len(T) <= 0.05)
                    Tt.append(tt)
                rj = np.array(rej)
                Tt = np.array(Tt)
                pw[f'{pname}_{mult}x'] = {
                    'power': float(rj.mean()),
                    'typeM_raw': float(np.mean(np.abs(Tt[rj])) / (5.37 * mult)) if rj.any() else None,
                    'mean_measured_over_planted': float(np.mean(Tt) / (5.37 * mult)),
                    'typeS': float(np.mean(np.sign(Tt[rj]) < 0)) if rj.any() else None,
                }
        out['power'] = pw
    res[variant] = out
    print(variant, json.dumps(out), flush=True)
json.dump(res, open(f'{OUT}/pi_yh.json', 'w'), indent=1)
