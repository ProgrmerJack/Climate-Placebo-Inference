"""Draws from the resampling schemes of Young & Hsiang on the observed exposure. Stages (env P7_STAGE): obs | NA | orders | NB | NC | NY | report.
Checkpointed: each stage writes results/p7_<stage>.npz (draw stages in chunks of 500, skipped if present).
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import os, sys, time, json

sys.path.insert(0, f'{LIB}')
import numpy as np, pandas as pd, core

R = f'{DERIVED}/yh_resampling_draws'
HS = [0, 2, 12, 36, 60, 172, 240]
STAGE = os.environ.get('P7_STAGE', 'obs')
NM = 1032
t0 = time.time()


def log(*a):
    print(f'[{time.time()-t0:7.1f}s]', *a, flush=True)


d, states, W = core.load()
ds = core.sample_rows(d)
y = ds.tdths_ttpop.values
C = np.array([core.omega_vec(h) for h in HS])  # rows: Omega_h, with leads
C_nolead = np.array([core.omega_vec(h, leads=0, k=241) for h in HS])


def make_fit(order):
    return core.Fit(ds, y, core.controls(ds, order))


def omegas(F, Wp, leads=core.LEADS):
    X = core.storm_X(ds, states, Wp, leads=leads)
    b, _ = F.solve(F.resid_X(X))
    Cm = C if leads == core.LEADS else C_nolead
    return Cm @ b, b


WK, NW = map(int, os.environ.get('P7_WORKER', '0/1').split('/'))


def run_draws(name, gen_W, n, F, leads=core.LEADS, chunk=250):
    out = []
    for c0 in range(0, n, chunk):
        fn = f'{R}/p7_{name}_{c0:05d}.npy'
        if os.path.exists(fn):
            out.append(np.load(fn))
            continue
        if (c0 // chunk) % NW != WK:
            continue
        rows = [omegas(F, gen_W(i), leads)[0] for i in range(c0, min(n, c0 + chunk))]
        np.save(fn, np.array(rows))
        out.append(np.array(rows))
        log(name, c0 + len(rows), '/', n)
    return np.vstack(out)


if STAGE == 'obs':
    F = make_fit(8)
    X = core.storm_X(ds, states, W)
    Xr = F.resid_X(X)
    b, XtX = F.solve(Xr)
    V, dof, e = F.iid_cov(Xr, b, XtX)
    XtXi = np.linalg.inv(XtX)
    res = {
        'dof': int(dof),
        'n': int(F.n),
        'pz': int(F.pz),
        'omega': {},
        'beta0': [float(b[72]), float(np.sqrt(V[72, 72]))],
    }
    for h, c in zip(HS, C):
        r = {
            'est': float(c @ b),
            'se_iid': float(np.sqrt(c @ V @ c)),
            'se_cr1': float(np.sqrt(core.cluster_var(c, Xr, e, XtXi, F.groups))),
        }
        for L in (12, 60, 120, 240):
            r[f'se_dk{L}'] = float(np.sqrt(core.dk_var(c, Xr, e, XtXi, F.time, L)))
        res['omega'][h] = r
    # wild cluster restricted bootstrap-t for Omega172 (Webb weights), by state
    c = C[HS.index(172)]
    a = Xr @ (XtXi @ c)
    br = b - (XtXi @ c) * (c @ b) / (c @ XtXi @ c)
    er = F.y - Xr @ br
    g = pd.Categorical(F.groups).codes
    G = g.max() + 1
    Ind = np.zeros((F.n, G))
    Ind[np.arange(F.n), g] = 1
    s_g = Ind.T @ (a * er)  # per-cluster sum of a*e_r
    H = Xr.T @ (Ind * er[:, None])  # 313 x G
    P = (Ind * a[:, None]).T @ Xr @ XtXi @ H  # G x G
    se_obs = res['omega'][172]['se_cr1']
    t_obs = (c @ b) / se_obs
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261210, 3])))
    webb = np.array([-np.sqrt(1.5), -1, -np.sqrt(0.5), np.sqrt(0.5), 1, np.sqrt(1.5)])
    B = 9999
    ts = np.empty(B)
    for j in range(B):
        w = webb[rng.integers(0, 6, G)]
        num = s_g @ w  # c'b* (c'b_r = 0)
        S = w * s_g - P @ w  # cluster scores of a*e*
        ts[j] = num / np.sqrt(G / (G - 1) * (S @ S))
    res['wcr'] = {'t_obs': float(t_obs), 'p_two': float((1 + np.sum(np.abs(ts) >= abs(t_obs))) / (B + 1))}
    # BIC/AIC for orders 1..12 (no storm regressors)
    ic = {}
    for K in range(1, 13):
        FK = F if K == 8 else make_fit(K)
        rss = float(FK.y @ FK.y)
        n = FK.n
        p = FK.pz
        ic[K] = {'bic': n * np.log(rss / n) + p * np.log(n), 'aic': n * np.log(rss / n) + 2 * p, 'p': p}
        log('ic', K, ic[K])
    res['ic'] = ic
    json.dump(res, open(f'{R}/p7_obs.json', 'w'), indent=1)
    log('obs done', res['omega'][172], res['wcr'])

elif STAGE == 'NA':
    F = make_fit(8)
    draws = np.array([omegas(F, np.roll(W, 12 * k, axis=1))[0] for k in range(1, 86)])
    np.save(f'{R}/p7_NA_K8.npy', draws)
    log('NA done')

elif STAGE == 'orders':
    for K in range(1, 13):
        fn = f'{R}/p7_order_K{K}.npz'
        if os.path.exists(fn):
            continue
        F = make_fit(K)
        obs, _ = omegas(F, W)
        X = core.storm_X(ds, states, W)
        Xr = F.resid_X(X)
        b, XtX = F.solve(Xr)
        V, dof, e = F.iid_cov(Xr, b, XtX)
        XtXi = np.linalg.inv(XtX)
        cr1 = np.sqrt(core.cluster_var(C[HS.index(172)], Xr, e, XtXi, F.groups))
        draws = np.array([omegas(F, np.roll(W, 12 * k, axis=1))[0] for k in range(1, 86)])
        np.savez(fn, obs=obs, draws=draws, cr1=cr1)
        log('order', K, 'Omega172', obs[HS.index(172)])

elif STAGE in ('NB', 'draws'):
    F = make_fit(8)
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261210, 1])))
    ks = rng.integers(1, 86, size=(10000, len(states)))
    gen = lambda i: np.vstack([np.roll(W[s], 12 * ks[i, s]) for s in range(len(states))])
    run_draws('NB', gen, 10000, F)

if STAGE in ('NC', 'draws'):
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261210, 2])))
    perms = np.array([rng.permutation(len(states)) for _ in range(10000)])
    run_draws('NC', lambda i: W[perms[i]], 10000, F)

if STAGE in ('NY', 'draws'):
    S = len(states)
    for j, scheme in enumerate(['within_month', 'across_panel', 'within_panel', 'total']):
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261210, 10 + j])))
        if scheme == 'within_month':
            idx = rng.integers(0, S, size=(1000, S, NM))
            gen = lambda i: np.take_along_axis(W, idx[i], axis=0)
        elif scheme == 'across_panel':
            idx = rng.integers(0, S, size=(1000, S))
            gen = lambda i: W[idx[i]]
        elif scheme == 'within_panel':
            idx = rng.integers(0, NM, size=(1000, S, NM))
            gen = lambda i: np.take_along_axis(W, idx[i], axis=1)
        else:
            idx = rng.integers(0, S * NM, size=(1000, S, NM))
            flat = W.ravel()
            gen = lambda i: flat[idx[i]]
        for leads, tag in ((core.LEADS, 'lead'), (0, 'nolead')):
            run_draws(f'NY_{scheme}_{tag}', gen, 1000, F, leads=leads)
        del idx
    # observed no-lead model coefficients for their joint statistic
    X = core.storm_X(ds, states, W, leads=0)
    b, _ = F.solve(F.resid_X(X))
    np.save(f'{R}/p7_obs_nolead_beta.npy', b)
    log('NY done')
