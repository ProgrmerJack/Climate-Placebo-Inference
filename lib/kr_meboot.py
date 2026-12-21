"""Reproduce Krichene et al.'s published (bootstrap-median) TC lag coefficients: Python port of R meboot 1.4-9.x
(meboot.R, meboot.part + mrapprox.c, expand.sd.R, force.clt.R, meboot.pdata.frame; sources in code_raw/meboot/),
applied exactly as tc_cost/bootstrap/bootstrap.py does: each variable (affected 1966-2015, gdppc_ch 1981-2015,
temp 1981-2015) is bootstrapped per country, independently, in 4 x 10 calls of reps = 30 (1200 replicates), and the
main model (OLS, L lags, temp + temp^2, year FE, country FE, country linear + quadratic trends) is refit on each.
R's RNG cannot be reproduced, so this reproduces their bootstrap distribution up to Monte-Carlo error.
Seed: SeedSequence([20261217, 6, 0]). Output: results/kr_meboot.npz, results/kr_meboot.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT') or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, json, time
import numpy as np, pandas as pd
from scipy.stats import norm

sys.path.insert(0, f'{LIB}')
import kr_common as kc

OUT = f'{RESULTS}/krichene'
t0 = time.time()


def log(*a):
    print(f'[{time.time()-t0:7.1f}s]', *a, flush=True)


def r_trim_mean(v, trim):
    v = np.sort(v)
    n = len(v)
    lo = int(np.floor(n * trim))
    return v[lo : n - lo].mean()


def meboot(x, reps, rng, trim=0.10):
    x = np.asarray(x, float)
    n = len(x)
    xx = np.sort(x)
    ordxx = np.argsort(x, kind='stable')
    z = (xx[1:] + xx[:-1]) / 2
    dvtrim = r_trim_mean(np.abs(np.diff(x)), trim)
    xmin = xx[0] - dvtrim
    xmax = xx[-1] + dvtrim
    des = np.r_[
        0.75 * xx[0] + 0.25 * xx[1], 0.25 * xx[2:] + 0.5 * xx[1:-1] + 0.25 * xx[:-2], 0.25 * xx[-2] + 0.75 * xx[-1]
    ]
    p = rng.uniform(size=(n, reps))
    q = np.full((n, reps), -99999.0)
    for i1 in range(1, n - 1):  # mrapprox: p in (i1/n, (i1+1)/n]
        m = (p > i1 / n) & (p <= (i1 + 1) / n)
        q[m] = (
            z[i1 - 1]
            + ((z[i1] - z[i1 - 1]) / ((i1 + 1) / n - i1 / n)) * (p[m] - i1 / n)
            + des[i1]
            - 0.5 * (z[i1 - 1] + z[i1])
        )
    m = p <= 1 / n
    q[m] = xmin + (z[0] - xmin) * (p[m] - 0) / (1 / n)
    q[p == (n - 1) / n] = z[n - 2]
    m = p > (n - 1) / n
    q[m] = z[n - 2] + (xmax - z[n - 2]) * (p[m] - (n - 1) / n) / (1 - (n - 1) / n)
    ens = np.empty((n, reps))
    ens[ordxx, :] = np.sort(q, axis=0)
    # expand.sd (fiv = 5)
    sdx = x.std(ddof=1)
    sdf = np.r_[sdx, ens.std(axis=0, ddof=1)]
    sdfa = sdf / sdf[0]
    sdfd = sdf[0] / sdf
    idx = np.where(sdfa < 1)[0]
    if len(idx):
        sdfa[idx] = rng.uniform(1, 1.05, size=len(idx))
    f = sdfd[1:] * sdfa[1:]
    idx = np.where(np.floor(f) > 0)[0]
    ens[:, idx] = ens[:, idx] * f[idx]
    # force.clt
    gm = x.mean()
    smean = sdx / np.sqrt(reps)
    xbar = ens.mean(axis=0)
    oo = np.argsort(xbar, kind='stable')
    sortx = xbar[oo]
    newbar = gm + norm.ppf(np.arange(1, reps + 1) / (reps + 1)) * smean
    scn = (newbar - newbar.mean()) / newbar.std(ddof=1)
    newm = scn * smean + gm
    out = ens.copy()
    out[:, oo] = ens[:, oo] + (newm - sortx)
    return out


def boot_panel(V, rng, ncalls=40, reps=30):
    """V: countries x T array; returns (ncalls*reps) x countries x T, per-country meboot in blocks of `reps`."""
    B = np.empty((ncalls * reps,) + V.shape)
    for c in range(ncalls):
        for i in range(V.shape[0]):
            B[c * reps : (c + 1) * reps, i, :] = meboot(V[i], reps, rng).T
    return B


if __name__ == '__main__':
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261217, 6, 0])))
    F = kc.Panel(8)
    df = F.df
    # FE-only control basis (temp, temp2 are bootstrapped, so they are partialled out per replicate)
    tt = (df.year.values - df.year.values.min() + 1).astype(float)
    iso = pd.Categorical(df.ISO)
    yr = pd.Categorical(df.year)
    Di = np.eye(len(iso.categories))[iso.codes]
    Dy = np.eye(len(yr.categories))[yr.codes]
    Z = np.column_stack([np.ones(F.n), Dy, Di, Di * tt[:, None], Di * (tt**2)[:, None]])
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    Q = U[:, s > s[0] * 1e-10]

    def fe_resid(M):
        return M - Q @ (Q.T @ M)

    # wide panels
    num = kc.iso_numeric()
    Pyrs = F.P_years
    a0 = np.searchsorted(Pyrs, 1966)
    Aff = F.P[a0:].T  # 41 x 50 (1966-2015)
    Gw = df.pivot(index='ISO', columns='year', values='gdppc_ch')
    Tw = df.pivot(index='ISO', columns='year', values='temp')
    assert not Gw.isna().any().any() and not Tw.isna().any().any()
    # (gdppc_ch is bootstrapped by them for all 210 IHME countries; only the 174 in the regression matter, and each
    #  country is bootstrapped independently, so restricting to them leaves the distribution unchanged)
    log('meboot affected')
    BA = boot_panel(Aff, rng)
    log('meboot gdppc_ch')
    BG = boot_panel(Gw.values, rng)
    log('meboot temp')
    BT = boot_panel(Tw.values, rng)
    log('fits')
    rpos = Gw.index.get_indexer(df.ISO)
    cpos = Gw.columns.get_indexer(df.year)
    nb = BA.shape[0]
    LMAX = 15
    coefs = {L: np.zeros((nb + 1, L + 1)) for L in range(LMAX + 1)}
    for b in range(-1, nb):
        if b < 0:
            P = F.P
            y = F.y
            temp = df.temp.values
        else:
            P = F.P.copy()
            P[a0:] = BA[b].T
            y = BG[b][rpos, cpos]
            temp = BT[b][rpos, cpos]
        yr_ = fe_resid(y[:, None])[:, 0]
        Tr = fe_resid(np.column_stack([temp, temp**2]))
        Xall = fe_resid(F.X(P, LMAX))
        for L in range(LMAX + 1):
            W = np.column_stack([Xall[:, : L + 1], Tr])
            coefs[L][b + 1] = np.linalg.lstsq(W, yr_, rcond=None)[0][: L + 1]
        if b % 200 == 0:
            log('boot', b)
    np.savez(f'{OUT}/kr_meboot.npz', **{f'L{L}': coefs[L] for L in coefs})
    # summaries as in sourcedata/figs02.py and fig1.py (quantiles over 'original' + 1200; p-values over 1200)
    res = {'n_boot': int(nb)}
    f2 = pd.read_csv(f'{RAW}/krichene/sourcedata/figs02.csv')
    f1c = pd.read_csv(f'{RAW}/krichene/sourcedata/fig1c.csv')
    med = f1c[f1c.variable == 'median'].set_index('lag')['value']
    for L in range(LMAX + 1):
        C = coefs[L]
        cum = np.cumsum(C, axis=1)
        bs = C[1:]
        mb = bs.mean(0)
        pval = (np.sign(mb) * (bs - 2 * mb) >= 0).mean(0) + (np.sign(mb) * bs <= 0).mean(0)
        pub = f2[f2.L == L].set_index('l')
        res[f'L{L}'] = {
            'ols_lagsum': float(cum[0, -1]),
            'boot_median_lagsum': float(np.median(cum[:, -1])),
            'pub_median_lagsum': float(med[L]),
            'cum_median_pct': (100 * (np.exp(np.quantile(cum, 0.5, axis=0)) - 1)).tolist(),
            'cum_q17_pct': (100 * (np.exp(np.quantile(cum, 0.167, axis=0)) - 1)).tolist(),
            'cum_q83_pct': (100 * (np.exp(np.quantile(cum, 0.833, axis=0)) - 1)).tolist(),
            'pub_cum_median_pct': pub['median'].tolist(),
            'pub_cum_q17_pct': pub['17'].tolist(),
            'pub_cum_q83_pct': pub['83'].tolist(),
            'pval': pval.tolist(),
            'pub_pval': pub['p_value'].tolist(),
            'boot_sd_lagsum': float(cum[1:, -1].std(ddof=1)),
            'boot_sd_lag0': float(C[1:, 0].std(ddof=1)),
            'boot_median_lag0': float(np.median(C[:, 0])),
        }
    json.dump(res, open(f'{OUT}/kr_meboot.json', 'w'), indent=1)
    r8 = res['L8']
    log('L8 boot median lag sum', r8['boot_median_lagsum'], 'pub', r8['pub_median_lagsum'], 'ols', r8['ols_lagsum'])
    log('L8 cum median %', np.round(r8['cum_median_pct'], 3))
    log('pub', np.round(r8['pub_cum_median_pct'], 3))
    log('L8 p', np.round(r8['pval'], 3))
    log('pub p', np.round(r8['pub_pval'], 3))
