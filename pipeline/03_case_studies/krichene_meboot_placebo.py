"""FPR of Krichene's ACTUAL published inference (R meboot port, 1,200 reps, p-value formula of figs02) on the
quantile-mapped STORM placebo windows; compared with CR1 on the same windows. gdp/temp meboot ensembles drawn once and reused.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, os, json, time, numpy as np, pandas as pd

sys.path.insert(0, f'{LIB}')
os.chdir(f'{LIB}')
import kr_common as kc
from kr_meboot import meboot


def boot_panel(V, rng, ncalls=40, reps=30):
    B = np.empty((ncalls * reps,) + V.shape)
    for c in range(ncalls):
        for i in range(V.shape[0]):
            if np.std(V[i]) == 0:
                B[c * reps : (c + 1) * reps, i, :] = V[i][None, :]  # constant series (no storms): ensemble = series
            else:
                with np.errstate(all='ignore'):
                    E = meboot(V[i], reps, rng)
                    k = 0
                    while (
                        not np.isfinite(E).all() and k < 20
                    ):  # sparse series: a degenerate replicate (sd 0) -> redraw it
                        bad = ~np.isfinite(E).all(0)
                        E[:, bad] = meboot(V[i], int(bad.sum()) if bad.sum() > 1 else 2, rng)[:, : bad.sum()]
                        k += 1
                    bad = ~np.isfinite(E).all(0)
                    E[:, bad] = V[i][:, None]
                B[c * reps : (c + 1) * reps, i, :] = E.T
    return B


NWIN = int(sys.argv[1])
OUTF = f'{RESULTS}/kr_meboot_placebo.csv'
F = kc.Panel(8)
P0 = F.P
df = F.df
z = np.load(f'{DERIVED}/storm_placebo/placebo_Krichene.npz', allow_pickle=True)
cmap = [list(z['countries']).index(c) for c in kc.L_COUNTRIES]
EXP = z['exposure'][:, cmap, :].transpose(0, 2, 1).astype(float)
rng0 = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 31])))


def qmap(P):
    glob_ = P.sum(1)
    out = np.zeros_like(P)
    for c in range(P.shape[1]):
        key = np.lexsort((rng0.random(P.shape[0]), glob_, P[:, c]))
        out[key, c] = np.sort(P0[:, c])
    return out


rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 99])))
tt = (df.year.values - df.year.values.min() + 1).astype(float)
iso = pd.Categorical(df.ISO)
yr = pd.Categorical(df.year)
Di = np.eye(len(iso.categories))[iso.codes]
Dy = np.eye(len(yr.categories))[yr.codes]
Z = np.column_stack([np.ones(F.n), Dy, Di, Di * tt[:, None], Di * (tt**2)[:, None]])
U, s, _ = np.linalg.svd(Z, full_matrices=False)
Q = U[:, s > s[0] * 1e-10]
fe = lambda M: M - Q @ (Q.T @ M)
a0 = np.searchsorted(F.P_years, 1966)
Gw = df.pivot(index='ISO', columns='year', values='gdppc_ch')
Tw = df.pivot(index='ISO', columns='year', values='temp')
rpos = Gw.index.get_indexer(df.ISO)
cpos = Gw.columns.get_indexer(df.year)
t0 = time.time()
BG = boot_panel(Gw.values, rng)
BT = boot_panel(Tw.values, rng)
print('gdp/temp ensembles', time.time() - t0, flush=True)
nb = BG.shape[0]
YR = np.array([fe(BG[b][rpos, cpos][:, None])[:, 0] for b in range(nb)])
TR = [fe(np.column_stack([BT[b][rpos, cpos], BT[b][rpos, cpos] ** 2])) for b in range(nb)]
gi = pd.Categorical(df.ISO).codes
G = gi.max() + 1
from scipy import stats

rows = []
for w in range(NWIN):
    P = qmap(EXP[w])
    BA = boot_panel(P[a0:].T, rng)
    # original-data fit (temp controls as in the paper)
    Tr0 = fe(np.column_stack([df.temp.values, df.temp.values**2]))
    y0 = fe(F.y[:, None])[:, 0]
    X0 = fe(F.X(P))
    W0 = np.column_stack([X0, Tr0])
    b0 = np.linalg.lstsq(W0, y0, rcond=None)[0]
    e0 = y0 - W0 @ b0
    c = np.r_[np.ones(9), 0, 0]
    a = W0 @ np.linalg.solve(W0.T @ W0, c)
    sc = np.bincount(gi, weights=a * e0, minlength=G)
    t_cr1 = (c @ b0) / np.sqrt(G / (G - 1) * sc @ sc)
    S = np.empty(nb)
    for b in range(nb):
        Pb = P.copy()
        Pb[a0:] = BA[b].T
        Wb = np.column_stack([fe(F.X(Pb)), TR[b]])
        S[b] = np.linalg.lstsq(Wb, YR[b], rcond=None)[0][:9].sum()
    mb = S.mean()
    pval = np.mean(np.sign(mb) * (S - 2 * mb) >= 0) + np.mean(np.sign(mb) * S <= 0)
    q17, q83 = np.quantile(np.r_[c @ b0, S], [0.167, 0.833])
    rows.append(
        dict(
            w=w,
            est=float(c @ b0),
            boot_median=float(np.median(np.r_[c @ b0, S])),
            boot_sd=float(S.std(ddof=1)),
            pval=float(pval),
            rej_meboot=bool(pval < 0.05),
            t_cr1=float(t_cr1),
            rej_cr1=bool(abs(t_cr1) > stats.t.ppf(0.975, G - 1)),
            rej_66_excl0=bool(q17 > 0 or q83 < 0),
        )
    )
    pd.DataFrame(rows).to_csv(OUTF, index=False)
    print(w, round(time.time() - t0), rows[-1], flush=True)
D = pd.DataFrame(rows)
print(
    'n',
    len(D),
    'FPR meboot p<0.05',
    D.rej_meboot.mean(),
    'FPR CR1',
    D.rej_cr1.mean(),
    '66% interval excludes 0',
    D.rej_66_excl0.mean(),
    'median boot_sd',
    D.boot_sd.median(),
)
