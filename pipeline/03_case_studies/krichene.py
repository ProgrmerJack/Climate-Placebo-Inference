"""Case Krichene: synthetic-TC placebo exposure (STORM + Holland engine), per-country quantile
mapping onto the observed exposure (primary) / unscaled (sensitivity); ties among placebo zeros broken by the synthetic year's
global exposure, then a seeded random key. L = lag sum 0-8, N = lag 0 (OLS statistic). FPR: iid, CR1 by country (stand-in
for their meboot), two-way (country, year), Driscoll-Kraay (bandwidth floor(4 (T/100)^(2/9))). p_phys, power/Type-M
(leave-one-window-out), leave-one-basin-out. Output results/pi_kr.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, json, os, numpy as np, pandas as pd
from scipy import stats

sys.path.insert(0, f'{LIB}')
os.chdir(f'{LIB}')
import kr_common as kc

OUT = f'{RESULTS}'
SD = f'{RAW}/krichene/sourcedata'
f2 = pd.read_csv(f'{SD}/figs02.csv')
f2 = f2[f2.L == 8].set_index('l')
PUB_CUM = np.log1p(f2['median'].values / 100)
L_PUB = float(PUB_CUM[8])
NL = 8
F = kc.Panel(NL)
P0 = F.P  # 66 x 41 (L_COUNTRIES order)
z = np.load(f'{DERIVED}/storm_placebo/placebo_Krichene.npz', allow_pickle=True)
cmap = [list(z['countries']).index(c) for c in kc.L_COUNTRIES]
obs_paper = z['observed_paper'][cmap].T
print('observed match max abs diff', float(np.nanmax(np.abs(obs_paper - P0))), flush=True)
EXP = z['exposure'][:, cmap, :].transpose(0, 2, 1).astype(float)  # windows x 66 x 41
EXPB = z['exposure_by_basin'][:, cmap, :, :].transpose(0, 2, 1, 3).astype(float)
basins = list(z['basins'])
rng0 = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 31])))


def qmap(P):
    glob_ = P.sum(1)
    out = np.zeros_like(P)
    for c in range(P.shape[1]):
        key = np.lexsort((rng0.random(P.shape[0]), glob_, P[:, c]))
        out[key, c] = np.sort(P0[:, c])
    return out


cL = np.ones(NL + 1)
cN = np.zeros(NL + 1)
cN[0] = 1
df = F.df
gi = pd.Categorical(df.ISO).codes
G = gi.max() + 1
yc = pd.Categorical(df.year).codes
GY = yc.max() + 1
BW = int(np.floor(4 * (GY / 100) ** (2 / 9)))
yres = F.resid(F.y[:, None])[:, 0]


def analyse(P):
    Xr = F.resid(F.X(P))
    XtXi = np.linalg.inv(Xr.T @ Xr)
    b = XtXi @ (Xr.T @ yres)
    e = yres - Xr @ b
    dof = F.n - F.Q.shape[1] - Xr.shape[1]
    s2 = e @ e / dof
    out = {}
    for nm, c in (('L', cL), ('N', cN)):
        a = Xr @ (XtXi @ c)
        est = c @ b
        u = a * e
        sc = np.bincount(gi, weights=u, minlength=G)
        sy = np.bincount(yc, weights=u, minlength=GY)
        vc = G / (G - 1) * (sc @ sc)
        vy = GY / (GY - 1) * (sy @ sy)
        v2 = max(vc + vy - u @ u, 1e-30)
        vdk = sy @ sy
        for j in range(1, BW + 1):
            vdk += 2 * (1 - j / (BW + 1)) * (sy[j:] @ sy[:-j])
        out[nm] = {
            'est': float(est),
            'a': a,
            'rej_iid': abs(est) / np.sqrt(s2 * (c @ XtXi @ c)) > 1.96,
            'rej_cr1': abs(est) / np.sqrt(vc) > stats.t.ppf(0.975, G - 1),
            'rej_twoway': abs(est) / np.sqrt(v2) > stats.t.ppf(0.975, min(G, GY) - 1),
            'rej_dk': abs(est) / np.sqrt(vdk) > 1.96,
        }
    return out


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


obs = analyse(P0)
res = {
    'obs': {k: v['est'] for k, v in obs.items()},
    'obs_rej': {k: {m: bool(v[m]) for m in v if m.startswith('rej')} for k, v in obs.items()},
    'n_windows': int(EXP.shape[0]),
    'DK_bandwidth': BW,
    'L_pub_bootstrap_median': L_PUB,
}
inc = np.diff(np.concatenate([[0.0], PUB_CUM]))
pub = inc * (res['obs']['L'] / inc.sum())
flat = np.full(NL + 1, res['obs']['L'] / (NL + 1))
for variant in ('mapped', 'unscaled'):
    R, Ps = [], []
    for w in range(EXP.shape[0]):
        P = qmap(EXP[w]) if variant == 'mapped' else EXP[w]
        R.append(analyse(P))
        Ps.append(P)
    out = {}
    for nm in ('L', 'N'):
        est = np.array([r[nm]['est'] for r in R])
        n = len(est)
        o = {'p_phys': float((1 + np.sum(np.abs(est) >= abs(res['obs'][nm]))) / (n + 1)), 'sd': float(est.std(ddof=1))}
        for m in ('iid', 'cr1', 'twoway', 'dk'):
            k = int(sum(bool(r[nm][f'rej_{m}']) for r in R))
            o[f'FPR_{m}'] = k / n
            o[f'FPR_{m}_CI'] = ci(k, n)
        out[nm] = o
    if variant == 'mapped':
        A = np.array([r['L']['a'] for r in R])
        pw = {}
        for pname, prof in (('pub', pub), ('flat', flat)):
            for mult in (1, 2):
                rej, Tt = [], []
                for j in range(len(Ps)):
                    ypl = yres + F.resid(F.X(Ps[j]) @ (prof * mult)[:, None])[:, 0]
                    T = A @ ypl
                    tt = T[j]
                    oth = np.delete(T, j)
                    rej.append((1 + np.sum(np.abs(oth) >= abs(tt))) / len(T) <= 0.05)
                    Tt.append(tt)
                rj = np.array(rej)
                Tt = np.array(Tt)
                Lp = res['obs']['L'] * mult
                pw[f'{pname}_{mult}x'] = {
                    'power': float(rj.mean()),
                    'typeM_raw': float(np.mean(np.abs(Tt[rj])) / abs(Lp)) if rj.any() else None,
                    'mean_measured_over_planted': float(np.mean(Tt) / Lp),
                    'typeS': float(np.mean(np.sign(Tt[rj]) != np.sign(Lp))) if rj.any() else None,
                }
        out['power'] = pw
        lobo = {}
        for bi, bname in enumerate(basins):
            est = np.array([analyse(qmap(EXP[w] - EXPB[w, :, :, bi]))['L']['est'] for w in range(EXP.shape[0])])
            lobo[bname] = float((1 + np.sum(np.abs(est) >= abs(res['obs']['L']))) / (len(est) + 1))
        out['p_phys_L_leave_one_basin_out'] = lobo
    res[variant] = out
    print(variant, json.dumps(out), flush=True)
json.dump(res, open(f'{OUT}/pi_kr.json', 'w'), indent=1)
