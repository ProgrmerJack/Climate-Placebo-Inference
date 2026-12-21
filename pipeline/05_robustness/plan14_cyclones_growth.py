"""Krichene et al.: §1 null-imposed FPR of the study's maximum-entropy bootstrap (port and p formula as
03_case_studies/krichene_meboot_placebo.py; 1,200 reps) and of CR1, outcome y* = gdppc_ch - X(P0) @ pub; §2 consistent-construction power
(all 151 windows as truths, OLS statistic); §6 Westfall-Young min-p over {OLS estimate, CR1 t}. Output results/plan14_kr.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, os, json, time, numpy as np, pandas as pd
from scipy import stats

src = open(f'{ROOT}/pipeline/03_case_studies/krichene.py').read().split("obs = analyse(P0)")[0]
exec(src)
exec(open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read().split("res = {}")[0].split('"""', 2)[2])
from kr_meboot import meboot

OUT = f'{RESULTS}'
obs = analyse(P0)
Lo = obs['L']['est']
inc = np.diff(np.concatenate([[0.0], PUB_CUM]))
pub = inc * (Lo / inc.sum())
graw = F.X(P0) @ pub  # published effect in y units, per row
Ps = [qmap(EXP[w]) for w in range(EXP.shape[0])]
n = len(Ps)
K = {}


# placebo OLS stats on y_obs (raw and CR1 t), observed t
def tL(P, yr):
    Xr = F.resid(F.X(P))
    XtXi = np.linalg.inv(Xr.T @ Xr)
    b = XtXi @ (Xr.T @ yr)
    e = yr - Xr @ b
    a = Xr @ (XtXi @ cL)
    s = np.bincount(gi, weights=a * e, minlength=G)
    return float(cL @ b), float((cL @ b) / np.sqrt(G / (G - 1) * (s @ s))), a


yst = F.resid((F.y - graw)[:, None])[:, 0]
R0 = [tL(P, yres) for P in Ps]
Rs = [tL(P, yst) for P in Ps]
T0 = np.array([r[0] for r in R0])
TS = np.array([r[1] for r in R0])
A = np.array([r[2] for r in R0])
_, to_s, _ = tL(P0, yres)
tc = stats.t.ppf(0.975, G - 1)
K['FPR_cr1_yobs'] = rate(np.abs(TS) > tc)
K['FPR_cr1_nullimposed'] = rate(np.abs([r[1] for r in Rs]) > tc)
# §2 consistent power
gres = F.resid(graw[:, None])[:, 0]
Ag = A @ gres
V = np.array([F.resid((F.X(P) @ pub)[:, None])[:, 0] for P in Ps])
AV = A @ V.T
pw = {}
for m in (0, 1, 2):
    rej = []
    for j in range(n):
        T = T0 - m * Ag + m * AV[:, j]
        rej.append((1 + np.sum(np.abs(np.delete(T, j)) >= abs(T[j]))) / n <= 0.05)
    r_ = float(np.mean(rej))
    pw[f'{m}x'] = {'power': r_, 'mc_se': float(np.sqrt(r_ * (1 - r_) / n)), 'n_truths': n}
K['power_consistent'] = pw
print('KR §2', pw, flush=True)
K['WY'] = dict(zip(('p_adj', 'min_p_obs'), wy(T0, TS, Lo, to_s)))
print('KR §6', K['WY'], flush=True)
json.dump(K, open(f'{OUT}/plan14_kr.json', 'w'), indent=1, default=float)


# §1 meboot on null-imposed outcome (same construction as krichene_meboot_placebo.py, outcome adjusted)
def boot_panel(V_, rg, ncalls=40, reps=30):
    B = np.empty((ncalls * reps,) + V_.shape)
    for c in range(ncalls):
        for i in range(V_.shape[0]):
            if np.std(V_[i]) == 0:
                B[c * reps : (c + 1) * reps, i, :] = V_[i][None, :]
            else:
                with np.errstate(all='ignore'):
                    E = meboot(V_[i], reps, rg)
                    k = 0
                    while not np.isfinite(E).all() and k < 20:
                        bad = ~np.isfinite(E).all(0)
                        E[:, bad] = meboot(V_[i], int(bad.sum()) if bad.sum() > 1 else 2, rg)[:, : bad.sum()]
                        k += 1
                    bad = ~np.isfinite(E).all(0)
                    E[:, bad] = V_[i][:, None]
                B[c * reps : (c + 1) * reps, i, :] = E.T
    return B


rg = rng(148)
tt = (df.year.values - df.year.values.min() + 1).astype(float)
iso = pd.Categorical(df.ISO)
yr = pd.Categorical(df.year)
Di = np.eye(len(iso.categories))[iso.codes]
Dy = np.eye(len(yr.categories))[yr.codes]
Z = np.column_stack([np.ones(F.n), Dy, Di, Di * tt[:, None], Di * (tt**2)[:, None]])
U, s_, _ = np.linalg.svd(Z, full_matrices=False)
Q = U[:, s_ > s_[0] * 1e-10]
fe = lambda M: M - Q @ (Q.T @ M)
a0 = np.searchsorted(F.P_years, 1966)
dfa = df.copy()
dfa['gstar'] = F.y - graw
Gw = dfa.pivot(index='ISO', columns='year', values='gstar')
Tw = dfa.pivot(index='ISO', columns='year', values='temp')
rpos = Gw.index.get_indexer(dfa.ISO)
cpos = Gw.columns.get_indexer(dfa.year)
t0_ = time.time()
BG = boot_panel(Gw.values, rg)
BT = boot_panel(Tw.values, rg)
print('ensembles', round(time.time() - t0_), flush=True)
nb = BG.shape[0]
YR = np.array([fe(BG[b][rpos, cpos][:, None])[:, 0] for b in range(nb)])
TR = [fe(np.column_stack([BT[b][rpos, cpos], BT[b][rpos, cpos] ** 2])) for b in range(nb)]
rows = []
for w in range(n):
    P = Ps[w]
    BA = boot_panel(P[a0:].T, rg)
    S = np.empty(nb)
    for b in range(nb):
        Pb = P.copy()
        Pb[a0:] = BA[b].T
        Wb = np.column_stack([fe(F.X(Pb)), TR[b]])
        S[b] = np.linalg.lstsq(Wb, YR[b], rcond=None)[0][:9].sum()
    mb = S.mean()
    pv = np.mean(np.sign(mb) * (S - 2 * mb) >= 0) + np.mean(np.sign(mb) * S <= 0)
    rows.append({'w': w, 'pval': float(pv), 'rej': bool(pv < 0.05)})
    if w % 10 == 0:
        print(w, round(time.time() - t0_), np.mean([r['rej'] for r in rows]), flush=True)
K['FPR_meboot_nullimposed'] = rate([r['rej'] for r in rows])
pd.DataFrame(rows).to_csv(f'{OUT}/plan14_kr_meboot_nullimposed.csv', index=False)
print('KR §1', K['FPR_cr1_yobs'], K['FPR_cr1_nullimposed'], K['FPR_meboot_nullimposed'], flush=True)
json.dump(K, open(f'{OUT}/plan14_kr.json', 'w'), indent=1, default=float)
print('done')
