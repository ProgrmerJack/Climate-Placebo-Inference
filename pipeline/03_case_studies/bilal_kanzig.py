"""Case BK: placebo global temperature shocks from CMIP6 piControl GMST, applied to Bilal & Känzig's time-series LP.
Placebo shock = residual of x_t on (x_{t-2}, x_{t-3}, const) estimated within each 63-year window (-> 60 shocks), as their
'fe2s' shock is reproduced (r = 0.994). Outputs results/pi_bk.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, os, numpy as np, pandas as pd
from scipy import stats

OUT = f'{RESULTS}'
S = pd.read_stata(f'{RAW}/bilal_kanzig/micc_pwt_ts.dta').set_index('year')
S.index = S.index.astype(int)
YRS = np.arange(1960, 2020)
sh0 = S.gtmp_bkly_aw_dtfe2s.reindex(YRS).values
ly0 = S.lnrgdppc_world_pwt.reindex(YRS).values
rec = S.recessiondates.reindex(YRS).values
tl = S.gtmp_bkly_aw.reindex(YRS).values


def lp(shock, ly, hs=(0, 6, 10)):
    s = pd.Series(shock, index=YRS)
    L = pd.Series(ly, index=YRS)
    dy = L.diff()
    r = pd.Series(rec, index=YRS)
    tr = pd.Series(YRS - 1959, index=YRS, dtype=float)
    out = []
    for h in hs:
        Y = L.shift(-h) - L.shift(1)
        X = pd.concat([s, s.shift(1), s.shift(2), dy.shift(1), dy.shift(2), r, r.shift(1), r.shift(2), tr], axis=1)
        M = pd.concat([Y, X], axis=1).dropna()
        Xv = np.column_stack([M.iloc[:, 1:].values, np.ones(len(M))])
        yv = M.iloc[:, 0].values
        b = np.linalg.lstsq(Xv, yv, rcond=None)[0]
        e = yv - Xv @ b
        XtXi = np.linalg.pinv(Xv.T @ Xv)
        u = Xv * e[:, None]
        Sm = u.T @ u
        for j in range(1, 5):
            Gm = u[j:].T @ u[:-j]
            Sm += (1 - j / 5) * (Gm + Gm.T)
        V = XtXi @ Sm @ XtXi * len(M) / (len(M) - Xv.shape[1])
        out.append((b[0], np.sqrt(V[0, 0])))
    return np.array(out)


def fe2(x):
    X = np.column_stack([x[1:-2], x[:-3], np.ones(len(x) - 3)])
    y = x[3:]
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


obs_sd = np.nanstd(sh0, ddof=1)
r1_obs = pd.Series(sh0).autocorr(1)
wins, gate = [], {}
for fn in sorted(glob.glob(f'{PICTRL}/gmst_*.npy')):
    m = os.path.basename(fn)[5:-4]
    x = np.load(fn)[50:]
    if len(x) < 63:
        gate[m] = 'too short'
        continue
    shocks = [fe2(gmst_window(x[i : i + 63])) for i in range(0, len(x) - 62, 63)]
    r1 = np.mean([pd.Series(s).autocorr(1) for s in shocks])
    ok = abs(r1 - r1_obs) <= 0.3
    gate[m] = {'r1': float(r1), 'pass': bool(ok), 'windows': len(shocks)}
    if ok:
        wins += [(m, s) for s in shocks]
print(
    'models passing',
    sum(1 for v in gate.values() if isinstance(v, dict) and v['pass']),
    'windows',
    len(wins),
    'r1_obs',
    round(r1_obs, 3),
    flush=True,
)
res = {'gate': gate, 'n_windows': len(wins)}
O = lp(sh0, ly0)
res['obs'] = {'h0': O[0].tolist(), 'h6': O[1].tolist(), 'h10': O[2].tolist()}
for scaled in (True, False):
    T = [(m, lp(s / s.std(ddof=1) * obs_sd if scaled else s, ly0)) for m, s in wins]
    B = np.array([t[1] for t in T])
    k6 = int((np.abs(B[:, 1, 0] / B[:, 1, 1]) > 1.96).sum())
    n = len(B)
    ci = stats.beta.ppf([0.025, 0.975], [k6, k6 + 1], [n - k6 + 1, n - k6]) if 0 < k6 < n else [0, 1]
    pp = lambda k: float((1 + np.sum(np.abs(B[:, k, 0]) >= abs(O[k, 0]))) / (n + 1))
    models = sorted(set(t[0] for t in T))
    loo = [
        float((1 + np.sum(np.abs(B[[t[0] != mm for t in T], 1, 0]) >= abs(O[1, 0]))) / (1 + sum(t[0] != mm for t in T)))
        for mm in models
    ]
    res['scaled' if scaled else 'unscaled'] = {
        'FPR_h6': k6 / n,
        'FPR_h6_CI': [float(ci[0]), float(ci[1])],
        'n': n,
        'FPR_h10': float((np.abs(B[:, 2, 0] / B[:, 2, 1]) > 1.96).mean()),
        'p_phys_h0': pp(0),
        'p_phys_h6': pp(1),
        'p_phys_h10': pp(2),
        'sd_h6': float(B[:, 1, 0].std(ddof=1)),
        'ratio_sd_to_NW_h6': float(B[:, 1, 0].std(ddof=1) / O[1, 1]),
        'p_h6_leave_one_model_out': [min(loo), max(loo)],
    }
    print('scaled' if scaled else 'unscaled', res['scaled' if scaled else 'unscaled'], flush=True)
    if scaled:
        irf = pd.read_csv(f'{RAW}/bilal_kanzig/gshock_tsS.tab', sep='\t').blnrgdppc_world_pwt.values
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 2])))
        idx = rng.choice(len(wins), size=min(100, len(wins)), replace=False)
        pw = {}
        for mult in (1, 2):
            rej, Tt = [], []
            for j in idx:
                tr = wins[j][1] / wins[j][1].std(ddof=1) * obs_sd
                lyp = ly0 + np.array(
                    [sum(mult * irf[min(t - tau, 10)] * tr[tau] for tau in range(t + 1)) for t in range(60)]
                )
                others = np.array(
                    [lp(s / s.std(ddof=1) * obs_sd, lyp, hs=(6,))[0, 0] for i, (_, s) in enumerate(wins) if i != j][
                        :300
                    ]
                )
                tt = lp(tr, lyp, hs=(6,))[0, 0]
                rej.append((1 + np.sum(np.abs(others) >= abs(tt))) / (len(others) + 1) <= 0.05)
                Tt.append(tt)
            rj = np.array(rej)
            Tt = np.array(Tt)
            pw[f'{mult}x'] = {
                'power': float(rj.mean()),
                'typeM': float(np.mean(np.abs(Tt[rj])) / abs(irf[6] * mult)) if rj.any() else None,
                'typeS': float(np.mean(np.sign(Tt[rj]) != np.sign(irf[6]))) if rj.any() else None,
            }
        res['power'] = pw
        print('power', pw, flush=True)


# PC-A: temperature persistence (mean response of real temperature level at h = 1..3) vs placebo shocks
def tresp(s):
    return np.mean([lp(s, tl, hs=(h,))[0, 0] for h in (1, 2, 3)])


to = tresp(sh0)
tp = np.array([tresp(s / s.std(ddof=1) * obs_sd) for _, s in wins])
res['PC_A'] = {'obs': float(to), 'p_phys': float((1 + np.sum(np.abs(tp) >= abs(to))) / (len(tp) + 1))}
print('PC_A', res['PC_A'])
json.dump(res, open(f'{OUT}/pi_bk.json', 'w'), indent=1)
