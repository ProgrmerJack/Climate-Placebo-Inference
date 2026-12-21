"""Standard remedies evaluated on the El Nino and global-temperature physics placebo windows (scaled, primary).
CM: CR1 by year; two-way (country, year); Driscoll-Kraay (bandwidth floor(4 (T/100)^(2/9)) and floor(T^0.5)); wild cluster
restricted bootstrap by year (Webb, 999). BK (h = 6): NW lag 4 with fixed-b critical values (Kiefer & Vogelsang 2005 Bartlett
polynomial, b = 4/T); EWC (nu = floor(0.4 T^(2/3)), t_nu); lag-augmented LP (one extra lag of shock and outcome growth) with EHW.
A remedy restores size if FPR <= 0.075 and its 95% CI upper bound <= 0.10. Output results/pi_remedies.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np, pandas as pd
from scipy import stats

OUT = f'{RESULTS}'


def ci(k, n):
    lo = stats.beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = stats.beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return [float(lo), float(hi)]


res = {}
# ---------------- CM
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)
yr = d.year.values
yc = pd.Categorical(yr).codes
GY = yc.max() + 1
T_cm = GY
bw1 = int(np.floor(4 * (T_cm / 100) ** (2 / 9)))
bw2 = int(np.floor(T_cm**0.5))
webb = np.array([-np.sqrt(1.5), -1, -np.sqrt(0.5), np.sqrt(0.5), 1, np.sqrt(1.5)])
IndY = np.zeros((len(yr), GY))
IndY[np.arange(len(yr)), yc] = 1
rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 21])))


def cm_tests(E, C):
    X = design(E, C)
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ (X.T @ yd)
    e = yd - X @ b
    a = X @ (XtXi @ cL)
    est = cL @ b
    u = a * e
    sc = np.bincount(gc, weights=u, minlength=G)
    sy = np.bincount(yc, weights=u, minlength=GY)
    v_c = G / (G - 1) * (sc @ sc)
    v_y = GY / (GY - 1) * (sy @ sy)
    v_h = u @ u
    v_2w = max(v_c + v_y - v_h, 1e-30)

    def dk(L):
        v = sy @ sy
        for j in range(1, L + 1):
            v += 2 * (1 - j / (L + 1)) * (sy[j:] @ sy[:-j])
        return v

    out = {
        'cr1_country': abs(est) / np.sqrt(v_c) > stats.t.ppf(0.975, G - 1),
        'cr1_year': abs(est) / np.sqrt(v_y) > stats.t.ppf(0.975, GY - 1),
        'twoway': abs(est) / np.sqrt(v_2w) > stats.t.ppf(0.975, min(G, GY) - 1),
        f'dk_{bw1}': abs(est) / np.sqrt(dk(bw1)) > 1.96,
        f'dk_{bw2}': abs(est) / np.sqrt(dk(bw2)) > 1.96,
    }
    br = b - (XtXi @ cL) * (cL @ b) / (cL @ XtXi @ cL)
    er = yd - X @ br
    s_g = IndY.T @ (a * er)
    H = X.T @ (IndY * er[:, None])
    P = (IndY * a[:, None]).T @ X @ XtXi @ H
    w = webb[rng.integers(0, 6, (999, GY))]
    ts = (w @ s_g) / np.sqrt(GY / (GY - 1) * ((w * s_g - w @ P.T) ** 2).sum(1))
    out['wcr_year'] = (1 + np.sum(np.abs(ts) >= abs(est / np.sqrt(v_y)))) / 1000 <= 0.05
    return out


R = [cm_tests(e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd) for _, e, c in wins]
n = len(R)
res['CM'] = {'n': int(n), 'T_years': int(T_cm)}
for k in R[0]:
    kk = int(sum(r[k] for r in R))
    c_ = ci(kk, n)
    res['CM'][k] = {'FPR': kk / n, 'CI': c_, 'restores_size': bool(kk / n <= 0.075 and c_[1] <= 0.10)}
res['CM']['observed'] = {k: bool(v) for k, v in cm_tests(E0, C0).items()}
print('CM', json.dumps(res['CM']), flush=True)
# ---------------- BK
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)


def bk_tests(shock, h=6):
    s = pd.Series(shock, index=YRS)
    L = pd.Series(ly0, index=YRS)
    dy = L.diff()
    r = pd.Series(rec, index=YRS)
    tr = pd.Series(YRS - 1959, index=YRS, dtype=float)
    Y = L.shift(-h) - L.shift(1)
    out = {}
    for aug in (False, True):
        nl = 3 if aug else 2
        X = pd.concat(
            [s.shift(k) for k in range(nl + 1)]
            + [dy.shift(k) for k in range(1, nl + 1)]
            + [r, r.shift(1), r.shift(2), tr],
            axis=1,
        )
        M = pd.concat([Y, X], axis=1).dropna()
        Xv = np.column_stack([M.iloc[:, 1:].values, np.ones(len(M))])
        yv = M.iloc[:, 0].values
        T = len(M)
        XtXi = np.linalg.pinv(Xv.T @ Xv)
        bb = XtXi @ (Xv.T @ yv)
        e = yv - Xv @ bb
        zt = (Xv @ XtXi[:, 0]) * e  # influence of the shock coefficient per period
        if aug:
            out['lag_augmented_EHW'] = abs(bb[0]) / np.sqrt(zt @ zt * T / (T - Xv.shape[1])) > 1.96
            continue

        def bartlett(L):
            v = zt @ zt
            for j in range(1, L + 1):
                v += 2 * (1 - j / (L + 1)) * (zt[j:] @ zt[:-j])
            return v * T / (T - Xv.shape[1])

        tnw = abs(bb[0]) / np.sqrt(bartlett(4))
        bfix = 4 / T
        cv = 1.96 + 2.9694 * bfix + 0.4160 * bfix**2 - 0.5324 * bfix**3
        out['NW4_normal'] = tnw > 1.96
        out['NW4_fixedb'] = tnw > cv
        nu = int(np.floor(0.4 * T ** (2 / 3)))
        tt = np.arange(1, T + 1)
        Lam = np.array([np.sqrt(2 / T) * (zt @ np.cos(np.pi * j * (tt - 0.5) / T)) for j in range(1, nu + 1)])
        out['EWC'] = abs(bb[0]) / np.sqrt(T * np.mean(Lam**2)) > stats.t.ppf(0.975, nu)
    return out


R = [bk_tests(s / s.std(ddof=1) * obs_sd) for _, s in wins]
n = len(R)
res['BK'] = {'n': n}
for k in R[0]:
    kk = int(sum(r[k] for r in R))
    c_ = ci(kk, n)
    res['BK'][k] = {'FPR': kk / n, 'CI': c_, 'restores_size': bool(kk / n <= 0.075 and c_[1] <= 0.10)}
res['BK']['observed'] = {k: bool(v) for k, v in bk_tests(sh0).items()}
print('BK', json.dumps(res['BK']), flush=True)
json.dump(res, open(f'{OUT}/pi_remedies.json', 'w'), indent=1)
