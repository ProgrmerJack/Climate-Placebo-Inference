"""Case CM: physics-generated placebo ENSO (CMIP6 piControl) applied to Callahan & Mankin's main model.
Outputs results/pi_cm.json."""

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
R = f'{RAW}/callahan_mankin/'
panel = pd.read_csv(R + 'Panel/ENSO_Growth_Panel_1960-2019.csv').sort_values(['iso', 'year'])
true = panel.groupby('year')[['e', 'c']].first()
E0, C0 = true.e.values, true.c.values
NL, TP = 5, 1.18
d = panel[
    (panel.gr_pwt_frac < 0.18)
    & (panel.gr_pwt_frac > -0.18)
    & panel.t_p_corr_running_e.notna()
    & (panel.year >= 1965)
    & panel.gr_pwt_frac.notna()
].copy()
g = d.iso.values
pos = d.year.values - 1960
tE = d.t_p_corr_running_e.values
tC = d.t_p_corr_running_c.values
gc = pd.Categorical(g).codes
G = gc.max() + 1
dm = lambda M: M - pd.DataFrame(M).groupby(g).transform('mean').values
names = [f'{v}{l}' for l in range(NL + 1) for v in ('e', 'et', 'c', 'ct')]
cL = np.array([TP if n.startswith('et') else (1.0 if n.startswith('e') else 0.0) for n in names])
cN = np.array([cL[i] if names[i] in ('e0', 'et0') else 0.0 for i in range(len(names))])


def design(E, C):
    cols = []
    for l in range(NL + 1):
        e = E[pos - l]
        c = C[pos - l]
        cols += [e, e * tE, c, c * tC]
    return dm(np.column_stack(cols))


yd = dm(d.gr_pwt_frac.values[:, None])[:, 0]


def fit(E, C, yy=yd):
    X = design(E, C)
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ (X.T @ yy)
    e = yy - X @ b
    aL = X @ (XtXi @ cL)
    s = np.bincount(gc, weights=aL * e, minlength=G)
    se = np.sqrt(G / (G - 1) * (s @ s))
    return float(cL @ b), float(cN @ b), float(se), X, XtXi


# ---- placebo windows with fidelity criterion
obsE_sd, obsC_sd = E0.std(ddof=1), C0.std(ddof=1)
r1_obs = np.corrcoef(E0[:-1], E0[1:])[0, 1]


def peak_period(x):
    f = np.fft.rfftfreq(len(x))
    P = np.abs(np.fft.rfft(x - x.mean())) ** 2
    k = 1 + np.argmax(P[1:])
    return 1 / f[k]


wins, gate = [], {}
for fn in sorted(glob.glob(f'{PICTRL}/enso_*.npz')):
    m = os.path.basename(fn)[5:-4]
    z = np.load(fn)
    E, C = z['E'][50:], z['C'][50:]
    if len(E) < 60:
        gate[m] = 'too short'
        continue
    r1 = np.corrcoef(E[:-1], E[1:])[0, 1]
    # spectral peak from a smoothed periodogram (average over non-overlapping 60-y segments)
    segs = [E[i : i + 60] for i in range(0, len(E) - 59, 60)]
    f = np.fft.rfftfreq(60)
    P = np.mean([np.abs(np.fft.rfft(s - s.mean())) ** 2 for s in segs], 0)
    pk = 1 / f[1 + np.argmax(P[1:])]
    ok = abs(r1 - r1_obs) <= 0.3 and 2 <= pk <= 8
    gate[m] = {'r1': float(r1), 'peak_period': float(pk), 'pass': bool(ok), 'years': int(len(E))}
    if not ok:
        continue
    for i in range(0, len(E) - 59, 60):
        e, c = E[i : i + 60].copy(), C[i : i + 60].copy()
        t = np.arange(60)
        e -= np.polyval(np.polyfit(t, e, 1), t)
        c -= np.polyval(np.polyfit(t, c, 1), t)
        wins.append((m, e, c))
print(
    'models passing',
    sum(1 for v in gate.values() if isinstance(v, dict) and v['pass']),
    'windows',
    len(wins),
    flush=True,
)
res = {'gate': gate, 'r1_obs': float(r1_obs), 'n_windows': len(wins)}
Lo, No, seo, _, _ = fit(E0, C0)
res['obs'] = {'L': Lo, 'N': No, 'se_cr1': seo, 'their_boot_sd': 0.008839}
for scaled in (True, False):
    T = []
    for m, e, c in wins:
        if scaled:
            e = e / e.std(ddof=1) * obsE_sd
            c = c / c.std(ddof=1) * obsC_sd
        L, N, se, _, _ = fit(e, c)
        T.append((m, L, N, se))
    Ls = np.array([t[1] for t in T])
    Ns = np.array([t[2] for t in T])
    ses = np.array([t[3] for t in T])
    rej = np.abs(Ls / ses) > stats.t.ppf(0.975, G - 1)
    k = int(rej.sum())
    n = len(rej)
    ci = stats.beta.ppf([0.025, 0.975], [k, k + 1], [n - k + 1, n - k]) if 0 < k < n else [0, 1]
    pL = (1 + np.sum(np.abs(Ls) >= abs(Lo))) / (n + 1)
    pN = (1 + np.sum(np.abs(Ns) >= abs(No))) / (n + 1)
    models = sorted(set(t[0] for t in T))
    loo = [
        (1 + np.sum(np.abs(Ls[[t[0] != mm for t in T]]) >= abs(Lo))) / (1 + sum(t[0] != mm for t in T)) for mm in models
    ]
    fpr_by_model = {mm: float(rej[[t[0] == mm for t in T]].mean()) for mm in models}
    res['scaled' if scaled else 'unscaled'] = {
        'FPR': k / n,
        'FPR_CI': [float(ci[0]), float(ci[1])],
        'n': n,
        'p_phys_L': float(pL),
        'p_phys_N': float(pN),
        'sd_L': float(Ls.std(ddof=1)),
        'ratio_sd_to_cr1': float(Ls.std(ddof=1) / seo),
        'ratio_sd_to_boot': float(Ls.std(ddof=1) / 0.008839),
        'p_L_leave_one_model_out': [float(min(loo)), float(max(loo))],
        'FPR_by_model': fpr_by_model,
    }
    print(
        'scaled' if scaled else 'unscaled',
        {k2: v for k2, v in res['scaled' if scaled else 'unscaled'].items() if k2 != 'FPR_by_model'},
        flush=True,
    )
    if scaled:
        # power and Type-M/S: published profile planted through the real outcome with placebo truth windows
        X0 = design(E0, C0)
        b0 = np.linalg.lstsq(X0, yd, rcond=None)[0]
        pub = np.where([nm.startswith('e') for nm in names], b0, 0.0)
        pub *= Lo / (pub @ cL)
        A = []
        for m, e, c in wins:
            e2 = e / e.std(ddof=1) * obsE_sd
            c2 = c / c.std(ddof=1) * obsC_sd
            X = design(e2, c2)
            A.append(X @ np.linalg.solve(X.T @ X, cL))
        A = np.array(A)
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 1])))
        idx = rng.choice(len(wins), size=min(100, len(wins)), replace=False)
        pw = {}
        for mult in (1, 2):
            rej2, Tt = [], []
            for j in idx:
                m, e, c = wins[j]
                e2 = e / e.std(ddof=1) * obsE_sd
                c2 = c / c.std(ddof=1) * obsC_sd
                ypl = yd + design(e2, c2) @ (pub * mult)
                Tall = A @ ypl
                tt = Tall[j]
                others = np.delete(Tall, j)
                rej2.append((1 + np.sum(np.abs(others) >= abs(tt))) / len(Tall) <= 0.05)
                Tt.append(tt)
            rj = np.array(rej2)
            Tt = np.array(Tt)
            pw[f'{mult}x'] = {
                'power': float(rj.mean()),
                'typeM': float(np.mean(np.abs(Tt[rj])) / abs(Lo * mult)) if rj.any() else None,
                'typeS': float(np.mean(np.sign(Tt[rj]) != np.sign(Lo))) if rj.any() else None,
            }
        res['power'] = pw
        print('power', pw, flush=True)
# PC-B: real global temperature anomaly vs real DJF E (same year), physics null from placebo E
bkd = pd.read_stata(f'{RAW}/bilal_kanzig/micc_pwt_ts.dta').set_index('year')
bkd.index = bkd.index.astype(int)
gt = bkd.gtmp_bkly_aw.reindex(range(1960, 2020)).values
tt = np.arange(60)
gt = gt - np.polyval(np.polyfit(tt, gt, 1), tt)
slope = lambda e: np.polyfit(e, gt, 1)[0]
so = slope(E0)
sp = np.array([slope(e / e.std(ddof=1) * obsE_sd) for _, e, _ in wins])
res['PC_B'] = {'obs_slope': float(so), 'p_phys': float((1 + np.sum(np.abs(sp) >= abs(so))) / (len(sp) + 1))}
print('PC_B', res['PC_B'])
json.dump(res, open(f'{OUT}/pi_cm.json', 'w'), indent=1)
