"""Out-of-sample tests of the
global-temperature 6-year response (Bilal & Kanzig) and El Nino's five-year cumulative effect (Callahan & Mankin) on
independent historical data, shocks 1900-1959 and outcomes no later than 1959, against the control-run nulls of the main analysis.
Output results/plan19_outofsample.json."""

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
MPD = f'{RAW}/historical/mpd2023_web.xlsx'
BE = f'{RAW}/observations/BerkeleyEarth_Land_and_Ocean_summary.txt'
RECON = f'{DERIVED}/enso_reconstruction/enso_recon_1871_2019.csv'
CMP = f'{RAW}/callahan_mankin/Panel/ENSO_Growth_Panel_1960-2019.csv'
IRF = f'{RAW}/bilal_kanzig/gshock_tsS.tab'
C35 = 'ARG AUS AUT BEL BOL BRA CAN CHE CHL COL DEU DNK ESP FIN FRA GBR GRC IND ISL ITA JPN LBR LKA MEX NLD NOR NZL PER PRT ROU RUS SWE URY USA VEN'.split()
GRID = np.round(np.arange(-3, 6.0001, 0.05), 2)


def pval(T, to):
    T = np.asarray(T)
    return float((1 + np.sum(np.abs(T) >= abs(to) - 1e-12)) / (len(T) + 1))


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


def rate(rej):
    rej = np.asarray(rej, bool)
    k = int(rej.sum())
    return {'FPR': k / len(rej), 'CI': ci(k, len(rej)), 'n': int(len(rej))}


def calset(p):
    acc = GRID[p > 0.05]
    return {
        'lo': float(acc.min()) if len(acc) else None,
        'hi': float(acc.max()) if len(acc) else None,
        'contains_0': bool(p[np.argmin(np.abs(GRID))] > 0.05),
        'contains_1': bool(p[np.argmin(np.abs(GRID - 1))] > 0.05),
        'p_at_0': float(p[np.argmin(np.abs(GRID))]),
        'p_at_1': float(p[np.argmin(np.abs(GRID - 1))]),
    }


def detr(x):
    t = np.arange(len(x))
    return x - np.polyval(np.polyfit(t, x, 1), t)


def fe2(x):
    X = np.column_stack([x[1:-2], x[:-3], np.ones(len(x) - 3)])
    y = x[3:]
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


mpd = pd.read_excel(MPD, 'Full data')
mpd = mpd[mpd.countrycode.isin(C35) & (mpd.year >= 1890) & (mpd.year <= 2019)]
gp = mpd.pivot(index='year', columns='countrycode', values='gdppc')
pp = mpd.pivot(index='year', columns='countrycode', values='pop')
assert gp.loc[1895:2019].notna().all().all(), 'MPD gdppc gaps'
# population has gaps for ISL, LBR, ROU, RUS (and 1895-1899 for ARG, BOL, COL, PER);
# the aggregate output series uses the countries with complete population 1900-1959; the El Nino panel keeps all 35.
CAGG = [c for c in C35 if pp.loc[1900:1959, c].notna().all()]
res = {'countries': C35}
# ===================================================================================== §1 global temperature
YH = np.arange(1897, 1960)  # 63 years: shocks 1900-1959
agg = (gp[CAGG] * pp[CAGG]).sum(1) / pp[CAGG].sum(1)
ly = 100 * np.log(agg.reindex(YH).values)  # x100 as the original series (units correction, made after first results)
res['aggregate_countries'] = CAGG
a = np.loadtxt(BE, comments='%')
be = pd.Series(a[:, 1], index=a[:, 0].astype(int))
x = be.reindex(YH).values
assert np.isfinite(x).all()
sh = fe2(gmst_window(x))  # 60 shocks, 1900..1959
YS = YH[3:]
lyS = ly[3:]
lyfull = pd.Series(ly, index=YH)
dy = lyfull.diff()
growth = dy.reindex(YS).values
rec_neg = (growth < 0).astype(float)
war = np.isin(YS, list(range(1914, 1919)) + list(range(1939, 1946))).astype(float)


def lp_hist(shock, ly_s, recs, h=6):
    """replica of the original LP (lpn) on the historical years YS; outcomes no later than 1959 (t + h <= 1959)."""
    n_ = len(YS)
    s = np.asarray(shock, float)
    L = np.asarray(ly_s, float)
    sh_ = lambda v, k: np.r_[np.full(k, np.nan), v[: n_ - k]] if k > 0 else np.r_[v[-k:], np.full(-k, np.nan)]
    dyv = np.r_[np.nan, np.diff(L)]  # as the original: in-sample differences only
    Y = sh_(L, -h) - sh_(L, 1)
    tr = (YS - YS[0] + 1).astype(float)
    cols = [s, sh_(s, 1), sh_(s, 2), sh_(dyv, 1), sh_(dyv, 2)]
    for r in recs:
        cols += [r, sh_(r, 1), sh_(r, 2)]
    X = np.column_stack(cols + [tr])
    ok = np.isfinite(Y) & np.isfinite(X).all(1) & (YS + h <= 1959)
    Xv = np.column_stack([X[ok], np.ones(ok.sum())])
    keep = np.abs(Xv).sum(0) > 0
    Xv = Xv[:, keep]
    yv = Y[ok]
    b = np.linalg.lstsq(Xv, yv, rcond=None)[0]
    e = yv - Xv @ b
    XtXi = np.linalg.pinv(Xv.T @ Xv)
    u = Xv * e[:, None]
    Sm = u.T @ u
    for j in range(1, 5):
        Gm = u[j:].T @ u[:-j]
        Sm += (1 - j / 5) * (Gm + Gm.T)
    V = XtXi @ Sm @ XtXi * len(yv) / (len(yv) - Xv.shape[1])
    return float(b[0]), float(np.sqrt(V[0, 0])), int(len(yv))


lyS_series = lyS
gate = json.load(open(f'{OUT}/pi_bk.json'))['gate']
passm = sorted(m for m, v in gate.items() if isinstance(v, dict) and v['pass'])
wins = []
for m in passm:
    xx = np.load(f'{PICTRL}/gmst_{m}.npy')[50:]
    for i in range(0, len(xx) - 62, 63):
        wins.append((m, fe2(gmst_window(xx[i : i + 63]))))
sd_h = sh.std(ddof=1)
W = [s / s.std(ddof=1) * sd_h for _, s in wins]
irf = pd.read_csv(IRF, sep='\t').blnrgdppc_world_pwt.values
gobs = np.array([sum(irf[min(t - tau, 10)] * sh[tau] for tau in range(t + 1)) for t in range(len(sh))])
BK = {'n_windows': len(W), 'irf6': float(irf[6]), 'n_obs_lp': None}
for tag, recs in (
    ('primary_negative_growth', [rec_neg]),
    ('sens_recession_plus_wars', [rec_neg, war]),
    ('sens_no_recession', []),
):
    est, se, nobs = lp_hist(sh, lyS, recs)
    R = np.array([lp_hist(s, lyS, recs)[:2] for s in W])
    Tr, Ts = R[:, 0], R[:, 0] / R[:, 1]
    o = {
        'est_h6': est,
        'se_nw': se,
        't_nw': est / se,
        'n_obs': nobs,
        'ratio_to_published_irf6': est / irf[6],
        'p_raw': pval(Tr, est),
        'p_stud': pval(Ts, est / se),
        'FPR_nw': rate(np.abs(Ts) > 1.96),
    }
    if tag == 'primary_negative_growth':
        praw, pstu = [], []
        for mm in GRID:
            ym = lyS - mm * gobs
            to = lp_hist(sh, ym, recs)
            Rm = np.array([lp_hist(s, ym, recs)[:2] for s in W])
            praw.append(pval(Rm[:, 0], to[0]))
            pstu.append(pval(Rm[:, 0] / Rm[:, 1], to[0] / to[1]))
        o['calibrated_raw'] = calset(np.array(praw))
        o['calibrated_stud'] = calset(np.array(pstu))
        st = o['calibrated_stud']
        o['reading'] = (
            'out-of-sample support'
            if (o['p_stud'] <= 0.05 and np.sign(est) == np.sign(irf[6]))
            else 'out-of-sample contradiction' if not st['contains_1'] else 'inconclusive'
        )
    BK[tag] = o
    print('BK', tag, {k: v for k, v in o.items() if k not in ('FPR_nw',)}, flush=True)
res['BK'] = BK
json.dump(res, open(f'{OUT}/plan19_outofsample.json', 'w'), indent=1, default=float)
# ===================================================================================== §2 El Nino
rc = pd.read_csv(RECON, index_col=0)
Eh = rc.E_mapped
Ch = rc.C_mapped
panel = pd.read_csv(CMP)
tc = panel.groupby('iso')[['t_p_corr_running_e', 't_p_corr_running_c']].mean()
cty = [c for c in C35 if c in tc.index and np.isfinite(tc.loc[c]).all()]
rows = []
for c in cty:
    g = gp[c]
    for yv in range(1905, 1960):
        gr = g.loc[yv] / g.loc[yv - 1] - 1
        if np.isfinite(gr) and abs(gr) < 0.18:
            rows.append((c, yv, gr, tc.loc[c, 't_p_corr_running_e'], tc.loc[c, 't_p_corr_running_c']))
d = pd.DataFrame(rows, columns=['iso', 'year', 'gr', 'tE', 'tC'])
NL, TP = 5, 1.18
g_ = d.iso.values
pos = d.year.values - 1900
tE = d.tE.values
tC = d.tC.values
gc = pd.Categorical(g_).codes
G = gc.max() + 1
dm = lambda M: M - pd.DataFrame(M).groupby(g_).transform('mean').values
names = [f'{v}{l}' for l in range(NL + 1) for v in ('e', 'et', 'c', 'ct')]
cL = np.array([TP if n.startswith('et') else (1.0 if n.startswith('e') else 0.0) for n in names])


def design(E, C):  # E, C: arrays for years 1900..1959
    cols = []
    for l in range(NL + 1):
        e = E[pos - l]
        c = C[pos - l]
        cols += [e, e * tE, c, c * tC]
    return dm(np.column_stack(cols))


yd = dm(d.gr.values[:, None])[:, 0]


def fit(X, yy=yd):
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ (X.T @ yy)
    e = yy - X @ b
    a_ = X @ (XtXi @ cL)
    s = np.bincount(gc, weights=a_ * e, minlength=G)
    return float(cL @ b), float(np.sqrt(G / (G - 1) * (s @ s))), b


E0 = Eh.reindex(range(1900, 1960)).values
C0 = Ch.reindex(range(1900, 1960)).values
assert np.isfinite(E0).all() and np.isfinite(C0).all()
X0 = design(E0, C0)
Lh, seh, bh = fit(X0)
pub = json.load(open(f'{OUT}/plan12_BC.json'))['C_CM']
Lpub = pub['Lo']
# published response (1960-2019 coefficients, E terms only), as in horizons_calibrated_intervals.py
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("wins, gate = [], {}")[0]
ns = {'__file__': f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py'}
exec(src, ns)
X60 = ns['design'](ns['E0'], ns['C0'])
b60 = np.linalg.lstsq(X60, ns['yd'], rcond=None)[0]
pubc = np.where([nm.startswith('e') for nm in names], b60, 0.0)
pubc *= Lpub / (pubc @ cL)
ghist = X0 @ pubc
gateE = json.load(open(f'{OUT}/pi_cm.json'))['gate']
passE = sorted(m for m, v in gateE.items() if isinstance(v, dict) and v['pass'])
sdE, sdC = E0.std(ddof=1), C0.std(ddof=1)
WE = []
for m in passE:
    z = np.load(f'{PICTRL}/enso_{m}.npz')
    E, C = z['E'][50:], z['C'][50:]
    for i in range(0, len(E) - 59, 60):
        e, c = detr(E[i : i + 60].copy()), detr(C[i : i + 60].copy())
        WE.append((e / e.std(ddof=1) * sdE, c / c.std(ddof=1) * sdC))
Xs = [design(e, c) for e, c in WE]
Rr = np.array([fit(X)[:2] for X in Xs])
Tr, Ts = Rr[:, 0], Rr[:, 0] / Rr[:, 1]
tcrit = stats.t.ppf(0.975, G - 1)
CM = {
    'n_countries': int(G),
    'n_obs': int(len(d)),
    'n_windows': len(Xs),
    'L_hist': Lh,
    'se_cr1': seh,
    't_cr1': Lh / seh,
    'L_pub': Lpub,
    'ratio_to_published': Lh / Lpub,
    'p_raw': pval(Tr, Lh),
    'p_stud': pval(Ts, Lh / seh),
    'FPR_cr1': rate(np.abs(Ts) > tcrit),
}


# inversion (linear in y): raw T_j(m) = A_j(y - m g); studentized with cluster scores
def stud_parts(X):
    XtXi = np.linalg.inv(X.T @ X)
    a_ = X @ (XtXi @ cL)
    ey = yd - X @ (XtXi @ (X.T @ yd))
    eg = ghist - X @ (XtXi @ (X.T @ ghist))
    return (
        a_ @ yd,
        a_ @ ghist,
        np.bincount(gc, weights=a_ * ey, minlength=G),
        np.bincount(gc, weights=a_ * eg, minlength=G),
    )


P = [stud_parts(X) for X in Xs]
Po = stud_parts(X0)
fac = G / (G - 1)
praw, pstu = [], []
for mm in GRID:
    to = Po[0] - mm * Po[1]
    T = np.array([p_[0] - mm * p_[1] for p_ in P])
    praw.append(pval(T, to))
    ts = lambda p_: (p_[0] - mm * p_[1]) / np.sqrt(fac * ((p_[2] - mm * p_[3]) @ (p_[2] - mm * p_[3])))
    pstu.append(pval(np.array([ts(p_) for p_ in P]), ts(Po)))
CM['calibrated_raw'] = calset(np.array(praw))
CM['calibrated_stud'] = calset(np.array(pstu))
st = CM['calibrated_stud']
CM['reading'] = (
    'out-of-sample support'
    if (CM['p_stud'] <= 0.05 and np.sign(Lh) == np.sign(Lpub))
    else 'out-of-sample contradiction' if not st['contains_1'] else 'inconclusive'
)
res['CM'] = CM
print('CM', {k: v for k, v in CM.items() if k != 'FPR_cr1'}, CM['FPR_cr1'], flush=True)


# ===================================================================================== §3 Fisher combination (secondary)
def fisher(p1, p2):
    return float(stats.chi2.sf(-2 * (np.log(p1) + np.log(p2)), 4))


_p13 = json.load(open(f'{OUT}/plan13.json'))
pB, pC = _p13['BK']['p_stud_h6'], _p13['CM']['p_stud_scaled']
res['combination'] = {
    'BK': {
        'p_outcome_period_stud': pB,
        'p_hist_stud': BK['primary_negative_growth']['p_stud'],
        'fisher': fisher(pB, BK['primary_negative_growth']['p_stud']),
    },
    'CM': {'p_outcome_period_stud': pC, 'p_hist_stud': CM['p_stud'], 'fisher': fisher(pC, CM['p_stud'])},
}
print('combination', res['combination'], flush=True)
json.dump(res, open(f'{OUT}/plan19_outofsample.json', 'w'), indent=1, default=float)
