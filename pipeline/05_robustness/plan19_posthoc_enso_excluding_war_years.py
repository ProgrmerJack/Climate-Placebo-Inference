"""Post hoc (2026-12-17, after the 1900-1959 results were seen): El Nino out-of-sample test excluding world-war outcome years (1914-1918, 1939-1945).
Output results/plan19_posthoc_cm_wars.json."""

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
# §2 El Nino, war years excluded

rc = pd.read_csv(RECON, index_col=0)
Eh = rc.E_mapped
Ch = rc.C_mapped
panel = pd.read_csv(CMP)
tc = panel.groupby('iso')[['t_p_corr_running_e', 't_p_corr_running_c']].mean()
cty = [c for c in C35 if c in tc.index and np.isfinite(tc.loc[c]).all()]
rows = []
for c in cty:
    g = gp[c]
    for yv in [y for y in range(1905, 1960) if not (1914 <= y <= 1918 or 1939 <= y <= 1945)]:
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
res['CM_excl_war_years'] = CM
print('CM', {k: v for k, v in CM.items() if k != 'FPR_cr1'}, CM['FPR_cr1'], flush=True)
json.dump(res, open(f'{OUT}/plan19_posthoc_cm_wars.json', 'w'), indent=1, default=float)
