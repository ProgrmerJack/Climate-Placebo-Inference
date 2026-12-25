"""Detrending checks, added after the main results were known. El Nino (1965-2019): the main analysis removes a linear trend from every placebo window but
not from the observed series; here both are treated alike (neither detrended, or both). Global temperature (1900-1959): the main analysis detrends
neither series; here both are detrended. The 1960-2019 and
1860-2019 global-temperature samples are treated in global_temperature_identical_processing.py. Also here: world output 1960-2019 with the lags of output taken
from the years before 1960 (the study's code cuts the series to 1960-2019 first). Output results/detrending_checks.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np

res = {}
# ---- El Nino: windows of callahan_mankin.py without the linear detrending
cm = {'__file__': __file__}
exec(open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("wins, gate = [], {}")[0], cm)
gate = json.load(open(f'{RESULTS}/pi_cm.json'))['gate']
z19 = {'__file__': __file__}
exec(
    open(f'{ROOT}/pipeline/05_robustness/plan19_out_of_sample_1900_1959.py')
    .read()
    .split("wins = []\nfor m in passm")[0],
    z19,
)
pval, rate = z19['pval'], z19['rate']
t = np.arange(60)
mean0 = lambda v: v - v.mean()
line0 = lambda v: v - np.polyval(np.polyfit(t, v, 1), t)
tc = cm['stats'].t.ppf(0.975, cm['G'] - 1)
for tag, f in (('neither_detrended', mean0), ('both_detrended', line0)):
    E0, C0 = f(cm['E0']), f(cm['C0'])
    Lo, _, seo, _, _ = cm['fit'](E0, C0)
    T = []
    for m in sorted(k for k, v in gate.items() if isinstance(v, dict) and v['pass']):
        z = np.load(f'{PICTRL}/enso_{m}.npz')
        E, C = z['E'][50:], z['C'][50:]
        for i in range(0, len(E) - 59, 60):
            e, c = f(E[i : i + 60]), f(C[i : i + 60])
            T.append(cm['fit'](e / e.std(ddof=1) * E0.std(ddof=1), c / c.std(ddof=1) * C0.std(ddof=1))[0:3:2])
    T = np.array(T)
    res[f'El_Nino_1965_2019_{tag}'] = {
        'est_se': [Lo, seo],
        'n': len(T),
        'p_raw': pval(T[:, 0], Lo),
        'p_stud': pval(T[:, 0] / T[:, 1], Lo / seo),
        'FPR_cr1': rate(np.abs(T[:, 0] / T[:, 1]) > tc),
    }
# ---- global temperature 1900-1959: Berkeley Earth series and control windows, both linearly detrended (the main analysis detrends neither)
fe2, lp, x = z19['fe2'], z19['lp_hist'], z19['x']
dt = z19['detr']
sh = fe2(dt(x))
W = []
for m in z19['passm']:
    xx = np.load(f'{PICTRL}/gmst_{m}.npy')[50:]
    for i in range(0, len(xx) - 62, 63):
        s = fe2(dt(xx[i : i + 63]))
        W.append(s / s.std(ddof=1) * sh.std(ddof=1))
res['global_temperature_1900_1959_both_detrended'] = {}
for tag, recs in (
    ('primary_negative_growth', [z19['rec_neg']]),
    ('sens_recession_plus_wars', [z19['rec_neg'], z19['war']]),
    ('sens_no_recession', []),
):
    est, se, n = lp(sh, z19['lyS'], recs)
    R = np.array([lp(s, z19['lyS'], recs)[:2] for s in W])
    res['global_temperature_1900_1959_both_detrended'][tag] = {
        'est_se': [est, se],
        'n_windows': len(W),
        'p_raw': pval(R[:, 0], est),
        'p_stud': pval(R[:, 0] / R[:, 1], est / se),
        'FPR_nw': rate(np.abs(R[:, 0] / R[:, 1]) > 1.96),
    }
# ---- global temperature 1960-2019: lags of output from before 1960
bk = {'__file__': __file__}
exec(open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate': gate")[0], bk)
bk['YRS'] = np.arange(1950, 2020)
ly = bk['S'].lnrgdppc_world_pwt.reindex(bk['YRS']).values
bk['rec'] = bk['S'].recessiondates.reindex(bk['YRS']).values
pad = lambda s: np.r_[np.full(10, np.nan), s]  # no shocks before 1960
o = bk['lp'](pad(bk['sh0']), ly, (6,))[0]
T = np.array([bk['lp'](pad(s / s.std(ddof=1) * bk['obs_sd']), ly, (6,))[0] for _, s in bk['wins']])
res['global_temperature_1960_2019_output_lags_from_before_1960'] = {
    'est_se': o.tolist(),
    'n': len(T),
    'p_raw': pval(T[:, 0], o[0]),
    'p_stud': pval(T[:, 0] / T[:, 1], o[0] / o[1]),
    'FPR_nw': rate(np.abs(T[:, 0] / T[:, 1]) > 1.96),
}
json.dump(res, open(f'{RESULTS}/detrending_checks.json', 'w'), indent=1)
print(json.dumps(res, indent=0))
