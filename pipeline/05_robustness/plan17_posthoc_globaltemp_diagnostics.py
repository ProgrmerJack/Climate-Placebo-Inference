"""Correction to the climate matching: BK observed-shock diagnostics computed exactly as on placebo windows
(63-year 1957-2019 global temperature, same window processing, FE2 filter), i.e. identically on the observed record and the placebos.
The first implementation used the package's shock for the observed diagnostics. Output results/plan17_posthoc_bk.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np, pandas as pd
from scipy import stats

src = open(f'{ROOT}/pipeline/05_robustness/plan17_fidelity_matching_resolution.py').read()
head = src.split('res = {}')[0]
exec(head)  # helpers: pval, rate, matched, ar, skew, ...
bk = src.split('# =========================================================== BK')[1].split('res[\'BK\'] = {')[0]
OUT = f'{RESULTS}'
exec(bk)  # rows, Tb, Ts, O6, S6, Dg, dobs (package shock), bk_stats
x = S.gtmp_bkly_aw.reindex(np.arange(1957, 2020)).values
so2 = fe2(gmst_window(x))
d2 = np.array([ar(so2), ar(so2, 2), skew(so2), float(stats.kurtosis(so2))])
res = {
    'corr_identical_vs_package_shock': float(np.corrcoef(so2, sh0)[0, 1]),
    'obs_diag_package': dobs.tolist(),
    'obs_diag_identical': d2.tolist(),
    'obs_pct_identical': [float(np.mean(Dg[:, j] <= d2[j])) for j in range(4)],
}
res['matched_identical'] = matched(Dg, d2, bk_stats)
print({k: v for k, v in res.items() if k != 'matched_identical'})
print(
    {
        k: {kk: vv for kk, vv in v.items() if kk in ('p_raw', 'p_stud', 'FPR_nw', 'n', 'ESS', 'feasible')}
        for k, v in res['matched_identical'].items()
        if k in ('nearest20', 'nearest10', 'entropy_balance')
    }
)
print(
    'one-at-a-time',
    {
        j: (round(o['p_raw'], 4), round(o['p_stud'], 4))
        for j, o in res['matched_identical']['one_at_a_time_nearest20'].items()
    },
)
json.dump(res, open(f'{OUT}/plan17_posthoc_bk.json', 'w'), indent=1, default=float)
