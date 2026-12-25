"""(a) Local-temperature panel (BHM): share of simulated climates in which the joint test is significant for at least one lag length;
(b) post hoc: global temperature (BK), observed climates before the outcome period from the study's own NOAA series (micc_bu_ts.dta gtmp_noaa_aw,
1857-1949), processed like the Berkeley Earth series in studentized_negcontrols_multiplicity.py.
Output results/posthoc_v3.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, sys, numpy as np, pandas as pd
from scipy import stats

OUT = f'{RESULTS}'


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


def pval(T, to):
    T = np.asarray(T)
    return float((1 + np.sum(np.abs(T) >= abs(to) - 1e-12)) / (len(T) + 1))


res = {}
# (b) BK NOAA
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)
sh = [s / s.std(ddof=1) * obs_sd for _, s in wins]
Bm = np.array([lp(s, ly0, hs=(6,))[0] for s in sh])
T6 = Bm[:, 0] / Bm[:, 1]
U = pd.read_stata(f'{RAW}/bilal_kanzig/micc_bu_ts.dta')
U.year = U.year.astype(int)
noaa = U.set_index('year').gtmp_noaa_aw.dropna()
bkly = pd.read_stata(f'{RAW}/bilal_kanzig/micc_pwt_ts.dta')
bkly.year = bkly.year.astype(int)
bkly = bkly.set_index('year').gtmp_bkly_aw
neg = []
for y0 in range(int(noaa.index.min()), 1950 - 62):
    x = noaa.loc[y0 : y0 + 62].values
    if len(x) != 63:
        continue
    s = fe2(gmst_window(x))
    s = s / s.std(ddof=1) * obs_sd
    r = lp(s, ly0, hs=(6,))[0]
    neg.append(
        {
            'start': y0,
            'rej_nw': bool(abs(r[0] / r[1]) > 1.96),
            'p_raw': pval(Bm[:, 0], r[0]),
            'p_stud': pval(T6, r[0] / r[1]),
        }
    )
nd = pd.DataFrame(neg)
res['BK_NOAA_negctl_posthoc'] = {
    'corr_noaa_vs_bkly_1950_2021': float(pd.concat([noaa, bkly], axis=1).dropna().corr().iloc[0, 1]),
    'n_windows': len(nd),
    'starts': [int(nd.start.min()), int(nd.start.max())],
    'FPR_nw': float(nd.rej_nw.mean()),
    'share_p_raw_le05': float((nd.p_raw <= 0.05).mean()),
    'share_p_stud_le05': float((nd.p_stud <= 0.05).mean()),
    'mean_p_raw': float(nd.p_raw.mean()),
    'mean_p_stud': float(nd.p_stud.mean()),
}
print(res, flush=True)
# (a) BHM familywise any J
sys.path.insert(0, f'{LIB}')
src = open(f'{ROOT}/pipeline/04_inference_audit/burke_hsiang_miguel_placebo.py').read().split("res = {'n_windows'")[0]
exec(src)
specs = {J: Spec(J) for J in (0, 1, 3, 5)}
anyrej = []
for w in wins:
    r_ = False
    for J, s in specs.items():
        b, V, X, e = s.fit(w)
        r_ |= s.Ftest(b, V, s.R_joint())[1] < 0.05
    anyrej.append(r_)
k = int(np.sum(anyrej))
n = len(anyrej)
res['BHM_familywise_anyJ'] = {
    'FPR': k / n,
    'CI': ci(k, n),
    'n': n,
    'note': 'share of simulated climates in which the joint test is significant for at least one lag length (0, 1, 3 or 5)',
}
print(res['BHM_familywise_anyJ'], flush=True)
json.dump(res, open(f'{OUT}/posthoc_v3.json', 'w'), indent=1, default=float)
