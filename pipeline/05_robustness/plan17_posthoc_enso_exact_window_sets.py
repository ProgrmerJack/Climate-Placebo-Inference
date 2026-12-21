"""Post hoc (2026-12-17): exact p-values for El Niño on each of the six non-overlapping window sets (each is an exact
randomization test, unlike the pooled overlapping set), with Westfall-Young per set and the six-test Holm value per set
(other designs as in the main analysis). Output results/plan17_exact_offsets.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np

src = open(f'{ROOT}/pipeline/05_robustness/plan17_fidelity_matching_resolution.py').read()
exec(src.split('res = {}')[0])  # pval, wy
z = np.load(f'{RESULTS}/plan17_cm_dense_draws.npz')
L, S, offs, Lo, so = z['L'], z['S'], z['offs'], float(z['Lo']), float(z['so'])
R = f'{RESULTS}/'
b12 = json.load(open(R + 'plan12_bhm.json'))['p_phys']
yh = json.load(open(R + 'pi_yh.json'))['mapped']['L']['p_phys']
kr = json.load(open(R + 'plan14_kr.json'))['WY']['p_adj']
bk = json.load(open(R + 'plan14_cmbk.json'))['BK']['WY']['p_adj']


def holm(ps):
    order = sorted(ps, key=lambda k: ps[k])
    out = {}
    run = 0
    for i, k in enumerate(order):
        run = max(run, min(1.0, (len(ps) - i) * ps[k]))
        out[k] = run
    return out


res = {'sets': []}
for o in range(6):
    m = offs == o
    w = wy(L[m], S[m], Lo, so)[0]
    h = holm({'CM': w, 'BK': bk, 'BHM_S2': b12['S2'], 'KR': kr, 'BHM_S1': b12['S1'], 'YH': yh})
    res['sets'].append(
        {'offset': o, 'n': int(m.sum()), 'p_raw': pval(L[m], Lo), 'p_stud': pval(S[m], so), 'WY': w, 'holm_CM': h['CM']}
    )
for k in ('p_raw', 'p_stud', 'WY', 'holm_CM'):
    v = [s[k] for s in res['sets']]
    res[k + '_range'] = [min(v), max(v)]
    res[k + '_median'] = float(np.median(v))
print(json.dumps({k: v for k, v in res.items() if k != 'sets'}, indent=0))
[print(s) for s in res['sets']]
json.dump(res, open(R + 'plan17_exact_offsets.json', 'w'), indent=1)
