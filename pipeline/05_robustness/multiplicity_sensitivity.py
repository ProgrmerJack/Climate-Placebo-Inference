"""Six-test adjustment: how much do the two tests with little power (hurricanes, five lags of local temperature) matter for the adjusted p-values?
Holm on the values used in the paper, with and without them. Added after the main results were known. Output results/multiplicity_sensitivity.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json

J = lambda f: json.load(open(f'{RESULTS}/{f}.json'))
c, b = J('plan14_cmbk'), J('plan12_bhm')['p_phys']
six = J('plan17_dense')['holm']['registered_six']


def holm(p):
    out, r = {}, 0.0
    for i, k in enumerate(sorted(p, key=p.get)):
        r = max(r, (len(p) - i) * p[k])
        out[k] = min(1.0, r)
    return out


p = {
    'CM': c['CM']['WY']['p_adj'],
    'BK': c['BK']['WY']['p_adj'],
    'BHM_S2': b['S2'],
    'BHM_S1': b['S1'],
    'YH': 0.5470085470085471,
    'KR': six['KR'] / 3,
}
assert all(abs(holm(p)[k] - six[k]) < 1e-9 for k in six), (holm(p), six)
res = {
    'inputs': p,
    'all_six': holm(p),
    'without_hurricanes': holm({k: v for k, v in p.items() if k != 'YH'}),
    'without_hurricanes_and_five_lags': holm({k: v for k, v in p.items() if k not in ('YH', 'BHM_S1')}),
}
json.dump(res, open(f'{RESULTS}/multiplicity_sensitivity.json', 'w'), indent=1)
print(res)
