"""Reproduction check for Burke, Hsiang & Miguel (2015): cumulative effects at 25 C against their Table S2."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np, sys

sys.path.insert(0, f'{LIB}')
from bhm_common import *

t0 = D.UDel_temp_popweight.values
out = {}
pub = {0: (-0.0116, 0.0034), 1: (-0.0068, 0.0042), 3: (-0.0101, 0.0062), 5: (-0.0085, 0.0072)}
for J in (0, 1, 3, 5):
    s = Spec(J)
    b, V, X, e = s.fit(t0)
    est, se, t, p = s.ttest(b, V, s.c_cum(25.0))
    F, pF = s.Ftest(b, V, s.R_joint())
    out[J] = {
        'N': s.N,
        'G': int(s.G),
        'b_temp': float(b[0]),
        'b_temp2': float(b[1]),
        'se_temp': float(np.sqrt(V[0, 0])),
        'cum25': float(est),
        'se25': float(se),
        'pub25': pub[J],
        'dev_pt': float(est / pub[J][0] - 1),
        'dev_se': float(se / pub[J][1] - 1),
        'F_joint': float(F),
        'p_joint': float(pF),
    }
    print(J, out[J], flush=True)
out['gate_pass'] = bool(
    all(
        abs(out[J]['cum25'] - pub[J][0]) <= max(0.02 * abs(pub[J][0]), 0.00005)
        and abs(out[J]['se25'] / pub[J][1] - 1) <= 0.05 + 0.00005 / pub[J][1]
        for J in (0, 5)
    )
)
print('reproduction criterion met', out['gate_pass'])
json.dump(out, open(f'{RESULTS}/bhm_repro.json', 'w'), indent=1)
