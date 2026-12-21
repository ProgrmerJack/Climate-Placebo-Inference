"""Post hoc (after the 1900-1959 results were seen): El Nino historical panel - distribution of teleconnection strength, the effect evaluated at the
panel's median teleconnection, and the Peru-excluded statistic at 1.18. Output results/plan19_posthoc_teleconnection.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np

src = open(f'{ROOT}/pipeline/05_robustness/plan19_out_of_sample_1900_1959.py').read()
head = src.split(
    '# ===================================================================================== §1 global temperature'
)[0]
cm = src.split('# ===================================================================================== §2 El Nino')[
    1
].split('# inversion (linear in y)')[0]
exec(head)
exec(cm)
tcv = d.groupby('iso').tE.first().sort_values(ascending=False)
out = {'teleconnection_top5': tcv.head(5).round(3).to_dict(), 'median_tE': float(tcv.median())}
med = float(tcv.median())
cmed = np.array([med if n.startswith('et') else (1.0 if n.startswith('e') else 0.0) for n in names])


def stat(X, c):
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ (X.T @ yd)
    e = yd - X @ b
    a_ = X @ (XtXi @ c)
    s = np.bincount(gc, weights=a_ * e, minlength=G)
    return float(c @ b), float(np.sqrt(G / (G - 1) * (s @ s)))


Lo_, so_ = stat(X0, cmed)
R = np.array([stat(X, cmed) for X in Xs])
out['median_teleconnection'] = {
    'L': Lo_,
    'se': so_,
    'p_raw': pval(R[:, 0], Lo_),
    'p_stud': pval(R[:, 0] / R[:, 1], Lo_ / so_),
}
print(out, flush=True)
json.dump(out, open(f'{OUT}/plan19_posthoc_teleconnection.json', 'w'), indent=1, default=float)
