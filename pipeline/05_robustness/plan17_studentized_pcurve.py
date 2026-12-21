"""Input to plan17_projection_consequences.py: studentized test-inversion p-curve for El Niño, computed exactly as in plan12_fix (C_stud_CM).
Output results/plan17_stud_pcurve.json. Check: the accepted set must equal plan12_fix's [0.40, 1.55]."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np
from scipy import stats

OUT = f'{RESULTS}'
GRID = np.round(np.arange(-3, 6.0001, 0.05), 2)
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)
Ws = [(m_, e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd) for m_, e, c in wins]
X0 = design(E0, C0)
b0 = np.linalg.lstsq(X0, yd, rcond=None)[0]
Lo = float(cL @ b0)
pub = np.where([nm.startswith('e') for nm in names], b0, 0.0)
pub *= Lo / (pub @ cL)
gvec = X0 @ pub
fac = G / (G - 1)


def stud_lin(Xs, yv, gv, c):
    out = []
    for X in Xs:
        XtXi = np.linalg.inv(X.T @ X)
        a = X @ (XtXi @ c)
        ey = yv - X @ (XtXi @ (X.T @ yv))
        eg = gv - X @ (XtXi @ (X.T @ gv))
        out.append(
            (a @ yv, a @ gv, np.bincount(gc, weights=a * ey, minlength=G), np.bincount(gc, weights=a * eg, minlength=G))
        )
    return out


W = stud_lin((design(e, c) for _, e, c in Ws), yd, gvec, cL)
Wo = stud_lin([X0], yd, gvec, cL)[0]
p = []
for m in GRID:

    def t(w):
        est = w[0] - m * w[1]
        s_ = w[2] - m * w[3]
        return est / np.sqrt(fac * (s_ @ s_))

    to = t(Wo)
    T = np.array([t(w) for w in W])
    p.append((1 + np.sum(np.abs(T) >= abs(to) - 1e-12)) / (len(T) + 1))
p = np.array(p)
acc = GRID[p > 0.05]
res = {
    'p_curve': p.tolist(),
    'lo': float(acc.min()),
    'hi': float(acc.max()),
    'p_at_0': float(p[np.argmin(np.abs(GRID))]),
    'p_at_1': float(p[np.argmin(np.abs(GRID - 1))]),
    'matches_plan12_fix': bool(abs(acc.min() - 0.40) < 1e-9 and abs(acc.max() - 1.55) < 1e-9),
}
print({k: v for k, v in res.items() if k != 'p_curve'}, flush=True)
json.dump(res, open(f'{OUT}/plan17_stud_pcurve.json', 'w'), indent=1)
