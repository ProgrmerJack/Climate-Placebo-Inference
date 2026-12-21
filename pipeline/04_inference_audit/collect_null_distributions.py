"""Recompute per-window placebo estimates of the primary statistic for each case (primary variant), for figures only.
CM L (scaled), BK h6 (scaled), YH Omega172 (quantile-mapped), Krichene L (quantile-mapped). Output results/fig_data.npz.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, os, numpy as np, pandas as pd

out = {}
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)
out['cm'] = np.array([fit(e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd)[0] for _, e, c in wins])
out['cm_obs'] = fit(E0, C0)[0]
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)
out['bk'] = np.array([lp(s / s.std(ddof=1) * obs_sd, ly0, hs=(6,))[0, 0] for _, s in wins])
out['bk_obs'] = lp(sh0, ly0, hs=(6,))[0, 0]
src = open(f'{ROOT}/pipeline/03_case_studies/young_hsiang.py').read().split("cL, cN = core.omega_vec")[0]
exec(src)
cL = core.omega_vec(172)
ests = []
for w in range(EXP.shape[0]):
    Xr = F.resid_X(core.storm_X(ds, states, qmap(EXP[w])))
    ests.append(cL @ np.linalg.solve(Xr.T @ Xr, Xr.T @ F.y))
out['yh'] = np.array(ests)
out['yh_obs'] = 5.367226544703723
os.chdir(f'{LIB}')
src = open(f'{ROOT}/pipeline/03_case_studies/krichene.py').read().split("cL = np.ones(NL + 1)")[0]
exec(src)
yres = F.resid(F.y[:, None])[:, 0]


def Lk(P):
    Xr = F.resid(F.X(P))
    return np.ones(9) @ np.linalg.solve(Xr.T @ Xr, Xr.T @ yres)


out['kr'] = np.array([Lk(qmap(EXP[w])) for w in range(EXP.shape[0])])
out['kr_obs'] = Lk(P0)
np.savez(f'{RESULTS}/fig_data.npz', **out)
print({k: (v.shape if hasattr(v, 'shape') and v.ndim else float(v)) for k, v in out.items()})
