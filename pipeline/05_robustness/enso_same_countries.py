"""El Nino: is the missing effect in 1905-1959 due to the choice of countries? The published specification for 1965-2019 is re-estimated on the 35
countries of the historical test, against the same control-run windows, at Peru's teleconnection (1.18) and at the panel's median (0.46). Added after
the 1900-1959 results were known. Output results/enso_same_countries.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np, pandas as pd

src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)  # panel, design, wins, E0, C0, ...
C35 = json.load(open(f'{RESULTS}/plan19_outofsample.json'))['countries']
MED = json.load(open(f'{RESULTS}/plan19_posthoc_teleconnection.json'))['median_tE']
pval = lambda T, o: float((1 + np.sum(np.abs(T) >= abs(o) - 1e-12)) / (len(T) + 1))
full = d
res = {}
sc = lambda e, c: (e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd)
for tag, keep in (('all_countries', full.iso == full.iso), ('same_35_countries', full.iso.isin(C35))):
    d = full[keep]
    g = d.iso.values
    pos = d.year.values - 1960
    tE = d.t_p_corr_running_e.values
    tC = d.t_p_corr_running_c.values
    gc = pd.Categorical(g).codes
    G = int(gc.max()) + 1
    yd = dm(d.gr_pwt_frac.values[:, None])[:, 0]
    o = {'n_countries': G, 'n_obs': int(len(d))}
    X0 = design(E0, C0)
    Xs = [design(*sc(e, c)) for _, e, c in wins]
    for lab, tele in (('at_Peru', TP), ('at_median', MED)):
        cL = np.array([tele if n.startswith('et') else (1.0 if n.startswith('e') else 0.0) for n in names])

        def est(X):
            XtXi = np.linalg.inv(X.T @ X)
            b = XtXi @ (X.T @ yd)
            a = X @ (XtXi @ cL)
            s = np.bincount(gc, weights=a * (yd - X @ b), minlength=G)
            return float(cL @ b), float(np.sqrt(G / (G - 1) * (s @ s)))

        L, se = est(X0)
        T = np.array([est(X) for X in Xs])
        o[lab] = {
            'teleconnection': float(tele),
            'est': L,
            'se_cr1': se,
            'p_raw': pval(T[:, 0], L),
            'p_stud': pval(T[:, 0] / T[:, 1], L / se),
        }
    res[tag] = o
    print(tag, o, flush=True)
res['ratio_35_to_all_at_Peru'] = res['same_35_countries']['at_Peru']['est'] / res['all_countries']['at_Peru']['est']
json.dump(res, open(f'{RESULTS}/enso_same_countries.json', 'w'), indent=1)
print('ratio', res['ratio_35_to_all_at_Peru'])
