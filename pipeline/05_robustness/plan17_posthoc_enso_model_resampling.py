"""El Nino: resampling of climate models for the climate-matched p-values and for the adjusted (Westfall-Young, Holm) values. Post hoc."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np

src = open(f'{ROOT}/pipeline/05_robustness/plan17_fidelity_matching_resolution.py').read()
exec(src.split('res = {}')[0])
OUT = f'{RESULTS}'
exec(open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("wins, gate = [], {}")[0])
gate = json.load(open(f'{OUT}/pi_cm.json'))['gate']
passm = sorted(m for m, v in gate.items() if isinstance(v, dict) and v['pass'])
rows = []
for m in passm:
    z = np.load(f'{PICTRL}/enso_{m}.npz')
    E, C = z['E'][50:], z['C'][50:]
    for o in range(6):
        for i in range(o * 10, len(E) - 59, 60):
            rows.append((m, o, detr(E[i : i + 60].copy()), detr(C[i : i + 60].copy())))
Lo, No, seo, _, _ = fit(E0, C0)
L = []
S_ = []
for _, _, e, c in rows:
    l, _, se, _, _ = fit(e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd)
    L.append(l)
    S_.append(l / se)
L = np.array(L)
S_ = np.array(S_)
mods = np.array([r[0] for r in rows])
offs = np.array([r[1] for r in rows])
print('check dense p', pval(L, Lo), pval(S_, Lo / seo), 'WY', wy(L, S_, Lo, Lo / seo))
np.savez(f'{RESULTS}/plan17_cm_dense_draws.npz', L=L, S=S_, mods=mods, offs=offs, Lo=Lo, so=Lo / seo)
um = np.unique(mods)
rng = np.random.default_rng(7)
hr = []
hs = []
hw = []
idx = {m: np.where(mods == m)[0] for m in um}
for b in range(300):
    pick = rng.choice(um, len(um))
    ii = np.concatenate([idx[m] for m in pick])
    hr.append(pval(L[ii], Lo))
    hs.append(pval(S_[ii], Lo / seo))
    # fast WY: exceedance of min of per-window ranks
    hw.append(wy(L[ii], S_[ii], Lo, Lo / seo)[0])
for nm, v in (('raw', hr), ('stud', hs), ('WY', hw)):
    print(nm, np.percentile(v, [2.5, 50, 97.5]).round(4))
print(
    'Holm x5 of WY 2.5/50/97.5:',
    (5 * np.percentile(hw, [2.5, 50, 97.5])).round(3),
    ' share WY*5>0.05:',
    np.mean(5 * np.array(hw) > 0.05),
)
