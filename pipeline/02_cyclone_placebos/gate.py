"""Fidelity criterion for the cyclone wind engine (docs/cyclone_engine.md, 'Fidelity statistics'). Writes storm_placebo/gate.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np
from scipy.stats import spearmanr

z = np.load(f'{DERIVED}/storm_placebo/observed_engine.npz')


def stats(e, p):
    e = np.asarray(e, float).ravel()
    p = np.asarray(p, float).ravel()
    ok = np.isfinite(e) & np.isfinite(p)
    e, p = e[ok], p[ok]
    r = float(np.corrcoef(e, p)[0, 1])
    ratio = float(e.mean() / p.mean())
    nz = (e > 0) | (p > 0)
    return dict(
        n=int(ok.sum()),
        corr=r,
        ratio_of_means=ratio,
        mean_engine=float(e.mean()),
        mean_paper=float(p.mean()),
        sd_engine=float(e.std()),
        sd_paper=float(p.std()),
        PASS=bool(r >= 0.8 and 0.67 <= ratio <= 1.5),
        diag_spearman=float(spearmanr(e, p)[0]),
        diag_corr_nonzero_either=float(np.corrcoef(e[nz], p[nz])[0, 1]),
        diag_share_exactly_one_zero=float(np.mean((e > 0) != (p > 0))),
        diag_share_nonzero_engine=float(np.mean(e > 0)),
        diag_share_nonzero_paper=float(np.mean(p > 0)),
    )


def unit_mean_corr(E, P, axis):
    me = np.nanmean(E, axis=axis)
    mp = np.nanmean(P, axis=axis)
    ok = np.isfinite(me) & np.isfinite(mp)
    return float(np.corrcoef(me[ok], mp[ok])[0, 1])


out = {}
out['YH'] = stats(z['yh_engine'], z['yh_paper'])
out['YH']['diag_corr_state_means'] = unit_mean_corr(z['yh_engine'], z['yh_paper'], 1)
out['Krichene'] = stats(z['kr_engine'], z['kr_paper'])
out['Krichene']['diag_corr_country_means'] = unit_mean_corr(z['kr_engine'], z['kr_paper'], 1)
E, P = z['choi_engine'], z['choi_paper']
ok = np.isfinite(P).all(axis=2) & np.isfinite(E).all(axis=2)
bins = ['ts_v2', 'cat1_v2', 'cat3_v2']
out['Choi'] = {}
for b in range(3):
    e = np.where(ok, E[..., b], np.nan)
    p = np.where(ok, P[..., b], np.nan)
    s = stats(e, p)
    s['diag_corr_country_means'] = unit_mean_corr(e, p, 1)
    out['Choi'][bins[b]] = s
out['Choi']['PASS'] = all(out['Choi'][b]['PASS'] for b in bins)
out['Choi']['n_countries'] = int(ok.any(axis=1).sum())
json.dump(out, open(f'{DERIVED}/storm_placebo/gate.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
