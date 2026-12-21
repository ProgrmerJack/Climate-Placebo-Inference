"""Observed exposure series of the cyclone studies, on the units and periods used by the wind engine."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, numpy as np, pandas as pd

sys.path.insert(0, f'{LIB}')
YH_DTA = f'{RAW}/young_hsiang/DATA_hurricane_mortality_temp_month_state_19302015.dta'
Y0 = 1929  # IBTrACS year_idx origin


def yh_observed():
    d = pd.read_stata(YH_DTA)
    d = d[d.adm_name != '']
    states = sorted(d.adm_name.unique())
    d['mi'] = (d.year.astype(int) - 1930) * 12 + d.month.astype(int) - 1
    M = np.zeros((len(states), 1032))
    M[:] = np.nan
    M[np.searchsorted(states, d.adm_name), d.mi.values] = d.maxs.values
    return states, M


def kr_observed():
    import kr_common as K

    A = K.load_aff_shares().reindex(index=np.arange(1950, 2016))
    A = A.reindex(columns=K.L_COUNTRIES).fillna(0.0)
    return list(K.L_COUNTRIES), A.values.T  # (41, 66)


def choi_observed():
    """Choi et al.'s exposure (country, 40 years 1980-2019, 3 wind bins; NaN = missing), as archived with the engine output.
    Their design did not meet the fidelity criterion and is not analysed further."""
    z = np.load(f'{DERIVED}/storm_placebo/observed_engine.npz')
    return [str(c) for c in z['choi_countries']], z['choi_paper']


def yh_from_storms(yh_sum, ncell_state, states_grid, states_yh, s_year, s_month, year0, nyears):
    """state-month max over storms of the storm's state-mean wind. s_year relative to year0."""
    idx = [states_grid.index(s) for s in states_yh]
    means = yh_sum[:, idx] / ncell_state[idx][None, :]
    mi = (s_year - year0) * 12 + (s_month - 1)
    out = np.zeros((len(idx), nyears * 12))
    ok = (mi >= 0) & (mi < nyears * 12)
    for j in np.nonzero(ok)[0]:
        np.maximum(out[:, mi[j]], means[j], out=out[:, mi[j]])
    return out
