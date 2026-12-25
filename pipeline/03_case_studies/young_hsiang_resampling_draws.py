"""Draws from the four resampling schemes of Young & Hsiang, applied to the observed storm exposure: 1,000 draws per scheme of the cumulative effect on mortality
after 0, 2, 12, 36, 60, 172 and 240 months (their model with leads). plan14_hurricane_mortality.py uses the values for 172 months. Results are archived in
data/derived/yh_resampling_draws/ in chunks of 250 draws; chunks that exist are skipped. Usage: python ... [scheme ...]; without arguments all four schemes.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import os, sys
import numpy as np

sys.path.insert(0, f'{LIB}')
import yh_core as core

R = f'{DERIVED}/yh_resampling_draws'
HS = [0, 2, 12, 36, 60, 172, 240]  # months
SCHEMES = ('within_month', 'across_panel', 'within_panel', 'total')
N, CHUNK = 1000, 250

d, states, W = core.load()  # W: storm exposure, states x months
S, NM = W.shape
ds = core.sample_rows(d)
F = core.Fit(ds, ds.tdths_ttpop.values, core.controls(ds, 8))
C = np.array([core.omega_vec(h) for h in HS])


def effects(exposure):
    """cumulative effects at the horizons HS for one exposure history"""
    b, _ = F.solve(F.resid_X(core.storm_X(ds, states, exposure, leads=core.LEADS)))
    return C @ b


def generator(scheme):
    """draw number -> resampled exposure"""
    r = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261210, 10 + SCHEMES.index(scheme)])))
    if scheme == 'within_month':  # states drawn anew in every month
        i = r.integers(0, S, size=(N, S, NM))
        return lambda k: np.take_along_axis(W, i[k], axis=0)
    if scheme == 'across_panel':  # whole histories drawn from other states
        i = r.integers(0, S, size=(N, S))
        return lambda k: W[i[k]]
    if scheme == 'within_panel':  # months drawn within each state
        i = r.integers(0, NM, size=(N, S, NM))
        return lambda k: np.take_along_axis(W, i[k], axis=1)
    i = r.integers(0, S * NM, size=(N, S, NM))  # total: any state and month
    return lambda k: W.ravel()[i[k]]


if __name__ == '__main__':
    os.makedirs(R, exist_ok=True)
    for scheme in sys.argv[1:] or SCHEMES:
        draw = generator(scheme)
        for a in range(0, N, CHUNK):
            f = f'{R}/p7_NY_{scheme}_lead_{a:05d}.npy'
            if not os.path.exists(f):
                np.save(f, np.array([effects(draw(k)) for k in range(a, a + CHUNK)]))
                print(scheme, a + CHUNK, 'of', N, flush=True)
