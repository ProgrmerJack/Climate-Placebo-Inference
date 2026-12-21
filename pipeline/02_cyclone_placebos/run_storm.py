"""Engine on STORM synthetic years [1000k, 1000k+1000) (all six basins; YH from the NA basin). Saves data/derived/storm_placebo/storm_chunk_{k}.npz."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, time

sys.path.insert(0, f'{PIPE}/02_cyclone_placebos')
import numpy as np, engine, prep

k = int(sys.argv[1])
t = time.time()
G = engine.load_grid(with_pop=True)
tr, meta = prep.storm_tracks(1000 * k, 1000 * (k + 1))
print('tracks', len(meta), len(tr['lat']), time.time() - t, flush=True)
yh, kr, ch = engine.run(tr, G, 1000)
yh_meta = meta[meta.yh].reset_index(drop=True)
assert len(yh_meta) == yh.shape[0]
np.savez_compressed(
    f'{DERIVED}/storm_placebo/storm_chunk_{k}.npz',
    yh_sum=yh.astype(np.float32),
    yh_year=yh_meta.year.values,
    yh_month=yh_meta.month.values,
    kr=kr.astype(np.float32),
    ch=ch.astype(np.int32),
    note="kr[year, country, epoch(1975,1990,2000,2015), genesis basin] exposed pop >= 34 kn summed over storms; ch[year, country, bin, v]: v<6 = all basins except basin v, v=6 all basins; basins EP,NA,NI,SI,SP,WP",
)
print('done', k, time.time() - t, flush=True)
