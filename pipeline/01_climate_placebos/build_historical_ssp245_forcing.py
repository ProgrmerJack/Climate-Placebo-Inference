"""Annual global-mean tas 1957-2019 from CMIP6 historical (1957-2014) + SSP2-4.5 (2015-2019), first member present in
both experiments, for models meeting the BK fidelity criterion. Saves data/derived/cmip6_hist_ssp245/gmst_<model>.npz (years, T).
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import os, json, numpy as np, pandas as pd, xarray as xr, gcsfs

OUT = f'{DERIVED}/cmip6_hist_ssp245'
os.makedirs(OUT, exist_ok=True)
fs = gcsfs.GCSFileSystem(token='anon')
bk = json.load(open(f'{RESULTS}/pi_bk.json'))['gate']
ok = {m for m, v in bk.items() if isinstance(v, dict) and v['pass']}
cat = pd.read_csv(f'{DATA}/catalog/pangeo-cmip6.csv')
cat = cat[(cat.table_id == 'Amon') & (cat.variable_id == 'tas') & cat.source_id.isin(ok)]


def gm(zs, y0, y1):
    ds = xr.open_zarr(fs.get_mapper(zs), consolidated=True)
    y = ds.time.dt.year.values
    ds = ds.isel(time=np.where((y >= y0) & (y <= y1))[0])
    v = ds.tas
    w = np.cos(np.deg2rad(ds.lat.values))[:, None] * np.ones((1, ds.lon.size))
    x = v.values.reshape(v.shape[0], -1)
    g = (x * w.ravel()).sum(1) / w.sum()
    yy = ds.time.dt.year.values
    uy = np.unique(yy)
    return uy, np.array([g[yy == u].mean() for u in uy])


WK, NW = map(int, os.environ.get('W', '0/1').split('/'))
for i, (m, g) in enumerate(cat.groupby('source_id')):
    if i % NW != WK or os.path.exists(f'{OUT}/gmst_{m}.npz'):
        continue
    try:
        h = g[g.experiment_id == 'historical']
        s = g[g.experiment_id == 'ssp245']
        mem = sorted(set(h.member_id) & set(s.member_id))
        if not mem:
            print(m, 'no common member', flush=True)
            continue
        mb = mem[0]
        y1, t1 = gm(h[h.member_id == mb].zstore.iloc[0], 1957, 2014)
        y2, t2 = gm(s[s.member_id == mb].zstore.iloc[0], 2015, 2019)
        np.savez(f'{OUT}/gmst_{m}.npz', years=np.r_[y1, y2], T=np.r_[t1, t2], member=mb)
        print(m, mb, len(y1) + len(y2), flush=True)
    except Exception as ex:
        print(m, 'FAILED', repr(ex)[:150], flush=True)
