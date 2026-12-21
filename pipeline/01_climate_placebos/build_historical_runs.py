"""CMIP6 historical runs as pseudo-observed climates.
For each model meeting the piControl fidelity criterion (CM criterion for tos, BK criterion for tas), up to three members (first three
member_id in catalogue order). Years 1870-1950 are read; then:
- tos: monthly anomalies (climatology over the read period), linear detrend per grid point over the read period, projection onto the
  OBSERVED Callahan & Mankin EOFs exactly as build_enso_picontrol.py, E/C, annual DJF ending in year y -> results_hist/enso_<m>_<mem>.npz
- tas: area-weighted global annual mean -> results_hist/gmst_<m>_<mem>.npz
Windowing (CM 1880-1939, BK 1880-1942), detrending and rescaling are done in plan14_enso_globaltemp.py exactly as for piControl windows.
Worker split via HIST_WORKER=k/n."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import os, json, numpy as np, pandas as pd, xarray as xr, gcsfs
from scipy.spatial import cKDTree

OUT = f'{DERIVED}/cmip6_historical'
os.makedirs(OUT, exist_ok=True)
R = f'{RESULTS}'
fs = gcsfs.GCSFileSystem(token='anon')
# observed EOF patterns: reuse the code of build_enso_picontrol.py up to the definition of project() and tgt
src = open(f'{ROOT}/pipeline/01_climate_placebos/build_enso_picontrol.py').read().split("cat = pd.read_csv")[0]
src = src.replace("np.savez(f'{PICTRL}/obs_reference.npz', pc=obs_pc)", "")
exec("#" + src.split("# ---- observed patterns from HadISST")[1])
OUT = f'{DERIVED}/cmip6_historical'
cmg = json.load(open(f'{R}/pi_cm.json'))['gate']
bkg = json.load(open(f'{R}/pi_bk.json'))['gate']
passE = {m for m, v in cmg.items() if isinstance(v, dict) and v['pass']}
passT = {m for m, v in bkg.items() if isinstance(v, dict) and v['pass']}
cat = pd.read_csv(f'{DATA}/catalog/pangeo-cmip6.csv')
WK, NW = map(int, os.environ.get('HIST_WORKER', '0/1').split('/'))


def yrsel(ds):
    y = ds.time.dt.year.values
    return ds.isel(time=np.where((y >= 1870) & (y <= 1950))[0])


jobs = []
for var, tab, ok in (('tos', 'Omon', passE), ('tas', 'Amon', passT)):
    q = cat[
        (cat.experiment_id == 'historical') & (cat.table_id == tab) & (cat.variable_id == var) & cat.source_id.isin(ok)
    ]
    for model, g in q.groupby('source_id'):
        g = g.sort_values('grid_label', key=lambda s: s.map({'gr': 0, 'gn': 1}).fillna(2))
        g = g.drop_duplicates('member_id')
        for mem, zs in list(zip(g.member_id, g.zstore))[:3]:
            jobs.append((var, model, mem, zs))
print('jobs', len(jobs), flush=True)
for ji, (var, model, mem, zs) in enumerate(jobs):
    if ji % NW != WK:
        continue
    fn = f'{OUT}/{"enso" if var == "tos" else "gmst"}_{model}_{mem}.npz'
    if os.path.exists(fn):
        continue
    try:
        ds = yrsel(xr.open_zarr(fs.get_mapper(zs), consolidated=True))
        yrs = ds.time.dt.year.values
        mons = ds.time.dt.month.values
        if var == 'tas':
            v = ds.tas
            lat = ds.lat.values
            w2 = np.cos(np.deg2rad(lat))[:, None] * np.ones((1, ds.lon.size))
            x = v.values.reshape(v.shape[0], -1)
            gm = (x * w2.ravel()).sum(1) / w2.sum()
            uy = np.unique(yrs)
            ann = np.array([gm[yrs == y].mean() for y in uy])
            full = np.array([np.sum(yrs == y) == 12 for y in uy])
            np.savez(fn, years=uy[full], T=ann[full], store=zs)
            print(var, model, mem, 'years', full.sum(), flush=True)
            continue
        v = ds.tos
        lat = ds['lat'].values if 'lat' in ds else ds['latitude'].values
        lon = ds['lon'].values if 'lon' in ds else ds['longitude'].values
        if lat.ndim == 1 and lon.ndim == 1:
            lon2, lat2 = np.meshgrid(np.mod(lon, 360), lat)
        else:
            lat2, lon2 = lat, np.mod(lon, 360)
        box = (lat2 > -22) & (lat2 < 22) & (lon2 > 138) & (lon2 < 282)
        iy, ix = np.where(box)
        ydim, xdim = v.dims[-2], v.dims[-1]
        sub = v.isel({ydim: slice(iy.min(), iy.max() + 1), xdim: slice(ix.min(), ix.max() + 1)}).values.astype(
            np.float32
        )
        la = lat2[iy.min() : iy.max() + 1, ix.min() : ix.max() + 1].ravel()
        lo = lon2[iy.min() : iy.max() + 1, ix.min() : ix.max() + 1].ravel()
        X = sub.reshape(sub.shape[0], -1)
        good = np.isfinite(X).all(0) & (np.abs(X) < 1e3).all(0)
        tree = cKDTree(np.column_stack([la[good], lo[good]]))
        _, nn = tree.query(tgt)
        X = X[:, good][:, nn]
        assert mons[0] == 1 and len(mons) % 12 == 0, 'calendar not starting in January'
        nyr = X.shape[0] // 12
        Xm = X.reshape(nyr, 12, -1)
        X = (Xm - Xm.mean(0, keepdims=True)).reshape(nyr * 12, -1)
        tt = np.arange(X.shape[0], dtype=float)
        Bm = np.polyfit(tt, X, 1)
        X = X - (np.outer(tt, Bm[0]) + Bm[1])
        pc = project(X)
        E = (pc[:, 0] - pc[:, 1]) / np.sqrt(2)
        C = (pc[:, 0] + pc[:, 1]) / np.sqrt(2)
        y0 = yrs[0]
        Ed = [(E[12 * k - 1] + E[12 * k] + E[12 * k + 1]) / 3 for k in range(1, nyr)]
        Cd = [(C[12 * k - 1] + C[12 * k] + C[12 * k + 1]) / 3 for k in range(1, nyr)]
        np.savez(fn, years=np.arange(y0 + 1, y0 + nyr), E=np.array(Ed), C=np.array(Cd), store=zs)
        print(var, model, mem, 'years', nyr - 1, 'sd E', round(np.std(Ed), 3), flush=True)
    except Exception as ex:
        print(var, model, mem, 'FAILED', repr(ex)[:200], flush=True)
