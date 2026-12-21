"""Placebo ENSO E/C indices from CMIP6 piControl tos (one member per model, longest run).
Method: monthly SST anomalies (model climatology), linear detrend per grid point over the full run (removes drift),
projection onto the OBSERVED Callahan & Mankin EOF patterns (HadISST 1960-2019, 20S-20N, 140E-280E, monthly anomalies,
linear detrend, sqrt-coslat weights; pc1 sign as in recon), E = (pc1 - pc2)/sqrt2, C = (pc1 + pc2)/sqrt2, annual DJF
(ending in year y). Saves results/enso_<model>.npz with annual E, C (unscaled projections) and the observed reference.
Models on native curvilinear grids are mapped to the 1-degree target by nearest neighbour (cKDTree)."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import os, sys, numpy as np, pandas as pd, xarray as xr, gcsfs
from scipy.spatial import cKDTree

OUT = PICTRL
os.makedirs(OUT, exist_ok=True)
fs = gcsfs.GCSFileSystem(token='anon')
# ---- observed patterns from HadISST (same as reconstruct_enso_1871_2019.py, but EOFs on 1960-2019 as Callahan & Mankin)
ds = xr.open_dataset(f'{RAW}/observations/HadISST_sst.nc').sst
ds = ds[:, ::-1, :].rename({'latitude': 'lat', 'longitude': 'lon'})
ds.coords['lon'] = np.mod(ds.lon.values, 360)
ds = ds.sortby('lon')
sst = ds.sel(time=slice('1960-01-01', '2019-12-31'), lat=slice(-20, 20), lon=slice(140, 280)).load()
sst = sst.where(sst > -100)
LAT, LON = sst.lat.values, sst.lon.values
an = sst.groupby('time.month') - sst.groupby('time.month').mean('time')
A = an.values.reshape(an.shape[0], -1)
ok = np.isfinite(A).all(0)
A = A[:, ok]
t = np.arange(A.shape[0], dtype=float)
B = np.polyfit(t, A, 1)
A = A - (np.outer(t, B[0]) + B[1])
w = np.sqrt(np.cos(np.deg2rad(np.repeat(LAT, len(LON)))))[ok]
U, S, Vt = np.linalg.svd(A * w, full_matrices=False)
cm = xr.open_dataset(f'{RAW}/callahan_mankin/ENSO_Indices/obs_ENSO_indices_monthly_1960-2019.nc')
pcs = U[:, :2] * np.sqrt(A.shape[0] - 1)
s1, s2 = 1, 1
best = -2
for a in (1, -1):
    for b in (1, -1):
        r = np.corrcoef((a * pcs[:, 0] - b * pcs[:, 1]) / np.sqrt(2), cm.e_index.values)[0, 1]
        if r > best:
            best, s1, s2 = r, a, b
P = np.vstack([s1 * Vt[0], s2 * Vt[1]])  # 2 x npts patterns (in weighted space)
sd_pc = np.array([pcs[:, 0].std(), pcs[:, 1].std()])


def project(Amod):  # Amod: time x npts anomalies (detrended)
    pc = (Amod * w) @ P.T / (S[:2] / np.sqrt(A.shape[0] - 1))  # unit variance in observed period
    return pc


obs_pc = project(A)
print('obs check corr E', round(best, 4), 'pc sd', obs_pc.std(0))
np.savez(f'{PICTRL}/obs_reference.npz', pc=obs_pc)
tx, ty = np.meshgrid(LON, LAT)
tgt = np.column_stack([ty.ravel(), tx.ravel()])[ok]

cat = pd.read_csv(f'{DATA}/catalog/pangeo-cmip6.csv')
q = cat[(cat.experiment_id == 'piControl') & (cat.table_id == 'Omon') & (cat.variable_id == 'tos')]
for model, g in q.groupby('source_id'):
    fn = f'{PICTRL}/enso_{model}.npz'
    if os.path.exists(fn):
        continue
    try:
        g = g.sort_values('grid_label', key=lambda s: s.map({'gr': 0, 'gn': 1}).fillna(2))
        dsm = xr.open_zarr(fs.get_mapper(g.zstore.iloc[0]), consolidated=True)
        v = dsm.tos
        lat = dsm['lat'].values if 'lat' in dsm else dsm['latitude'].values
        lon = dsm['lon'].values if 'lon' in dsm else dsm['longitude'].values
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
        X = X[:, good][:, nn]  # time x target points
        nyr = X.shape[0] // 12
        X = X[: nyr * 12]
        Xm = X.reshape(nyr, 12, -1)
        X = (Xm - Xm.mean(0, keepdims=True)).reshape(nyr * 12, -1)
        tt = np.arange(X.shape[0], dtype=float)
        Bm = np.polyfit(tt, X, 1)
        X = X - (np.outer(tt, Bm[0]) + Bm[1])
        pc = project(X)
        E = (pc[:, 0] - pc[:, 1]) / np.sqrt(2)
        C = (pc[:, 0] + pc[:, 1]) / np.sqrt(2)
        mon = np.tile(np.arange(1, 13), nyr)
        Ed = [(E[12 * k - 1] + E[12 * k] + E[12 * k + 1]) / 3 for k in range(1, nyr)]
        Cd = [(C[12 * k - 1] + C[12 * k] + C[12 * k + 1]) / 3 for k in range(1, nyr)]
        np.savez(fn, E=np.array(Ed), C=np.array(Cd), nyr=nyr - 1, store=g.zstore.iloc[0])
        print(model, nyr - 1, 'years; sd E', round(np.std(Ed), 3), 'sd C', round(np.std(Cd), 3), flush=True)
    except Exception as ex:
        print(model, 'FAILED', repr(ex)[:200], flush=True)
