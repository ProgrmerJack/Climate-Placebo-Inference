"""Rebuild E/C indices from HadISST 1870-2019 with Callahan & Mankin's method (tropical Pacific 20S-20N, 140E-280E;
monthly anomalies; linear detrend per grid point; EOF 1-2, unit-variance PCs; pc1 sign flipped; E=(pc1-pc2)/sqrt2,
C=(pc1+pc2)/sqrt2; annual = DJF mean ending in year y). Version (b): anomalies, detrend and EOFs over 1870-2019.
Then linearly mapped so its 1960-2019 portion matches C&M's annual series (fit on overlap). Validation: corr on overlap.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import numpy as np, pandas as pd, xarray as xr

ds = xr.open_dataset(f'{RAW}/observations/HadISST_sst.nc').sst
ds = ds[:, ::-1, :].rename({'latitude': 'lat', 'longitude': 'lon'})
ds.coords['lon'] = np.mod(ds.lon.values, 360)
ds = ds.sortby('lon')
sst = ds.sel(time=slice('1870-01-01', '2019-12-31'), lat=slice(-20, 20), lon=slice(140, 280)).load()
sst = sst.where(sst > -100)  # land/ice flags
an = sst.groupby('time.month') - sst.groupby('time.month').mean('time')
A = an.values.reshape(an.shape[0], -1)
ok = np.isfinite(A).all(0)
A = A[:, ok]
t = np.arange(A.shape[0], dtype=float)
B = np.polyfit(t, A, 1)
A = A - (np.outer(t, B[0]) + B[1])
w = np.sqrt(np.cos(np.deg2rad(np.repeat(an.lat.values, an.shape[2]))))[ok]  # eofs package default sqrt-coslat weighting
U, S, Vt = np.linalg.svd(A * w, full_matrices=False)
pcs = U[:, :2] * np.sqrt(A.shape[0] - 1)  # unit-variance PCs (pcscaling=1)
times = pd.to_datetime(an.time.values)
cm = xr.open_dataset(f'{RAW}/callahan_mankin/ENSO_Indices/obs_ENSO_indices_monthly_1960-2019.nc')
cmE = cm.e_index.values
sel = times.year >= 1960
# sign convention: choose signs so that the 1960-2019 part best matches C&M's monthly E
best = None
for s1 in (1, -1):
    for s2 in (1, -1):
        E = (s1 * pcs[:, 0] - s2 * pcs[:, 1]) / np.sqrt(2)
        r = np.corrcoef(E[sel], cmE)[0, 1]
        if best is None or r > best[0]:
            best = (r, s1, s2)
r, s1, s2 = best
p1, p2 = s1 * pcs[:, 0], s2 * pcs[:, 1]
mon = pd.DataFrame({'E': (p1 - p2) / np.sqrt(2), 'C': (p1 + p2) / np.sqrt(2)}, index=times)
yr = np.where(mon.index.month == 12, mon.index.year + 1, mon.index.year)
m = mon.index.month.isin([12, 1, 2])
ann = mon[m].groupby(yr[m]).mean()
ann = ann.loc[1871:2019]
cmann = (
    pd.read_csv(f'{RAW}/callahan_mankin/Panel/ENSO_Growth_Panel_1960-2019.csv', usecols=['year', 'e', 'c'])
    .groupby('year')
    .first()
)
out = {}
for v in ('E', 'C'):
    x = ann.loc[1960:2019, v].values
    y = cmann[v.lower()].values
    a, b = np.polyfit(x, y, 1)
    ann[v + '_mapped'] = a * ann[v] + b
    out[v] = {
        'corr_monthly' if v == 'E' else 'na': float(r) if v == 'E' else None,
        'corr_annual_overlap': float(np.corrcoef(x, y)[0, 1]),
        'map_a': float(a),
        'map_b': float(b),
    }
Cm = cm.c_index.values
out['C']['corr_monthly'] = float(np.corrcoef(mon.C.values[sel], Cm)[0, 1])
ann.to_csv(f'{DERIVED}/enso_reconstruction/enso_recon_1871_2019.csv')
print(out)
