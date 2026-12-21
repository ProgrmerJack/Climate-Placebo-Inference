"""CMIP6 piControl annual tas aggregated to BHM countries with BHM's own shapefile and population grid.
Each populated 0.5-deg cell of glp00ag30.asc -> country (centre within polygon) and -> nearest model grid cell.
Country series = population-weighted mean of model annual tas over its cells. Countries with no populated cell: model cell nearest
the polygon centroid. Output: data/derived/bhm_country_tas/btas_<model>.npz (iso, T [years x countries]).
Worker partition via TAS_WORKER=k/n. Models: all piControl Amon tas in the Pangeo catalogue (the fidelity criterion is applied later).
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
from scipy import sparse
import os, numpy as np, pandas as pd, xarray as xr, gcsfs, geopandas as gpd

I = f'{RAW}/burke_hsiang_miguel/'
OUT = f'{DERIVED}/bhm_country_tas'
os.makedirs(OUT, exist_ok=True)
shp = gpd.read_file(I + 'shape/country.shp')[['GMI_CNTRY', 'geometry']]
d = pd.read_csv(I + 'GrowthClimateDataset.csv')
ISOS = sorted(set(d.dropna(subset=['growthWDI', 'UDel_temp_popweight']).iso))
# population grid (ESRI ascii, 0.5 deg, lat -58..85)
hdr = {}
with open(I + 'populationData/glp00ag30.asc') as f:
    for _ in range(6):
        k, v = f.readline().split()
        hdr[k.lower()] = float(v)
pop = np.loadtxt(I + 'populationData/glp00ag30.asc', skiprows=6)
pop[pop == hdr['nodata_value']] = 0
nr, nc, cs = int(hdr['nrows']), int(hdr['ncols']), hdr['cellsize']
plat = hdr['yllcorner'] + cs * (nr - 1 - np.arange(nr)) + cs / 2
plon = hdr['xllcorner'] + cs * np.arange(nc) + cs / 2
ii, jj = np.nonzero(pop > 0)
pts = gpd.GeoDataFrame({'w': pop[ii, jj]}, geometry=gpd.points_from_xy(plon[jj], plat[ii]), crs=shp.crs)
jn = gpd.sjoin(pts, shp, how='left', predicate='within')
jn = jn[~jn.index.duplicated()]
ciso = jn.GMI_CNTRY.values
keep = pd.Series(ciso).isin(ISOS).values
CLAT, CLON, CW, CISO = plat[ii][keep], plon[jj][keep], pop[ii, jj][keep], ciso[keep]
missing = [c for c in ISOS if c not in set(CISO)]
cent = shp.set_index('GMI_CNTRY').loc[missing].geometry.representative_point() if missing else None
print(
    'populated cells',
    keep.sum(),
    'countries covered',
    len(set(CISO)),
    'missing (centroid fallback)',
    missing,
    flush=True,
)
cat = pd.read_csv(f'{DATA}/catalog/pangeo-cmip6.csv')
q = cat[(cat.experiment_id == 'piControl') & (cat.table_id == 'Amon') & (cat.variable_id == 'tas')]
fs = gcsfs.GCSFileSystem(token='anon')
WK, NW = map(int, os.environ.get('TAS_WORKER', '0/1').split('/'))
for mi, (model, g) in enumerate(q.groupby('source_id')):
    fn = f'{OUT}/btas_{model}.npz'
    if os.path.exists(fn) or mi % NW != WK:
        continue
    try:
        ds = xr.open_zarr(fs.get_mapper(g.zstore.iloc[0]), consolidated=True)
        v = ds.tas
        lat = ds.lat.values
        lon = np.mod(ds.lon.values, 360)
        if lat.ndim != 1:
            raise ValueError('curvilinear grid')
        nearest = lambda la, lo: np.abs(lat[:, None] - la[None, :]).argmin(0) * len(lon) + np.abs(
            ((lon[:, None] - np.mod(lo, 360)[None, :] + 180) % 360) - 180
        ).argmin(0)
        cell = nearest(CLAT, CLON)
        rows, cols, vals = [], [], []
        for k, c in enumerate(ISOS):
            m = CISO == c
            if m.any():
                w = CW[m] / CW[m].sum()
                rows += [k] * int(m.sum())
                cols += list(cell[m])
                vals += list(w)
            else:
                p = cent[c]
                rows.append(k)
                cols.append(int(nearest(np.array([p.y]), np.array([p.x]))[0]))
                vals.append(1.0)
        M = sparse.csr_matrix((vals, (rows, cols)), shape=(len(ISOS), len(lat) * len(lon)))  # duplicates are summed
        nt = v.shape[0] // 12 * 12
        ct = []
        for a in range(0, nt, 600):
            x = v.isel(time=slice(a, min(nt, a + 600))).values.reshape(-1, len(lat) * len(lon)).astype(np.float32)
            ct.append((M @ x.T).T)
        ct = np.concatenate(ct).reshape(-1, 12, len(ISOS)).mean(1) - 273.15
        np.savez(fn, iso=np.array(ISOS), T=ct.astype(np.float32))
        print(model, ct.shape, flush=True)
    except Exception as ex:
        print(model, 'FAILED', repr(ex)[:200], flush=True)
