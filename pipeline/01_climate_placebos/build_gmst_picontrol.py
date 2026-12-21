"""Placebo annual temperature series from CMIP6 piControl Amon tas (one member per model, longest run):
(1) global mean (area-weighted) annual tas -> results/gmst_<model>.npy
(2) population-weighted country annual tas (GPW 1-degree population from the Callahan & Mankin repo, country polygons from their
    ProcessedCountryBorders shapefile; each model grid cell assigned to the country containing its centre; weights = GPW
    population of the nearest 1-degree cell x cell area) -> results/ctas_<model>.npz (iso list, years x countries)
Reads in chunks of 600 months to bound memory."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import os, glob, numpy as np, pandas as pd, xarray as xr, gcsfs, geopandas as gpd
from shapely.geometry import Point

OUT = PICTRL
os.makedirs(OUT, exist_ok=True)
fs = gcsfs.GCSFileSystem(token='anon')
R = f'{RAW}/callahan_mankin/'
shp = gpd.read_file(R + 'ProcessedCountryShapefile/ProcessedCountryBorders.shp')
isocol = [c for c in shp.columns if c.lower() in ('iso', 'iso3', 'gmi_cntry', 'iso_a3', 'adm0_a3')][0]
gpwf = sorted(glob.glob(R + 'GPW/1Degree/*'))
print('shapefile iso column', isocol, 'gpw files', [os.path.basename(f) for f in gpwf][:5], flush=True)
popds = xr.open_dataset(gpwf[0]) if gpwf and gpwf[0].endswith('.nc') else None
cat = pd.read_csv(f'{DATA}/catalog/pangeo-cmip6.csv')
q = cat[(cat.experiment_id == 'piControl') & (cat.table_id == 'Amon') & (cat.variable_id == 'tas')]
WK, NW = map(int, os.environ.get('TAS_WORKER', '0/1').split('/'))
for mi, (model, g) in enumerate(q.groupby('source_id')):
    fn = f'{PICTRL}/gmst_{model}.npy'
    if os.path.exists(fn) or mi % NW != WK:
        continue
    try:
        ds = xr.open_zarr(fs.get_mapper(g.zstore.iloc[0]), consolidated=True)
        v = ds.tas
        lat = ds.lat.values
        lon = np.mod(ds.lon.values, 360)
        wlat = np.cos(np.deg2rad(lat))[:, None] * np.ones((1, len(lon)))
        # country assignment of grid-cell centres
        LON2, LAT2 = np.meshgrid(np.where(lon > 180, lon - 360, lon), lat)
        pts = gpd.GeoDataFrame(geometry=[Point(x, y) for x, y in zip(LON2.ravel(), LAT2.ravel())], crs=shp.crs)
        j = gpd.sjoin(pts, shp[[isocol, 'geometry']], how='left', predicate='within')
        j = j[~j.index.duplicated()]
        cid = j[isocol].values
        if popds is not None:
            pv = list(popds.data_vars)[0]
            pop = popds[pv]
            pop = pop.isel({pop.dims[0]: 0}) if pop.ndim == 3 else pop
            plat = pop[pop.dims[-2]].values
            plon = pop[pop.dims[-1]].values
            ia = np.abs(plat[:, None] - LAT2.ravel()[None, :]).argmin(0)
            io = np.abs(plon[:, None] - LON2.ravel()[None, :]).argmin(0)
            pw = np.nan_to_num(pop.values[ia, io]) * wlat.ravel()
        else:
            pw = wlat.ravel()
        isos = sorted(set([c for c in cid if isinstance(c, str)]))
        M = np.zeros((len(isos), len(cid)))
        for k, c in enumerate(isos):
            m = cid == c
            s = pw[m].sum()
            M[k, m] = pw[m] / s if s > 0 else wlat.ravel()[m] / wlat.ravel()[m].sum()
        nt = v.shape[0] // 12 * 12
        gm = []
        ct = []
        for a in range(0, nt, 600):
            x = v.isel(time=slice(a, min(nt, a + 600))).values.reshape(-1, len(lat) * len(lon))
            gm.append((x * wlat.ravel()).sum(1) / wlat.sum())
            ct.append(x @ M.T)
        gm = np.concatenate(gm).reshape(-1, 12).mean(1)
        ct = np.concatenate(ct).reshape(-1, 12, len(isos)).mean(1)
        np.savez(f'{PICTRL}/ctas_{model}.npz', iso=np.array(isos), T=ct.astype(np.float32))
        np.save(fn, gm)
        print(
            model,
            len(gm),
            'years; GMST sd (detrended)',
            round(np.std(gm - np.polyval(np.polyfit(np.arange(len(gm)), gm, 2), np.arange(len(gm)))), 3),
            'countries',
            len(isos),
            flush=True,
        )
    except Exception as ex:
        print(model, 'FAILED', repr(ex)[:200], flush=True)
