"""0.1-degree global grid; unit rasters (cell-centre-in-polygon; units with no centre cell use all_touched).
Countries: Natural Earth 10m admin-0 map units shipped with Choi et al.'s repo, dissolved to ISO3.
US states: cb_2016_us_state_20m from Young & Hsiang's Zenodo record."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import numpy as np, geopandas as gpd, pandas as pd, rasterio.features as rf
from rasterio.transform import from_origin

T = from_origin(-180, 90, 0.1, 0.1)
SH = (1800, 3600)
g = gpd.read_file(f'{RAW}/natural_earth/ne_10m_admin_0_map_units')
fix = {'SDS': 'SSD', 'SAH': 'ESH', 'PSX': 'PSE', 'KOS': 'XKX'}
iso = []
for a, b in zip(g.ISO_A3_EH, g.ADM0_A3):
    iso.append(a if a not in ('-99', None, '') else fix.get(b, b))
g['ISO'] = iso
g = g.dissolve('ISO').reset_index()
isos = list(g.ISO)


def raster(gdf, key_list):
    ids = {k: i for i, k in enumerate(key_list)}
    shapes = [(geom, ids[k]) for geom, k in zip(gdf.geometry, gdf.key)]
    R = rf.rasterize(shapes, out_shape=SH, transform=T, fill=-1, dtype='int32')
    for geom, k in zip(gdf.geometry, gdf.key):
        if not (R == ids[k]).any():
            m = rf.rasterize([(geom, 1)], out_shape=SH, transform=T, fill=0, dtype='uint8', all_touched=True)
            R[(m == 1) & (R == -1)] = ids[k]
            if not (R == ids[k]).any():  # still nothing free: take the touched cells anyway
                R[m == 1] = ids[k]
    return R


g['key'] = g.ISO
C = raster(g, isos)
s = gpd.read_file(f'{RAW}/young_hsiang/cb_2016_us_state_20m/cb_2016_us_state_20m.shp').to_crs(4326)
s['key'] = s.NAME.str.upper()
states = sorted(s.key)
S = raster(s, states)
np.savez_compressed(f'{RAW}/cyclones/grid_units.npz', C=C, S=S, isos=np.array(isos), states=np.array(states))
cnt = pd.Series(C[C >= 0]).value_counts()
print(
    'countries',
    len(isos),
    'cells',
    (C >= 0).sum(),
    'min cells',
    cnt.min(),
    'states',
    len(states),
    'state cells',
    (S >= 0).sum(),
)
print('units with all_touched fallback (<3 cells):', [isos[i] for i in cnt[cnt < 3].index])
