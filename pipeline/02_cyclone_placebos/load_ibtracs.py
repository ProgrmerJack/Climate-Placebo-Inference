"""IBTrACS v04r01 (NCEI CSV) -> main tracks with numeric columns, as parquet (read by prep.py)."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import pandas as pd, numpy as np

cols = [
    'SID',
    'SEASON',
    'BASIN',
    'NAME',
    'ISO_TIME',
    'NATURE',
    'LAT',
    'LON',
    'WMO_WIND',
    'WMO_PRES',
    'WMO_AGENCY',
    'TRACK_TYPE',
    'DIST2LAND',
    'USA_WIND',
    'USA_PRES',
    'USA_RMW',
    'USA_POCI',
    'STORM_SPEED',
    'STORM_DIR',
]
d = pd.read_csv(
    f'{RAW}/cyclones/ibtracs/ibtracs.ALL.list.v04r01.csv',
    usecols=cols,
    skiprows=[1],
    keep_default_na=False,
    low_memory=False,
)
for c in [
    'LAT',
    'LON',
    'WMO_WIND',
    'WMO_PRES',
    'DIST2LAND',
    'USA_WIND',
    'USA_PRES',
    'USA_RMW',
    'USA_POCI',
    'STORM_SPEED',
    'STORM_DIR',
    'SEASON',
]:
    d[c] = pd.to_numeric(d[c].replace(' ', np.nan), errors='coerce')
d['ISO_TIME'] = pd.to_datetime(d['ISO_TIME'])
d = d[d.TRACK_TYPE == 'main']
d.to_parquet(f'{RAW}/cyclones/ibtracs/ibtracs_main.parquet')
print(d.shape, d.SEASON.min(), d.SEASON.max())
print(
    d.groupby('BASIN').agg(
        n=('SID', 'nunique'),
        usa=('USA_WIND', lambda x: x.notna().mean()),
        wmo=('WMO_WIND', lambda x: x.notna().mean()),
        rmw=('USA_RMW', lambda x: x.notna().mean()),
    )
)
print(d.WMO_AGENCY.value_counts())
