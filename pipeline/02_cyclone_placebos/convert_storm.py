"""STORM v4 zip -> per-basin npz (float32 columns). Synthetic year index = 1000*file_index + year."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import zipfile, io, numpy as np, pandas as pd

Z = zipfile.ZipFile(f'{RAW}/cyclones/storm/STORMV4.zip')
cols = ['year', 'month', 'tcnum', 'step', 'basin', 'lat', 'lon', 'pres', 'vmax', 'rmax', 'cat', 'landfall', 'dist2land']
for b in ['EP', 'NA', 'NI', 'SI', 'SP', 'WP']:
    parts = []
    for k in range(10):
        with Z.open(f'VERSIE4/STORM_DATA_IBTRACS_{b}_1000_YEARS_{k}.txt') as f:
            a = pd.read_csv(f, header=None, names=cols).to_numpy(np.float64)
        a[:, 0] += 1000 * k
        parts.append(a)
    a = np.concatenate(parts)
    np.savez_compressed(
        f'{RAW}/cyclones/storm/storm_{b}.npz',
        **{
            c: a[:, i].astype(np.float32 if c in ('lat', 'lon', 'pres', 'vmax', 'rmax', 'dist2land') else np.int32)
            for i, c in enumerate(cols)
        },
    )
    yrs = a[:, 0]
    key = a[:, 0] * 1000 + a[:, 2]
    nst = len(np.unique(key))
    print(
        b,
        a.shape,
        'years',
        int(yrs.min()),
        int(yrs.max()),
        'storms',
        nst,
        'per yr',
        nst / 10000,
        'vmax range',
        a[:, 8].min(),
        a[:, 8].max(),
        'rmax',
        np.percentile(a[:, 9], [5, 50, 95]),
        flush=True,
    )
    for c in range(6):
        m = a[:, 10] == c
        if m.any():
            print('   cat', c, 'vmax min/max', a[m, 8].min(), a[m, 8].max())
    # month constant per storm?
    df = pd.DataFrame({'k': key, 'm': a[:, 1]})
    print('   months per storm >1:', (df.groupby('k').m.nunique() > 1).mean())
