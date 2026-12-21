"""Download GHS-POP R2023A 30-arcsec (EPSG:4326) epochs and aggregate to a 0.1-degree global grid (sum of persons).
Output: data/raw/cyclones/ghspop/ghspop_E{epoch}_0p1.npy, shape (1800, 3600), row 0 = 90N..89.9N, col 0 = 180W..179.9W.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import os, sys, subprocess, numpy as np, rasterio
from rasterio.windows import Window

OUT = f'{RAW}/cyclones/ghspop'
for e in sys.argv[1:]:
    fn = f'{OUT}/ghspop_E{e}_0p1.npy'
    if os.path.exists(fn):
        continue
    z = f'{OUT}/E{e}.zip'
    url = f'https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/GHS_POP_GLOBE_R2023A/GHS_POP_E{e}_GLOBE_R2023A_4326_30ss/V1-0/GHS_POP_E{e}_GLOBE_R2023A_4326_30ss_V1_0.zip'
    if not os.path.exists(z + '.done'):
        subprocess.run(['curl', '-s', '-L', '-o', z, url], check=True)
        open(z + '.done', 'w').close()
    tif = [
        l.split()[-1]
        for l in subprocess.run(['unzip', '-l', z], capture_output=True, text=True).stdout.splitlines()
        if l.strip().endswith('.tif')
    ][0]
    with rasterio.open(f'/vsizip/{z}/{tif}') as src:
        print(e, src.shape, src.transform, src.nodata, flush=True)
        H, W = src.shape
        assert abs(src.transform.a - 1 / 120) < 1e-9
        x0 = src.transform.c
        y0 = src.transform.f
        out = np.zeros(1800 * 3600)
        lonc = x0 + (np.arange(W) + 0.5) / 120.0
        cc = np.floor((lonc + 180.0) / 0.1).astype(np.int64) % 3600
        step = 600
        for r in range(0, H, step):
            h = min(step, H - r)
            a = src.read(1, window=Window(0, r, W, h)).astype(np.float64)
            if src.nodata is not None:
                a[a == src.nodata] = 0
            a[~np.isfinite(a) | (a < 0)] = 0
            latc = y0 - (r + np.arange(h) + 0.5) / 120.0
            rr = np.clip(np.floor((90.0 - latc) / 0.1).astype(np.int64), 0, 1799)
            idx = (rr[:, None] * 3600 + cc[None, :]).ravel()
            out += np.bincount(idx, weights=a.ravel(), minlength=1800 * 3600)
        out = out.reshape(1800, 3600)
        print(e, 'total pop', out.sum() / 1e9, flush=True)
    np.save(fn, out.astype(np.float32))
    os.remove(z)
