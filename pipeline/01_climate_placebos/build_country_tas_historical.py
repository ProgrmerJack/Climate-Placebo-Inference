"""CMIP6 historical annual tas, 1850-2014, aggregated to BHM countries exactly as build_country_tas_picontrol.py (same shapefile, population
weights and nearest-cell rule), and the area-weighted global mean of the same fields. Where the member also has an SSP2-4.5 run, the global mean
is continued to 2021. Models: those meeting the global-temperature fidelity criterion; first TAS_MEMBERS members (default 1) in catalogue order, members that
also have an SSP2-4.5 run first.
Output: data/derived/bhm_country_tas_historical/btas_<model>_<member>.npz (iso, years, T, gyears, G).
Worker partition via TAS_WORKER=k/n."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json

# country cells and weights: reuse the code of build_country_tas_picontrol.py up to the catalogue query
exec(open(f'{ROOT}/pipeline/01_climate_placebos/build_country_tas_picontrol.py').read().split("cat = pd.read_csv")[0])
OUT = f'{DERIVED}/bhm_country_tas_historical'
os.makedirs(OUT, exist_ok=True)
Y0, Y1 = 1850, 2014
NMEM = int(os.environ.get('TAS_MEMBERS', 1))
bk = json.load(open(f'{RESULTS}/pi_bk.json'))['gate']
ok = {m for m, v in bk.items() if isinstance(v, dict) and v['pass']}
cat = pd.read_csv(f'{DATA}/catalog/pangeo-cmip6.csv')
q = cat[
    (cat.experiment_id == 'historical') & (cat.table_id == 'Amon') & (cat.variable_id == 'tas') & cat.source_id.isin(ok)
]
jobs = []
for model, g in q.groupby('source_id'):
    g = g.sort_values('grid_label', key=lambda s: s.map({'gr': 0, 'gn': 1}).fillna(2)).drop_duplicates('member_id')
    ss = set(
        cat[
            (cat.experiment_id == 'ssp245')
            & (cat.table_id == 'Amon')
            & (cat.variable_id == 'tas')
            & (cat.source_id == model)
        ].member_id
    )
    g = pd.concat([g[g.member_id.isin(ss)], g[~g.member_id.isin(ss)]])  # members continued by SSP2-4.5 first
    jobs += [(k, model, mem, zs) for k, (mem, zs) in enumerate(list(zip(g.member_id, g.zstore))[:NMEM])]
jobs = [j[1:] for j in sorted(jobs)]  # first members of all models first
fs = gcsfs.GCSFileSystem(token='anon')
WK, NW = map(int, os.environ.get('TAS_WORKER', '0/1').split('/'))
print('jobs', len(jobs), flush=True)
for ji, (model, mem, zs) in enumerate(jobs):
    fn = f'{OUT}/btas_{model}_{mem}.npz'
    if os.path.exists(fn) or ji % NW != WK:
        continue
    for attempt in range(3):
        try:
            ds = xr.open_zarr(fs.get_mapper(zs), consolidated=True)
            yr = ds.time.dt.year.values
            v = ds.tas.isel(time=np.where((yr >= Y0) & (yr <= Y1))[0])
            yr = v.time.dt.year.values
            lat = ds.lat.values
            lon = np.mod(ds.lon.values, 360)
            if lat.ndim != 1:
                raise ValueError('curvilinear grid')
            uy, cnt = np.unique(yr, return_counts=True)
            assert (cnt == 12).all() and (np.diff(uy) == 1).all(), 'incomplete years'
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
            M = sparse.csr_matrix((vals, (rows, cols)), shape=(len(ISOS), len(lat) * len(lon)))
            ct = []
            aw = (np.cos(np.deg2rad(lat))[:, None] * np.ones((1, len(lon)))).ravel()
            aw = (aw / aw.sum()).astype(np.float64)
            gm = []
            ck = ds.tas.encoding.get('chunks', (600,))[0]
            first = int(np.where((ds.time.dt.year.values >= Y0))[0][0])
            edges = [0] + [e for e in range(ck - first % ck, v.shape[0], ck)] + [v.shape[0]]
            for a, z_ in zip(edges[:-1], edges[1:]):  # read along the store's own chunks, each once
                x = v.isel(time=slice(a, z_)).values.reshape(-1, len(lat) * len(lon)).astype(np.float32)
                ct.append((M @ x.T).T)
                gm.append(x @ aw)
            ct = np.concatenate(ct).reshape(-1, 12, len(ISOS)).mean(1) - 273.15
            G = np.concatenate(gm).reshape(-1, 12).mean(1)
            gy = uy
            sq = cat[
                (cat.experiment_id == 'ssp245')
                & (cat.table_id == 'Amon')
                & (cat.variable_id == 'tas')
                & (cat.source_id == model)
                & (cat.member_id == mem)
            ]
            if len(sq) and uy[-1] == 2014:
                d2 = xr.open_zarr(fs.get_mapper(sq.zstore.iloc[0]), consolidated=True)
                y2 = d2.time.dt.year.values
                v2 = d2.tas.isel(time=np.where((y2 >= 2015) & (y2 <= 2021))[0])
                if v2.shape[0] == 84 and v2.shape[1] * v2.shape[2] == len(aw):
                    G = np.r_[G, (v2.values.reshape(84, -1).astype(np.float32) @ aw).reshape(7, 12).mean(1)]
                    gy = np.arange(uy[0], 2022)
            np.savez(fn, iso=np.array(ISOS), years=uy, T=ct.astype(np.float32), gyears=gy, G=G, store=zs)
            print(model, mem, ct.shape, flush=True)
            break
        except Exception as ex:
            print(model, mem, 'attempt', attempt, 'FAILED', repr(ex)[:160], flush=True)
