"""Track preparation for the engine (docs/cyclone_engine.md): IBTrACS observed tracks and STORM synthetic tracks."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import numpy as np, pandas as pd

KT = 0.514444
ONE_MIN_AGENCIES = {'hurdat_atl', 'hurdat_epa', 'atcf', 'cphc'}
STORM_BASINS = ['EP', 'NA', 'NI', 'SI', 'SP', 'WP']


def _interp_group(t, v):
    ok = np.isfinite(v)
    if ok.sum() == 0:
        return v
    out = v.copy()
    if ok.sum() >= 2:
        inside = (t >= t[ok].min()) & (t <= t[ok].max())
        out[inside] = np.interp(t[inside], t[ok], v[ok])
    return out


def ibtracs_tracks(y0=1929, y1=2020):
    from engine import willoughby_rmax

    d = pd.read_parquet(f'{RAW}/cyclones/ibtracs/ibtracs_main.parquet')
    d['sidyear'] = d.SID.str[:4].astype(int)
    d = d[(d.sidyear >= y0) & (d.sidyear <= y1)].copy()
    d = d.sort_values(['SID', 'ISO_TIME']).drop_duplicates(['SID', 'ISO_TIME'])
    wmo = d.WMO_WIND.values.astype(float)
    conv = ~d.WMO_AGENCY.isin(ONE_MIN_AGENCIES).values
    wmo = np.where(conv, wmo / 0.88, wmo)
    v = np.where(np.isfinite(d.USA_WIND.values), d.USA_WIND.values, wmo) * KT
    p = np.where(np.isfinite(d.USA_PRES.values), d.USA_PRES.values, d.WMO_PRES.values)
    d['v'] = v
    d['p'] = p
    d['t_h'] = (d.ISO_TIME - pd.Timestamp('1900-01-01')).dt.total_seconds() / 3600.0
    vv, pp = [], []
    for sid, g in d.groupby('SID', sort=False):
        t = g.t_h.values
        vv.append(_interp_group(t, g.v.values))
        pp.append(_interp_group(t, g.p.values))
    d['v'] = np.concatenate(vv)
    d['p'] = np.concatenate(pp)
    d = d[np.isfinite(d.v)].copy()
    lon = ((d.LON.values + 180) % 360) - 180
    rm = d.USA_RMW.values * 1.852
    rm = np.where(np.isfinite(rm) & (rm > 0), rm, willoughby_rmax(d.v.values, d.LAT.values))
    rm = np.clip(rm, 8, 200)
    d = d.reset_index(drop=True)
    sid = d.SID.values
    starts = np.r_[0, np.nonzero(sid[1:] != sid[:-1])[0] + 1]
    ends = np.r_[starts[1:], len(d)]
    sids = sid[starts]
    year = d.sidyear.values[starts]
    na = d.groupby('SID', sort=False).BASIN.apply(lambda b: (b == 'NA').any()).reindex(sids).values
    last_t = d.ISO_TIME.values[ends - 1]
    last = pd.DatetimeIndex(last_t)
    yh_slot = -np.ones(len(starts), int)
    yh_slot[na] = np.arange(na.sum())
    gbas = d.BASIN.values[starts]
    basin = np.array(
        [STORM_BASINS.index(b) if b in STORM_BASINS else STORM_BASINS.index('NA') for b in gbas]
    )  # SA -> NA (bookkeeping only)
    tr = dict(
        lat=d.LAT.values,
        lon=lon,
        vmax=d.v.values,
        rmax=rm,
        pres=d.p.values,
        t_h=d.t_h.values,
        starts=starts,
        ends=ends,
        year_idx=year - y0,
        yh_slot=yh_slot,
        basin=basin,
    )
    meta = pd.DataFrame(
        {'SID': sids, 'year': year, 'na': na, 'last_year': last.year, 'last_month': last.month, 'n': ends - starts}
    )
    return tr, meta


def storm_tracks(year_lo, year_hi, basins=STORM_BASINS, yh_basin='NA'):
    """STORM synthetic years [year_lo, year_hi) from the given basins; year_idx = year - year_lo."""
    cols = {}
    sl = []
    for b in basins:
        z = np.load(f'{RAW}/cyclones/storm/storm_{b}.npz')
        y = z['year']
        m = (y >= year_lo) & (y < year_hi)
        part = {k: z[k][m] for k in ['year', 'month', 'tcnum', 'step', 'lat', 'lon', 'pres', 'vmax', 'rmax']}
        part['basin'] = np.full(m.sum(), STORM_BASINS.index(b), np.int32)
        sl.append(part)
    a = {k: np.concatenate([p[k] for p in sl]) for k in sl[0]}
    key = a['basin'].astype(np.int64) * 10**8 + a['year'].astype(np.int64) * 1000 + a['tcnum']
    o = np.lexsort((a['step'], key))
    a = {k: v[o] for k, v in a.items()}
    key = key[o]
    starts = np.r_[0, np.nonzero(key[1:] != key[:-1])[0] + 1]
    ends = np.r_[starts[1:], len(key)]
    yh = a['basin'][starts] == STORM_BASINS.index(yh_basin)
    yh_slot = -np.ones(len(starts), int)
    yh_slot[yh] = np.arange(yh.sum())
    lon = ((a['lon'].astype(np.float64) + 180) % 360) - 180
    tr = dict(
        lat=a['lat'].astype(np.float64),
        lon=lon,
        vmax=a['vmax'].astype(np.float64) / 0.88,
        rmax=np.clip(a['rmax'].astype(np.float64), 8, 200),
        pres=a['pres'].astype(np.float64),
        t_h=a['step'].astype(np.float64) * 3.0,
        starts=starts,
        ends=ends,
        year_idx=(a['year'][starts] - year_lo).astype(np.int64),
        yh_slot=yh_slot,
        basin=a['basin'][starts].astype(np.int64),
    )
    meta = pd.DataFrame(
        {
            'basin': np.array(STORM_BASINS)[a['basin'][starts]],
            'year': a['year'][starts],
            'month': a['month'][starts],
            'tcnum': a['tcnum'][starts],
            'yh': yh,
        }
    )
    return tr, meta
