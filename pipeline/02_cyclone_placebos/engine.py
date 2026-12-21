"""One parametric wind-field engine (docs/cyclone_engine.md): Holland (1980) profile + Lin & Chavas-type background flow,
0.1-degree grid, 300 km cutoff; storm footprints aggregated on the fly to
  - YH: per-storm sum of footprint wind over each US state's cells (state mean = sum / n cells),
  - Krichene: per-year, per-country population (4 GHS epochs) in cells with storm footprint >= 34 kn, summed over storms,
  - Choi: per-year, per-country count of cells whose annual max wind is in [18,33), [33,50), [50,inf) m/s.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import numpy as np
from numba import njit

KM_PER_DEG = 111.195
RCUT = 300.0
NEAR = 300.0
KT34 = 34 * 0.514444
GRID = f'{RAW}/cyclones/grid_units.npz'
EPOCHS = np.array([1975, 1990, 2000, 2015])


def epoch_index(year):
    """nearest GHS epoch, ties to the earlier one"""
    year = np.asarray(year)
    d = np.abs(year[..., None] - EPOCHS[None, :])
    return np.argmin(d, axis=-1)


def load_grid(with_pop=True):
    z = np.load(GRID, allow_pickle=True)
    C, S = z['C'], z['S']
    land = (C >= 0) | (S >= 0)
    rows, cols = np.nonzero(land)
    cid = -np.ones(C.shape, np.int32)
    cid[rows, cols] = np.arange(len(rows), dtype=np.int32)
    country = C[rows, cols].astype(np.int32)
    state = S[rows, cols].astype(np.int32)
    lat = 90 - 0.05 - 0.1 * rows
    lon = -180 + 0.05 + 0.1 * cols
    pop = np.zeros((4, len(rows)))
    if with_pop:
        for e, y in enumerate(EPOCHS):
            P = np.load(f'{RAW}/cyclones/ghspop/ghspop_E{y}_0p1.npy')
            pop[e] = P[rows, cols]
    near = near_raster(lat, lon)
    return dict(
        cid=cid,
        country=country,
        state=state,
        pop=pop,
        near=near,
        isos=list(z['isos']),
        states=list(z['states']),
        ncountry=len(z['isos']),
        nstate=len(z['states']),
        cell_lat=lat,
        cell_lon=lon,
    )


def near_raster(lat, lon, cache=f'{RAW}/cyclones/near300.npy'):
    """boolean raster: cell centre within NEAR km of any land/unit cell"""
    import os

    if os.path.exists(cache):
        return np.load(cache)
    from scipy.spatial import cKDTree

    def xyz(la, lo):
        la, lo = np.radians(la), np.radians(lo)
        return np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])

    tree = cKDTree(xyz(lat, lon))
    R = np.zeros((1800, 3600), bool)
    gl = 90 - 0.05 - 0.1 * np.arange(1800)
    go = -180 + 0.05 + 0.1 * np.arange(3600)
    chord = 2 * np.sin(NEAR / 6371.0 / 2)
    for r0 in range(0, 1800, 100):
        LA, LO = np.meshgrid(gl[r0 : r0 + 100], go, indexing='ij')
        d, _ = tree.query(xyz(LA.ravel(), LO.ravel()), distance_upper_bound=chord * 1.0001)
        R[r0 : r0 + 100] = np.isfinite(d).reshape(LA.shape)
    np.save(cache, R)
    return R


@njit(cache=True)
def _translation(lat, lon, t_h, a, b, vx, vy):
    for i in range(a, b):
        i0 = i - 1 if i > a else i
        i1 = i + 1 if i < b - 1 else i
        if i1 == i0:
            vx[i] = 0.0
            vy[i] = 0.0
            continue
        dt = (t_h[i1] - t_h[i0]) * 3600.0
        if dt <= 0:
            vx[i] = 0.0
            vy[i] = 0.0
            continue
        dlon = lon[i1] - lon[i0]
        if dlon > 180:
            dlon -= 360
        if dlon < -180:
            dlon += 360
        cl = np.cos(np.radians(0.5 * (lat[i0] + lat[i1])))
        vx[i] = dlon * KM_PER_DEG * 1000.0 * cl / dt
        vy[i] = (lat[i1] - lat[i0]) * KM_PER_DEG * 1000.0 / dt


@njit(cache=True)
def _eval_point(plat, plon, vmax, rmax, pres, vtx, vty, cid, near, fp, touched, ntouch):
    r0 = int(np.floor((90.0 - plat) / 0.1))
    c0 = int(np.floor((plon + 180.0) / 0.1))
    if r0 < 0 or r0 >= 1800:
        return ntouch
    c0 = c0 % 3600
    if not near[r0, c0]:
        return ntouch
    # Holland B
    dp = 1010.0 - pres
    if np.isnan(pres) or dp < 1.0:
        B = 1.5
    else:
        B = 1.15 * np.e * vmax * vmax / (dp * 100.0)
        if B < 1.0:
            B = 1.0
        if B > 2.5:
            B = 2.5
    vt = np.sqrt(vtx * vtx + vty * vty)
    vm = vmax - 0.55 * vt
    if vm < 0.5 * vmax:
        vm = 0.5 * vmax
    nh = plat >= 0
    ang = np.radians(20.0) if nh else -np.radians(20.0)
    bgx = 0.55 * (vtx * np.cos(ang) - vty * np.sin(ang))
    bgy = 0.55 * (vtx * np.sin(ang) + vty * np.cos(ang))
    nr = int(np.ceil(RCUT / KM_PER_DEG / 0.1)) + 1
    for rr in range(r0 - nr, r0 + nr + 1):
        if rr < 0 or rr >= 1800:
            continue
        clat = 90.0 - 0.05 - 0.1 * rr
        dy = (clat - plat) * KM_PER_DEG
        if abs(dy) > RCUT:
            continue
        cosm = np.cos(np.radians(0.5 * (clat + plat)))
        if cosm < 0.01:
            cosm = 0.01
        nc = int(np.ceil(RCUT / (KM_PER_DEG * cosm) / 0.1)) + 1
        if nc > 1800:
            nc = 1800
        for cc0 in range(c0 - nc, c0 + nc + 1):
            cc = cc0 % 3600
            k = cid[rr, cc]
            if k < 0:
                continue
            clon = -180.0 + 0.05 + 0.1 * cc
            dl = clon - plon
            if dl > 180:
                dl -= 360
            if dl < -180:
                dl += 360
            dx = dl * KM_PER_DEG * cosm
            r = np.sqrt(dx * dx + dy * dy)
            if r > RCUT:
                continue
            if r < 0.1:
                r = 0.1
            x = (rmax / r) ** B
            vs = vm * np.sqrt(x * np.exp(1.0 - x))
            if nh:
                tx = -dy / r
                ty = dx / r
            else:
                tx = dy / r
                ty = -dx / r
            u = vs * tx + bgx
            v = vs * ty + bgy
            s = np.sqrt(u * u + v * v)
            if fp[k] == 0.0:
                touched[ntouch] = k
                ntouch += 1
            if s > fp[k]:
                fp[k] = s
    return ntouch


NB = 6  # basins EP, NA, NI, SI, SP, WP


@njit(cache=True)
def _bin(w, out, cy, c, v):
    if w >= 50.0:
        out[cy, c, 2, v] += 1
    elif w >= 33.0:
        out[cy, c, 1, v] += 1
    elif w >= 18.0:
        out[cy, c, 0, v] += 1


@njit(cache=True)
def _flush(cy, nyt, ytouched, ymaxb, ymark, cell_country, ch_out):
    for q in range(nyt):
        k = ytouched[q]
        c = cell_country[k]
        if c >= 0:
            wall = 0.0
            for b in range(NB):
                if ymaxb[b, k] > wall:
                    wall = ymaxb[b, k]
            _bin(wall, ch_out, cy, c, NB)
            for lo in range(NB):
                w = 0.0
                for b in range(NB):
                    if b != lo and ymaxb[b, k] > w:
                        w = ymaxb[b, k]
                _bin(w, ch_out, cy, c, lo)
        for b in range(NB):
            ymaxb[b, k] = 0.0
        ymark[k] = False


@njit(cache=True)
def run_storms(
    starts,
    ends,
    s_year,
    s_yh,
    s_basin,
    lat,
    lon,
    vmax,
    rmax,
    pres,
    t_h,
    cid,
    near,
    cell_country,
    cell_state,
    cell_pop,
    nstate,
    ncountry,
    nyears,
    step_km,
):
    """Storms must be sorted by s_year (index into the output year axis, 0..nyears-1).
    s_yh: YH output slot for the storm (-1 = not a YH storm). s_basin: genesis basin 0..NB-1 (bookkeeping only)."""
    ncell = cell_country.shape[0]
    fp = np.zeros(ncell)
    touched = np.zeros(ncell, np.int64)
    ymaxb = np.zeros((NB, ncell))
    ymark = np.zeros(ncell, np.bool_)
    ytouched = np.zeros(ncell, np.int64)
    nyt = 0
    nyh = 0
    for j in range(starts.shape[0]):
        if s_yh[j] >= 0 and s_yh[j] + 1 > nyh:
            nyh = s_yh[j] + 1
    yh_out = np.zeros((max(nyh, 1), nstate))
    kr_out = np.zeros((nyears, ncountry, 4, NB))  # additive over storms -> per genesis basin
    ch_out = np.zeros((nyears, ncountry, 3, NB + 1))  # [..., b] = all basins except b; [..., NB] = all basins
    vx = np.zeros(lat.shape[0])
    vy = np.zeros(lat.shape[0])
    cur_year = -1
    for j in range(starts.shape[0]):
        a = starts[j]
        b = ends[j]
        y = s_year[j]
        bas = s_basin[j]
        if y != cur_year:
            # flush annual max for Choi
            if cur_year >= 0:
                _flush(cur_year, nyt, ytouched, ymaxb, ymark, cell_country, ch_out)
            nyt = 0
            cur_year = y
        _translation(lat, lon, t_h, a, b, vx, vy)
        nt = 0
        for i in range(a, b):
            if i == b - 1:
                nsub = 1
            else:
                dlon = lon[i + 1] - lon[i]
                if dlon > 180:
                    dlon -= 360
                if dlon < -180:
                    dlon += 360
                cl = np.cos(np.radians(0.5 * (lat[i] + lat[i + 1])))
                dist = np.sqrt((dlon * KM_PER_DEG * cl) ** 2 + ((lat[i + 1] - lat[i]) * KM_PER_DEG) ** 2)
                nsub = int(np.ceil(dist / step_km))
                if nsub < 1:
                    nsub = 1
            for s in range(nsub):
                f = s / nsub
                if i == b - 1:
                    f = 0.0
                    i1 = i
                else:
                    i1 = i + 1
                dlon = lon[i1] - lon[i]
                if dlon > 180:
                    dlon -= 360
                if dlon < -180:
                    dlon += 360
                plon = lon[i] + f * dlon
                if plon >= 180:
                    plon -= 360
                if plon < -180:
                    plon += 360
                plat = lat[i] + f * (lat[i1] - lat[i])
                pv = vmax[i] + f * (vmax[i1] - vmax[i])
                pr = rmax[i] + f * (rmax[i1] - rmax[i])
                pp = pres[i] + f * (pres[i1] - pres[i])
                pvx = vx[i] + f * (vx[i1] - vx[i])
                pvy = vy[i] + f * (vy[i1] - vy[i])
                nt = _eval_point(plat, plon, pv, pr, pp, pvx, pvy, cid, near, fp, touched, nt)
        # aggregate storm footprint
        slot = s_yh[j]
        for q in range(nt):
            k = touched[q]
            w = fp[k]
            if slot >= 0:
                st = cell_state[k]
                if st >= 0:
                    yh_out[slot, st] += w
            c = cell_country[k]
            if c >= 0 and w >= KT34:
                for e in range(4):
                    kr_out[y, c, e, bas] += cell_pop[e, k]
            if not ymark[k]:
                ymark[k] = True
                ytouched[nyt] = k
                nyt += 1
            if w > ymaxb[bas, k]:
                ymaxb[bas, k] = w
            fp[k] = 0.0
    if cur_year >= 0:
        _flush(cur_year, nyt, ytouched, ymaxb, ymark, cell_country, ch_out)
    return yh_out, kr_out, ch_out


def willoughby_rmax(vmax_ms, lat):
    return 46.4 * np.exp(-0.0155 * vmax_ms + 0.0169 * np.abs(lat))


def run(tracks, G, nyears, step_km=20.0):
    """tracks: dict of arrays (point level: lat, lon, vmax, rmax, pres, t_h) and storm level (starts, ends, year_idx, yh_slot).
    Storms are re-ordered by year_idx (stable)."""
    o = np.argsort(tracks['year_idx'], kind='stable')
    return run_storms(
        tracks['starts'][o].astype(np.int64),
        tracks['ends'][o].astype(np.int64),
        tracks['year_idx'][o].astype(np.int64),
        tracks['yh_slot'][o].astype(np.int64),
        tracks['basin'][o].astype(np.int64),
        tracks['lat'].astype(np.float64),
        tracks['lon'].astype(np.float64),
        tracks['vmax'].astype(np.float64),
        tracks['rmax'].astype(np.float64),
        tracks['pres'].astype(np.float64),
        tracks['t_h'].astype(np.float64),
        G['cid'],
        G['near'],
        G['country'],
        G['state'],
        G['pop'],
        G['nstate'],
        G['ncountry'],
        nyears,
        step_km,
    )
