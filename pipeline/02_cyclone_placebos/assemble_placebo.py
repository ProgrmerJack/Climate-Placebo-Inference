"""Assemble STORM placebo exposure panels (docs/cyclone_engine.md, 'Placebo windows') for the cases that met the fidelity criterion.
Usage: assemble_placebo.py CASE [CASE ...]  (CASE in YH, Krichene, Choi)."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, json

sys.path.insert(0, f'{PIPE}/02_cyclone_placebos')
import numpy as np, engine, common

OUT = f'{DERIVED}/storm_placebo'
cases = sys.argv[1:]
G = engine.load_grid(with_pop=True)
ncs = np.bincount(G['state'][G['state'] >= 0], minlength=G['nstate']).astype(float)
ncc = np.bincount(G['country'][G['country'] >= 0], minlength=G['ncountry']).astype(float)
popc = np.zeros((G['ncountry'], 4))
for e in range(4):
    m = G['country'] >= 0
    popc[:, e] = np.bincount(G['country'][m], weights=G['pop'][e][m], minlength=G['ncountry'])
chunks = [np.load(f'{OUT}/storm_chunk_{k}.npz') for k in range(10)]
obs = np.load(f'{OUT}/observed_engine.npz')
BAS = ['EP', 'NA', 'NI', 'SI', 'SP', 'WP']


def obs_stats(P):
    """pooled and per-unit mean/sd of the paper's observed exposure (unit = first axis)"""
    Pf = np.where(np.isfinite(P), P, np.nan)
    ax = tuple(range(1, P.ndim)) if P.ndim > 1 else None
    return dict(
        obs_mean_pooled=np.nanmean(Pf),
        obs_sd_pooled=np.nanstd(Pf),
        obs_mean_unit=np.nanmean(Pf, axis=1),
        obs_sd_unit=np.nanstd(Pf, axis=1),
    )


summary = {}
if 'YH' in cases:
    L = 86
    states = list(obs['yh_states'])
    yh_sum = np.concatenate([c['yh_sum'] for c in chunks])
    yy = np.concatenate([c['yh_year'] for c in chunks])
    mm = np.concatenate([c['yh_month'] for c in chunks])
    full = common.yh_from_storms(yh_sum, ncs, G['states'], states, yy, mm, 0, 10000)  # (36, 120000)
    nw = 10000 // L
    X = full[:, : nw * L * 12].reshape(len(states), nw, L * 12).transpose(1, 0, 2).astype(np.float32)
    st = obs_stats(obs['yh_paper'])
    np.savez_compressed(
        f'{OUT}/placebo_YH.npz',
        exposure=X,
        states=np.array(states),
        month_equiv=np.array([f'{1930 + i // 12}-{i % 12 + 1:02d}' for i in range(L * 12)]),
        synthetic_years=np.arange(nw * L).reshape(nw, L),
        **st,
        observed_engine=obs['yh_engine'].astype(np.float32),
        observed_paper=obs['yh_paper'].astype(np.float32),
        note=(
            'YH maxs analogue (m/s): state-month max over storms (assigned to their STORM month) of the state-mean '
            'storm-max wind, STORM v4 NA basin, engine of docs/cyclone_engine.md. exposure[window, state, month]; window w = '
            'synthetic years 86w..86w+85; month index 0 = 1930-01 equivalent. UNSCALED; obs_* = moments of the '
            'maximum winds in the paper, for the rescaling.'
        ),
    )
    summary['YH'] = dict(
        windows=nw,
        shape=list(X.shape),
        mean=float(X.mean()),
        sd=float(X.std()),
        share_nonzero=float((X > 0).mean()),
        obs_mean=float(st['obs_mean_pooled']),
        obs_sd=float(st['obs_sd_pooled']),
    )

if 'Krichene' in cases:
    L = 66
    kc = list(obs['kr_countries'])
    ci = [G['isos'].index(c) for c in kc]
    kr = np.concatenate([c['kr'] for c in chunks]).astype(np.float64)  # (10000, ncountry, 4, 6)
    nw = 10000 // L
    ep = engine.epoch_index(np.arange(1950, 2016))
    X = np.zeros((nw, len(ci), L))
    Xb = np.zeros((nw, len(ci), L, 6))
    for p in range(L):
        yrs = np.arange(nw) * L + p
        num = kr[yrs][:, ci, ep[p], :]  # (nw, 41, 6)
        Xb[:, :, p, :] = num / popc[ci, ep[p]][None, :, None]
    X = Xb.sum(axis=3)
    st = obs_stats(obs['kr_paper'])
    np.savez_compressed(
        f'{OUT}/placebo_Krichene.npz',
        exposure=X.astype(np.float32),
        exposure_by_basin=Xb.astype(np.float32),
        basins=np.array(BAS),
        countries=np.array(kc),
        year_equiv=np.arange(1950, 2016),
        synthetic_years=np.arange(nw * L).reshape(nw, L),
        **st,
        observed_engine=obs['kr_engine'].astype(np.float32),
        observed_paper=obs['kr_paper'].astype(np.float32),
        note=(
            'Krichene exposure analogue: share of country population (GHS-POP epoch of the equivalent year) within '
            'the >=34 kn footprint, summed over storms of the synthetic year; STORM v4 all basins. exposure[window, '
            'country, year]; exposure_by_basin[..., basin] is additive (sum over basins = exposure), so leave-one-'
            'basin-out = exposure - exposure_by_basin[..., b]. UNSCALED.'
        ),
    )
    summary['Krichene'] = dict(
        windows=nw,
        shape=list(X.shape),
        mean=float(X.mean()),
        sd=float(X.std()),
        share_nonzero=float((X > 0).mean()),
        obs_mean=float(st['obs_mean_pooled']),
        obs_sd=float(st['obs_sd_pooled']),
    )

if 'Choi' in cases:
    L = 40
    cc = list(obs['choi_countries'])
    ok = np.array([c in G['isos'] for c in cc])
    gi = np.array([G['isos'].index(c) if c in G['isos'] else 0 for c in cc])
    ch = np.concatenate([c['ch'] for c in chunks])  # (10000, ncountry, 3, 7)
    nw = 10000 // L
    S = ch[: nw * L][:, gi] / ncc[gi][None, :, None, None] * 100.0  # (years, nC, 3, 7)
    S[:, ~ok] = np.nan
    S = S.reshape(nw, L, len(cc), 3, 7).transpose(0, 2, 1, 3, 4)  # (nw, nC, L, 3, 7)
    X = S[..., 6]
    Xlo = S[..., :6]
    P = obs['choi_paper']
    st = obs_stats(P.reshape(P.shape[0], -1))
    st_bin = {f'obs_mean_pooled_bin': np.nanmean(P, axis=(0, 1)), 'obs_sd_pooled_bin': np.nanstd(P, axis=(0, 1))}
    np.savez_compressed(
        f'{OUT}/placebo_Choi.npz',
        exposure=X.astype(np.float32),
        exposure_leave_one_basin_out=Xlo.astype(np.float32),
        basins=np.array(BAS),
        countries=np.array(cc),
        year_equiv=np.arange(1980, 2020),
        bins=np.array(['ts_v2', 'cat1_v2', 'cat3_v2']),
        synthetic_years=np.arange(nw * L).reshape(nw, L),
        **st_bin,
        observed_engine=obs['choi_engine'].astype(np.float32),
        observed_paper=P.astype(np.float32),
        note=(
            'Choi exposure analogue: percent of country 0.1-deg land cells whose annual max wind (all storms, STORM v4 '
            'all basins) is in [18,33), [33,50), [50,inf) m/s. exposure[window, country, year, bin]; '
            'exposure_leave_one_basin_out[..., b] omits basin b. UNSCALED.'
        ),
    )
    summary['Choi'] = dict(
        windows=nw,
        shape=list(X.shape),
        mean_bin=[float(np.nanmean(X[..., b])) for b in range(3)],
        sd_bin=[float(np.nanstd(X[..., b])) for b in range(3)],
        obs_mean_bin=[float(v) for v in st_bin['obs_mean_pooled_bin']],
        obs_sd_bin=[float(v) for v in st_bin['obs_sd_pooled_bin']],
    )
json.dump(summary, open(f'{OUT}/placebo_summary.json', 'w'), indent=1)
print(json.dumps(summary, indent=1))
