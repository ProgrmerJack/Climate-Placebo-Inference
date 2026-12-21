"""Engine applied to observed IBTrACS tracks -> each paper's exposure over its sample. Saves data/derived/storm_placebo/observed_engine.npz."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, time

sys.path.insert(0, f'{PIPE}/02_cyclone_placebos')
import numpy as np, pandas as pd, engine, prep, common

t = time.time()
G = engine.load_grid(with_pop=True)
tr, meta = prep.ibtracs_tracks(y0=common.Y0, y1=2020)
nyears = 2020 - common.Y0 + 1
yh, krb, chb = engine.run(tr, G, nyears)
kr = krb.sum(axis=3)
ch = chb[..., engine.NB]
print('engine run', time.time() - t, flush=True)
ncs = np.bincount(G['state'][G['state'] >= 0], minlength=G['nstate']).astype(float)
ncc = np.bincount(G['country'][G['country'] >= 0], minlength=G['ncountry']).astype(float)
# YH
states, Myh = common.yh_observed()
na = meta.na.values
slots = tr['yh_slot'][na]
yh_sum = yh[slots]
E_yh = common.yh_from_storms(
    yh_sum, ncs, G['states'], states, meta.last_year.values[na], meta.last_month.values[na], 1930, 86
)
# Krichene
kr_c, Mkr = common.kr_observed()
ci = [G['isos'].index(c) for c in kr_c]
years = np.arange(1950, 2016)
ep = engine.epoch_index(years)
popc = np.zeros((G['ncountry'], 4))
for e in range(4):
    popc[:, e] = np.bincount(
        G['country'][G['country'] >= 0], weights=G['pop'][e][G['country'] >= 0], minlength=G['ncountry']
    )
E_kr = np.zeros((len(ci), len(years)))
for j, y in enumerate(years):
    E_kr[:, j] = kr[y - common.Y0, ci, ep[j]] / popc[ci, ep[j]]
# Choi
ch_c, Mch = common.choi_observed()
miss = [c for c in ch_c if c not in G['isos']]
print('Choi countries not on grid:', miss)
E_ch = np.full(Mch.shape, np.nan)
for i, c in enumerate(ch_c):
    if c in G['isos']:
        g = G['isos'].index(c)
        E_ch[i] = ch[1980 - common.Y0 : 2020 - common.Y0, g, :] / ncc[g] * 100
np.savez_compressed(
    f'{DERIVED}/storm_placebo/observed_engine.npz',
    yh_engine=E_yh,
    yh_paper=Myh,
    yh_states=np.array(states),
    yh_months=np.arange(1032),
    kr_engine=E_kr,
    kr_paper=Mkr,
    kr_countries=np.array(kr_c),
    kr_years=years,
    choi_engine=E_ch,
    choi_paper=Mch,
    choi_countries=np.array(ch_c),
    choi_years=np.arange(1980, 2020),
    choi_bins=np.array(['ts_v2 [18,33) m/s', 'cat1_v2 [33,50) m/s', 'cat3_v2 >=50 m/s']),
    note='engine = ENGINE.md (IBTrACS v04r01); paper = each paper\'s own observed exposure; units: YH m/s (state-month), Krichene share of population (country-year), Choi percent of land cells (country-year-bin)',
)
print('saved', time.time() - t)
