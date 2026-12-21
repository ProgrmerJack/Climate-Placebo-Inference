"""Interannual dependence of annual basin activity, STORM vs IBTrACS 1980-2019 (descriptive)."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import sys, json

sys.path.insert(0, f'{PIPE}/02_cyclone_placebos')
import numpy as np, pandas as pd, prep


def acf1(x):
    x = x - x.mean()
    return float((x[1:] * x[:-1]).sum() / (x * x).sum())


def vr10(x):
    m = np.convolve(x, np.ones(10) / 10, mode='valid')
    return float(m.var() / (x.var() / 10))


tr, meta = prep.ibtracs_tracks(1980, 2019)
d = pd.read_parquet(f'{RAW}/cyclones/ibtracs/ibtracs_main.parquet')
gb = d.sort_values(['SID', 'ISO_TIME']).groupby('SID').BASIN.first()
meta['basin'] = meta.SID.map(gb).values
v = tr['vmax']
res = {}
for b in prep.STORM_BASINS:
    # observed
    cnt = np.zeros(40)
    ace = np.zeros(40)
    for j in np.nonzero(meta.basin.values == b)[0]:
        vv = v[tr['starts'][j] : tr['ends'][j]]
        if vv.max() >= 18:
            cnt[meta.year.values[j] - 1980] += 1
            ace[meta.year.values[j] - 1980] += (vv[vv >= 18] ** 2).sum()
    z = np.load(f'{RAW}/cyclones/storm/storm_{b}.npz')
    key = z['year'].astype(np.int64) * 1000 + z['tcnum']
    vs = z['vmax'] / 0.88
    df = pd.DataFrame({'k': key, 'y': z['year'], 'v': vs, 'v2': np.where(vs >= 18, vs**2, 0)})
    g = df.groupby('k').agg(y=('y', 'first'), vm=('v', 'max'), a=('v2', 'sum'))
    sc = np.bincount(g.y[g.vm >= 18], minlength=10000).astype(float)
    sa = np.bincount(g.y, weights=g.a, minlength=10000)
    r = {}
    for name, o, s in [('count', cnt, sc), ('ace', ace, sa)]:
        win = s[: 10000 // 40 * 40].reshape(-1, 40)
        a1 = np.array([acf1(w) for w in win])
        vr = np.array([vr10(w) for w in win])
        r[name] = dict(
            obs_mean=float(o.mean()),
            storm_mean=float(s.mean()),
            obs_sd=float(o.std()),
            storm_sd=float(s.std()),
            obs_acf1=acf1(o),
            storm_acf1_full=acf1(s),
            storm_acf1_40y_p05_p50_p95=[float(q) for q in np.percentile(a1, [5, 50, 95])],
            obs_acf1_percentile_in_storm=float((a1 < acf1(o)).mean()),
            obs_vr10=vr10(o),
            storm_vr10_40y_p05_p50_p95=[float(q) for q in np.percentile(vr, [5, 50, 95])],
            obs_vr10_percentile_in_storm=float((vr < vr10(o)).mean()),
        )
    res[b] = r
json.dump(res, open(f'{DERIVED}/storm_placebo/dependence.json', 'w'), indent=1)
for b in res:
    for n in res[b]:
        x = res[b][n]
        print(
            b,
            n,
            'mean obs/storm %.1f/%.1f' % (x['obs_mean'], x['storm_mean']),
            'acf1 obs %.2f storm40 %s pct %.2f'
            % (x['obs_acf1'], np.round(x['storm_acf1_40y_p05_p50_p95'], 2), x['obs_acf1_percentile_in_storm']),
            'VR10 obs %.2f storm40 %s pct %.2f'
            % (x['obs_vr10'], np.round(x['storm_vr10_40y_p05_p50_p95'], 2), x['obs_vr10_percentile_in_storm']),
        )
