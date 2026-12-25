"""Global temperature: how much of the study's estimates rests on single episodes? Added last, after all other results were known.
1860-2019: four of the largest warm shocks fall in the two world wars (1914, 1915, 1940 and 1941), and output collapsed in the years that followed.
1960-2019: warm shocks in 1977 and 1981 came shortly before or during the second oil crisis and the disinflation of the early 1980s. The study names the
shocks of 1940 and 1977, leaves out single years and uses shorter samples; here whole episodes are left out. The wars were chosen because of what they are;
the years 1977-1981 were found by leaving out every block of five years, so the same search is applied to every simulated climate.
Parts: L and S (the country panels of 1860-2019 and 1960-2019): (1) the largest shocks; (2) the panels without several sets of years as years of the shock,
and the study's own shorter samples (two lags, cut as in its code): estimates and simulation-based p-values of no effect, US$185 and US$1,207 per tonne, for
control climates and with the actual forced history, and the responses in years 0 to 10; (3) the estimates without every possible block of years (seven for
1860-2019, five for 1960-2019) and without 200 random pairs of blocks of five and seven years outside the wars; (4) the change caused by leaving out the
wars, and the largest change caused by any five years in 1960-2019, compared with the simulated climates; (5) for 1860-2019, the study's regression of world
output. The study's world series falls by 15 log points in 1869, when the median country grew; the sets that start in 1874 keep this jump out of all
variables. R0 to R5: how many times as probable the re-estimated response of 1860-2019 is if US$1,207 is true rather than US$185 (densities as in
exaggeration.py), with all years, without the war years and from 1946 on, for control climates and with the actual forced history.
Measures: the response in year six and the mean response over years two to six.
Usage: python ... <part> | report; without arguments everything (each part 3 to 10 minutes). Output results/influential_years.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, sys, numpy as np, pandas as pd
from bk_panel import USD2020, WARS

EX = {'__file__': f'{ROOT}/pipeline/05_robustness/exaggeration.py', '__name__': 'exaggeration'}
exec(open(EX['__file__']).read().split('def panel(part)')[0], EX)  # Panel, CFG, forced, density, scc_curve
ns = {'__file__': __file__}
exec(
    'from paths import *\n'
    + open(f'{ROOT}/pipeline/05_robustness/global_temperature_identical_processing.py')
    .read()
    .split('res = {}\nact = {}')[0]
    .split('"""', 2)[2],
    ns,
)
span = lambda a, b: list(range(a, b + 1))
W1, W2, FOUR = [y for y in WARS if y < 1930], [y for y in WARS if y > 1930], [1914, 1915, 1940, 1941]
# name: (years left out as years of the shock, options: lags, upto = last year of the outcomes, censor = shocks of these years set to zero as well)
SETS = {
    'L': {
        'all years': ([], {}),
        'without both wars': (list(WARS), {}),
        'without both wars, shocks set to zero': (list(WARS), {'censor': True}),
        'without 1914-1919 and 1939-1946': (span(1914, 1919) + span(1939, 1946), {}),
        'without 1914-1918 and 1940-1945': (W1 + span(1940, 1945), {}),
        'without both wars and the six years before each': (span(1908, 1918) + span(1933, 1945), {}),
        'without 1914-1918': (W1, {}),
        'without 1939-1945': (W2, {}),
        'without 1914, 1915, 1940 and 1941': (FOUR, {}),
        'without the other eight war years': ([y for y in WARS if y not in FOUR], {}),
        'without 1940': ([1940], {}),
        'without 1929-1933': (span(1929, 1933), {}),
        'without 1918-1920 and 1929-1933': (span(1918, 1920) + span(1929, 1933), {}),
        'without 1973-1975 and 1979-1982': (span(1973, 1975) + span(1979, 1982), {}),
        'from 1874': (span(1860, 1873), {}),
        'from 1874, without both wars': (span(1860, 1873) + list(WARS), {}),
        'up to 1945': (span(1946, 2019), {}),
        'up to 1945, without both wars': (span(1946, 2019) + list(WARS), {}),
        'from 1946': (span(1860, 1945), {}),
        'from 1950': (span(1860, 1949), {}),
        'study sample 1860-1928': ([], {'lags': 2, 'upto': 1928}),
        'study sample 1940-2019': (span(1860, 1941), {'lags': 2}),
    },
    'S': {
        'all years': ([], {}),
        'without 1977-1981': (span(1977, 1981), {}),
        'without 1977': ([1977], {}),
        'without 1979-1982': (span(1979, 1982), {}),
        'study sample 1980-2019': (span(1960, 1982), {}),
        'study sample 1960-2007': ([], {'upto': 2007}),
    },
}
MAIN = {'L': ('all years', 'without both wars', 'from 1946'), 'S': ('all years', 'without 1977-1981')}
RATIOS = [(a, b) for a in MAIN['L'] for b in ('control', 'with_actual_forcing')]
PARTS = ['L', 'S'] + [f'R{i}' for i in range(len(RATIOS))]
H, pval = range(2, 7), ns['pval']


def measures(b):
    """b: (..., years 2-6, estimate and s.e.) -> year six and mean of years 2-6, each raw and studentized"""
    m = b[..., 0].mean(-1)
    return {'year_6_raw': b[..., 4, 0], 'year_6_stud': b[..., 4, 0] / b[..., 4, 1], 'years_2_to_6_raw': m} | {
        'years_2_to_6_stud': m / b[..., 1].mean(-1)
    }


def pvalues(ob, sims):
    a = measures(ob)
    return {k: {q: pval(x, a[q]) for q, x in measures(s).items()} for k, s in sims.items()}


def summary(ob, sims):
    return {
        'year_6': [float(x) for x in ob[4]],
        'mean_loss_years_2_to_6': float(-ob[:, 0].mean()),
        'p_no_effect': pvalues(ob, sims),
    }


def setup(k):
    f, t, v, _, L = EX['CFG'][k]
    irf = pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t')['b' + v].values
    P = EX['Panel'](f'{RAW}/bilal_kanzig/{f}', k, irf)
    F, W = EX['forced'](k, ns), ns['windows'](L)
    build = ns['shock60'] if k == 'S' else ns['shockL']
    SH = {q: np.array([build(w + x) for _, w in W]) for q, x in (('control', 0 * F), ('with_actual_forcing', F))}
    c = json.load(open(f'{RESULTS}/bk_panel_scc.json'))['1960_2019' if k == 'S' else '1860_2019']['scc_by_multiple']
    m, s = np.array(sorted((float(a), b) for a, b in c.items())).T
    return P, SH, [m_ for m_, _ in W], [float(np.interp(x, s, m)) for x in (185.0 * USD2020, 1206.97)]


def fits(P, SH, skip, hs=H, m=0.0, censor=False, lags=None, upto=None):
    """estimates for the observed and the simulated climates without the years in skip, with m times the published effect removed from output"""
    keep = P.P, P.Y0
    P.P = lags or P.P
    if upto:
        P.Y0 = np.where((np.arange(P.y0 - 1, P.y1 + 1) > upto)[:, None], np.nan, P.Y0)
    P.skip = tuple(skip)
    pre = [P.prepare(h, m) for h in hs]
    c = (lambda s: np.where(np.isin(P.years, skip), 0.0, s)) if censor else (lambda s: s)
    ob = np.array([P.fit(q, c(P.shock)) for q in pre])
    sims = {k: np.stack([P.fit_many(q, c(s)) for q in pre], 1) for k, s in SH.items()}
    P.skip = ()
    P.P, P.Y0 = keep
    return ob, sims


def ratio(i):
    """density of the re-estimated response if US$1,207 is true, divided by its density if US$185 is true; 95% interval from resampling climate models"""
    name, q = RATIOS[i]
    P, SH, mods, _ = setup('L')
    f, t, v, tv, _ = EX['CFG']['L']
    g, s = EX['scc_curve'](pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t'), v, tv)
    ms = [float(np.interp(x, s, g)) for x in (185 * USD2020, 1207)]  # as in exaggeration.py
    skip = SETS['L'][name][0]
    ob = measures(fits(P, {}, skip)[0])
    base, own = P.effect(P.shock), P.effect
    P.skip = tuple(skip)
    sims = []
    for m in ms:
        r = []
        for x in SH[q]:
            e = m * (base - own(x))
            P.effect = lambda _s: e
            r.append([P.fit(P.prepare(h, 1.0), x) for h in H])
            P.effect = own
        sims.append(measures(np.array(r)))
    um = np.unique(mods)
    ix = [np.where(np.asarray(mods) == u)[0] for u in um]
    o = {}
    for k, x in ob.items():
        a, b, x = -sims[0][k], -sims[1][k], float(-x)
        r = np.random.default_rng(617)
        bs = []
        for _ in range(2000):
            j = np.concatenate([ix[u] for u in r.integers(0, len(um), len(um))])
            bs.append(EX['density'](b[j], x) / EX['density'](a[j], x))
        o[k] = {
            'estimate': x,
            'mean_if_185': float(a.mean()),
            'mean_if_1207': float(b.mean()),
            'times_as_probable_if_1207': EX['density'](b, x) / EX['density'](a, x),
            'CI': [float(z) for z in np.percentile(bs, [2.5, 97.5])],
        }
    return o


def panel(k):
    P, SH, _, ms = setup(k)
    s = pd.Series(P.shock, P.years)
    top = s.abs().sort_values(ascending=False).index[:12]
    o = {'shock_sd': float(s.std()), 'largest_shocks': {str(y): float(s[y]) for y in top}, 'country_panel': {}}
    if k == 'L':
        o['war_shocks'] = {str(y): float(s[y]) for y in WARS}
    keep = {}
    for name, (d, opt) in SETS[k].items():
        keep[name] = fits(P, SH, d, **opt)
        o['country_panel'][name] = summary(*keep[name])
        for lab, m in zip(('p_US$185', 'p_US$1,207'), ms):
            o['country_panel'][name][lab] = pvalues(*fits(P, SH, d, m=m, **opt))
        print(k, name, json.dumps(o['country_panel'][name]), flush=True)
    o['response_by_year'] = {}
    for name in MAIN[k]:
        ob, sims = fits(P, SH, SETS[k][name][0], range(11))
        o['response_by_year'][name] = {
            'loss': [float(-x) for x in ob[:, 0]],
            'se': [float(x) for x in ob[:, 1]],
            **{f'{q}_95%': np.percentile(-x[..., 0], [2.5, 97.5], axis=0).tolist() for q, x in sims.items()},
        }
    n, y0 = (5, 1962) if k == 'S' else (7, 1864)
    a = {q: x[..., 0].mean(1) for q, x in keep['all years'][1].items()}
    big = {q: np.zeros(len(x)) for q, x in a.items()}
    o['without_block_from'], o['block_length'] = {}, n
    for y in range(y0, 2021 - n):
        ob, sims = fits(P, SH if k == 'S' else {}, span(y, y + n - 1))
        o['without_block_from'][str(y)] = float(-ob[:, 0].mean())
        for q, x in sims.items():
            big[q] = np.maximum(big[q], np.abs(x[..., 0].mean(1) - a[q]))
    a0 = float(keep['all years'][0][:, 0].mean())
    if k == 'S':
        c = max(abs(-x - a0) for x in o['without_block_from'].values())
        o['largest_change_by_five_years'] = {'observed': c}
        for q, x in big.items():
            o['largest_change_by_five_years'][q] = {
                'median': float(np.median(x)),
                'share_at_least_as_large': float(np.mean(x >= c)),
            }
        return o
    r = np.random.default_rng(1914)
    pairs = []
    while len(pairs) < 200:
        i, j = int(r.integers(1864, 2016)), int(r.integers(1864, 2014))
        x = set(span(i, i + 4)) | set(span(j, j + 6))
        if len(x) == 12 and not x & set(WARS):
            pairs.append(float(-fits(P, {}, sorted(x))[0][:, 0].mean()))
    o['without_12_other_years'] = {
        'n': len(pairs),
        'min': min(pairs),
        'max': max(pairs),
        'quantiles_2.5_50_97.5': [float(q) for q in np.percentile(pairs, [2.5, 50, 97.5])],
    }
    (o0, s0), (o1, s1) = keep['all years'], keep['without both wars']
    c = o1[:, 0].mean() - o0[:, 0].mean()
    o['change_without_wars'] = {'observed': float(c)}
    for q in SH:
        x = s1[q][..., 0].mean(1) - s0[q][..., 0].mean(1)
        o['change_without_wars'][q] = {
            'sd': float(x.std(ddof=1)),
            'share_at_least_as_large': float(np.mean(np.abs(x) >= abs(c))),
        }
    PRE = {h: (a_.copy(), b.copy()) for h, (a_, b) in ns['PRE'].items()}
    o['world_output'] = {}
    dy = np.r_[np.nan, np.diff(ns['lyL'])]
    med = float(np.nanmedian(np.diff(P.Y0, axis=0)[1869 - P.y0]))
    o['growth_in_1869'] = {'world_series': float(dy[1869 - P.y0]), 'median_country': med}
    for name in (
        'all years',
        'without both wars',
        'without 1914-1918',
        'without 1939-1945',
        'from 1874',
        'from 1874, without both wars',
        'from 1946',
    ):
        for h, (a_, b) in PRE.items():
            ns['PRE'][h] = (a_, b & ~np.isin(ns['YL'], SETS['L'][name][0]))
        ob = np.array([ns['lpl'](ns['shL0'], h=h) for h in H])
        o['world_output'][name] = summary(
            ob, {q: np.array([[ns['lpl'](x, h=h) for h in H] for x in z]) for q, z in SH.items()}
        )
        print('world output', name, json.dumps(o['world_output'][name]), flush=True)
    return o


for a in sys.argv[1:] or PARTS + ['report']:
    if a != 'report':
        json.dump(
            ratio(int(a[1:])) if a[0] == 'R' else panel(a), open(f'{RESULTS}/_influential_{a}.json', 'w'), indent=1
        )
        print(a, 'done', flush=True)
        continue
    rd = {p: json.load(open(f'{RESULTS}/_influential_{p}.json')) for p in PARTS}
    out = {'war_years': [int(y) for y in WARS], '1860_2019': rd['L'], '1960_2019': rd['S']}
    out['1860_2019']['times_as_probable_if_1207'] = {
        n: {q: rd[f'R{RATIOS.index((n, q))}'] for q in ('control', 'with_actual_forcing')} for n in MAIN['L']
    }
    json.dump(out, open(f'{RESULTS}/influential_years.json', 'w'), indent=1)
    [_os.remove(f'{RESULTS}/_influential_{p}.json') for p in PARTS]
    print('report done')
