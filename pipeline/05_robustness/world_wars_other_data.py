"""Global temperature, 1860-2019: does the dependence on the years of the two world wars hold in other data? The definition of the war years, the measure
(mean response over years two to six) and the reading were fixed before these data were used for this question. The study's country panel (Barro and Ursua's
output, NOAA temperature) is repeated with
  output: Maddison Project Database 2023, for all countries with annual data in at least 100 of the 160 years, and for the study's countries only;
  temperature: Berkeley Earth, HadCRUT5 (5.0.2.0), GISTEMP (from 1880), and CRUTEM5, which measures land only and so contains no ship data.
The newest versions of the two global records, NOAA 6.1 (ERSST version 6 instead of 5) and HadCRUT 5.2.0.0, whose ocean data treat the war years differently, were
added after the results with the other records were known.
Every temperature series passes through the study's filter; the simulated climates are rescaled to the standard deviation of each observed shock. World output
growth for the Maddison panels is the average growth of all countries in the database, weighted by the previous year's output, so that it does not jump when
countries enter. All other controls are the study's. Land temperatures vary more than global ones; the shocks of CRUTEM5 are therefore multiplied by the slope of
the study's global shocks on them ('scale_to_global'), so that losses are per degree of global temperature for every record. For every combination: estimates with all years and without the war years, simulation-based p-values of no effect, US$185 and
US$1,207, and how many times as probable the estimate is if US$1,207 is true rather than US$185.
Usage: python ... <output> <temperature> | report; without arguments everything (each combination 2 to 5 minutes). Output results/world_wars_other_data.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import copy, json, sys, numpy as np, pandas as pd

IY = {'__file__': f'{ROOT}/pipeline/05_robustness/influential_years.py', '__name__': 'influential_years'}
exec(
    open(IY['__file__']).read().split('for a in sys.argv[1:]')[0], IY
)  # setup, fits, measures, pvalues, summary, WARS, EX, ns
OUTPUT = ['study', 'maddison', 'maddison_study_countries']
TEMPERATURE = ['NOAA', 'Berkeley', 'HadCRUT5', 'GISTEMP', 'CRUTEM5', 'NOAA_v6.1', 'HadCRUT5.2']
YEARS = np.arange(1850, 2022)  # years that enter the study's filter; its shocks begin seven years later


def temperature(name):
    """annual global mean temperature, 1850-2021"""
    U, obs = IY['ns']['U'], f'{RAW}/observations'
    if name in ('NOAA', 'GISTEMP'):
        s = U['gtmp_noaa_aw' if name == 'NOAA' else 'gtmp_nasa_aw']
    elif name == 'Berkeley':
        f = f'{obs}/BerkeleyEarth_Land_and_Ocean_summary.txt'
        s = pd.read_csv(f, comment='%', sep=r'\s+', header=None, index_col=0)[1]
    else:
        s = pd.read_csv(f'{obs}/{name}_global_annual.csv', index_col=0, comment='#').iloc[:, 0]
    return s.reindex(YEARS).values.astype(float)


def shocks(x):
    """the study's shocks (two-step forecast error, six lags) for 1860-2019 and the years for which they cannot be computed"""
    i = int(np.argmax(np.isfinite(x)))
    s = np.r_[np.full(i + 7, np.nan), IY['ns']['filt6'](x[i:])][(YEARS >= 1860) & (YEARS <= 2019)]
    return np.nan_to_num(s), [int(y) for y in np.arange(1860, 2020)[~np.isfinite(s)]]


def maddison(P, only_study):
    """the study's panel with output per person from the Maddison Project Database"""
    d = pd.read_excel(f'{RAW}/historical/mpd2023_web.xlsx', 'Full data')
    y = d.pivot(index='year', columns='countrycode', values='gdppc').reindex(range(1859, 2020)).astype(float)
    n = d.pivot(index='year', columns='countrycode', values='pop').reindex(range(1859, 2020)).astype(float)
    study = pd.read_stata(f'{RAW}/bilal_kanzig/micc_bu_panel.dta', convert_categoricals=False)
    pwt = pd.read_stata(f'{RAW}/bilal_kanzig/micc_pwt_panel.dta', convert_categoricals=False)
    region = {**pwt.groupby('country_code').subregion_en.first(), **study.groupby('country_code').subregion_en.first()}
    q = y.loc[1860:2019].notna().sum() >= 100
    c = [k for k in y.columns if k in region and (k in set(study.country_code) if only_study else q[k])]
    g, w = np.log(y).diff() * 100, (y * n).shift(1)
    w = w.where(g.notna())
    world = ((g * w).sum(1) / w.sum(1)).where(w.sum(1) > 0).fillna(0.0).cumsum().values
    Q = copy.copy(P)
    wide = lambda a: np.repeat(a[:, [0]], len(c), 1)
    first = lambda M: np.nanmax(np.where(np.isfinite(M), M, -np.inf), 1)[:, None]  # series common to all countries
    Q.c, Q.Y0, Q.W = c, 100 * np.log(y[c].values), wide(world[:, None])
    Q.other = [wide(np.where(np.isfinite(first(o)), first(o), np.nan)) for o in P.other]
    Q.rec = wide(first(P.rec))
    r = [region[k] for k in c]
    Q.sub = pd.get_dummies(pd.Series(r)).values.astype(float)
    return Q


def run(out, temp):
    P, SH, _, ms = IY['setup']('L')
    f, t, v, tv, _ = IY['EX']['CFG']['L']
    g, c = IY['EX']['scc_curve'](pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t'), v, tv)
    planted = [float(np.interp(x, c, g)) for x in (185 * IY['USD2020'], 1207)]  # as in exaggeration.py
    sd = P.shock.std(ddof=1)
    if out != 'study':
        P = maddison(P, out != 'maddison')
    missing, scale = [], 1.0
    if temp != 'NOAA':
        s, missing = shocks(temperature(temp))
        if temp == 'CRUTEM5':
            use = ~np.isin(P.years, missing)
            scale = float(np.polyfit(s[use], P.shock[use], 1)[0])
            s = s * scale
        if missing:  # the four lags of the shock need values as well
            missing += [missing[-1] + k for k in range(1, 5)]
        P.shock = s
    k = P.shock[~np.isin(P.years, missing)].std(ddof=1) / sd
    SH = {q: v * k for q, v in SH.items()}
    war = [int(y) for y in IY['WARS']]
    o = {
        'countries': len(P.c),
        'shock_sd': float(k * sd),
        'scale_to_global': scale,
        'first_year_of_shocks': int(P.years[~np.isin(P.years, missing)][0]),
        'war_shocks': {str(y): float(P.shock[y - 1860]) for y in war},
    }
    print(out, temp, o, flush=True)
    for name, skip in (('all years', missing), ('without both wars', sorted(set(missing) | set(war)))):
        ob, sims = IY['fits'](P, SH, skip)
        r = IY['summary'](ob, sims)
        for lab, m in zip(('p_US$185', 'p_US$1,207'), ms):
            r[lab] = IY['pvalues'](*IY['fits'](P, SH, skip, m=m))
        r['times_as_probable_if_1207'] = {}
        x = IY['measures'](ob)
        base, own = P.effect(P.shock), P.effect
        P.skip = tuple(skip)
        for q in SH:
            e = []
            for m in planted:
                z = []
                for s in SH[q]:
                    gone = m * (base - own(s))
                    P.effect = lambda _s: gone
                    z.append([P.fit(P.prepare(h, 1.0), s) for h in IY['H']])
                    P.effect = own
                e.append(IY['measures'](np.array(z)))
            D = IY['EX']['density']
            r['times_as_probable_if_1207'][q] = {a: D(-e[1][a], -x[a]) / D(-e[0][a], -x[a]) for a in x}
        P.skip = ()
        o[name] = r
        print(out, temp, name, json.dumps(r), flush=True)
    return o


a = sys.argv[1:]
if a and a[0] != 'report':
    json.dump(run(*a), open(f'{RESULTS}/_wars_{a[0]}_{a[1]}.json', 'w'), indent=1)
else:
    if not a:
        for u in OUTPUT:
            for t in TEMPERATURE:
                json.dump(run(u, t), open(f'{RESULTS}/_wars_{u}_{t}.json', 'w'), indent=1)
    rd = lambda u, t: json.load(open(f'{RESULTS}/_wars_{u}_{t}.json'))
    json.dump(
        {u: {t: rd(u, t) for t in TEMPERATURE} for u in OUTPUT},
        open(f'{RESULTS}/world_wars_other_data.json', 'w'),
        indent=1,
    )
    [_os.remove(f'{RESULTS}/_wars_{u}_{t}.json') for u in OUTPUT for t in TEMPERATURE]
    print('done')
