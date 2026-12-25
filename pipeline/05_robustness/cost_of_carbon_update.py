"""How far should the global temperature record move an estimate of the social cost of carbon? Two published distributions are updated with the calibrated evidence.
Starting points (US$ of 2020 per tonne, and so are all updated values): Rennert et al. (2022), mean 185, 5-95% range 44-413, a conventional estimate; and Moore et al. (2024), mean 283, 5-95% range
32-874, a synthesis of the literature that includes models with lasting damage. The second is the published distribution itself. The first is represented by a
gamma distribution with the published mean whose 5% and 95% points are closest to the published ones (in logs). Checks: a lognormal instead of a gamma
distribution for the first, and a lognormal distribution fitted in the same way for the second. A third starting point, 'conventional_without_deaths', is the
first scaled to a mean of 95: US$90 of the US$185 is the value of deaths, on which the evidence, a loss of output, is silent; its updated mean plus 90 is the
result if only the rest of the cost is moved.
Evidence: for a true cost c, the response that corresponds to c is removed for the observed climate and planted through each simulated climate, as in
exaggeration.py. The study's values are in dollars of 2024; a cost c in dollars of 2020 is c * USD2020 (lib/bk_panel.py) in its growth model. The density of the study's estimate (mean response over years two to six, on which its interval rests; year six as a check; raw and divided by
its standard error) among these estimates is the likelihood of c. It is computed at eight values of c and interpolated climate by climate.
Records: S (1960-2019), L (1860-2019), LW (1860-2019 without the war years), each also with the actual forced history in every simulated climate (F).
For comparison, 'at_face_value' updates the same distributions with the interval that the study's own method gives, read as a normal distribution.
'other_summaries' uses other summaries of the study's response in years two to eight as the evidence: its smallest, mean and largest t-value, its full pattern
(a significant effect in every year: the likelihood of c is then the share of climates that show it), and the smallest t-value together with the mean response.
The full pattern is the reading that favours the study most; it holds for 1960-2019 but not for 1860-2019, where years seven and eight are not significant.
'variants' relaxes two simplifications of the simulated climates, one at a time. (1) <part>_own: the published response belongs to a climate in which warmth
lasts for about ten years after a shock. In the simulated climates the response is multiplied, year by year, by the ratio of two outputs of the study's damage
function: with the temperature response of the simulated climates (their average) and with the published one. (2) <part>_full: everywhere else a simulated
climate with the forced history is rescaled as a whole to the observed standard deviation of the shocks, which also shrinks the forced history; here only the
natural variability is rescaled. Both also give the share of climates with significant damage if US$185 or US$1,207 is true.
Usage: python ... <part> | report; without arguments everything (each part 6 to 20 minutes). Output results/cost_of_carbon_update.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, sys, numpy as np, pandas as pd
from scipy import optimize, stats
from bk_panel import USD2020, output_effect
import bk_model as M

IY = {'__file__': f'{ROOT}/pipeline/05_robustness/influential_years.py', '__name__': 'influential_years'}
exec(open(IY['__file__']).read().split('for a in sys.argv[1:]')[0], IY)  # setup, fits, measures, WARS, EX
PARTS = ['S', 'SF', 'L', 'LF', 'LW', 'LWF']
VARIANTS = [f'{p}_own' for p in PARTS] + [f'{p}_full' for p in ('SF', 'LF', 'LWF')]
# costs at which the likelihood is computed, in the study's dollars of 2024
TRUTHS = (-200, 0, 185, 600, 1207, 2000, 3000, 4500)
COST = np.arange(-100, 6001, 5.0)  # dollars of 2020
DEATHS = 90  # part of the conventional mean of 185 that is the value of deaths, which output does not contain (Rennert et al. 2022, Fig. 3)
PUBLISHED = {
    'conventional': (185, 44, 413),
    'broad': (283, 32, 874),
    'conventional_without_deaths': tuple(v * (185 - DEATHS) / 185 for v in (185, 44, 413)),
}
H8 = range(2, 9)
T_VALUES = {
    'smallest_t_years_2_to_8': lambda b: (-b[..., 0] / b[..., 1]).min(-1),
    'mean_t_years_2_to_8': lambda b: (-b[..., 0] / b[..., 1]).mean(-1),
    'largest_t_years_2_to_8': lambda b: (-b[..., 0] / b[..., 1]).max(-1),
}


def starting_points():
    """{name: {shape: probabilities on COST}} (the first shape is the main one) and the fits"""
    w, info = {}, {}
    for name, (mean, lo, hi) in PUBLISHED.items():
        make = {
            'gamma': lambda v: stats.gamma(v, scale=mean / v),
            'lognormal': lambda v: stats.lognorm(v, scale=mean * np.exp(-(v**2) / 2)),
        }
        w[name], info[name] = {}, {}
        if name == 'broad':
            d = pd.read_csv(f'{RAW}/social_cost_of_carbon/moore_2024_synthetic_distribution.csv', comment='#')
            w[name]['published'] = d.set_index('cost').share.reindex(COST).fillna(0).values
        for shape in ('lognormal',) if name == 'broad' else ('gamma', 'lognormal'):
            f = make[shape]
            miss = lambda v: float(np.sum((np.log(f(v).ppf([0.05, 0.95])) - np.log([lo, hi])) ** 2))
            v = optimize.minimize_scalar(miss, bounds=(0.2, 12), method='bounded').x
            c = f(v).cdf(np.r_[COST - 2.5, COST[-1] + 2.5].clip(0))
            w[name][shape] = np.diff(c) / np.diff(c).sum()
            info[name][shape] = {'parameter': float(v), '5_95%': [float(q) for q in f(v).ppf([0.05, 0.95])]}
    return w, info


def describe(p):
    c, edge = np.cumsum(p), COST + 2.5  # share up to the upper edge of every bin
    return {
        'mean': float(np.sum(p * COST)),
        'median': float(np.interp(0.5, c, edge)),
        '5_95%': [float(np.interp(q, c, edge)) for q in (0.05, 0.95)],
        'above_1207': float(p[COST * USD2020 >= 1207].sum()),  # the study's value, in its dollars of 2024
    }


def density2(u, w, at_u, at_w):
    """density of two quantities together at a point (product of two Gaussian kernels, Silverman's rule for two dimensions)"""
    h = [
        0.9 * min(v.std(ddof=1), np.subtract(*np.percentile(v, [75, 25])) / 1.349) * len(v) ** (-1 / 6) for v in (u, w)
    ]
    k = np.exp(-0.5 * ((at_u - u) / h[0]) ** 2 - 0.5 * ((at_w - w) / h[1]) ** 2)
    return float(k.mean() / (2 * np.pi * h[0] * h[1]))


def run(part):
    k, q = part[0], 'with_actual_forcing' if part.endswith('F') else 'control'
    P, SH, _, _ = IY['setup'](k)
    f, t, v, tv, _ = IY['EX']['CFG'][k]
    g, s = IY['EX']['scc_curve'](pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t'), v, tv)
    skip = IY['WARS'] if 'W' in part else ()
    ob = IY['fits'](P, {}, skip, hs=H8)[0]
    x = {a: float(-b) for a, b in IY['measures'](ob[:5]).items()}
    base, own = P.effect(P.shock), P.effect
    P.skip = tuple(skip)
    est = {a: [] for a in x}
    tv_ = {a: [] for a in T_VALUES}
    for c in TRUTHS:
        m, z = float(np.interp(c, s, g)), []
        for w in SH[q]:
            gone = m * (base - own(w))
            P.effect = lambda _s: gone
            z.append([P.fit(P.prepare(h, 1.0), w) for h in H8])
            P.effect = own
        z = np.array(z)
        for a, b in IY['measures'](z[:, :5]).items():
            est[a].append(-b)
        for a, g_ in T_VALUES.items():
            tv_[a].append(g_(z))
    P.skip = ()
    start, _ = starting_points()
    o = {'estimate': x, 'n_climates': len(SH[q]), 'updated': {}, 'likelihood': {}}
    for a in x:
        E = np.array(est[a])  # truth x climate
        L = np.array([IY['EX']['density']([np.interp(c * USD2020, TRUTHS, e) for e in E.T], x[a]) for c in COST])
        L[COST * USD2020 > TRUTHS[-1]] = 0
        o['likelihood'][a] = {f'{c:.0f}': float(v) for c, v in zip(COST[::20], L[::20])}  # every US$100
        o['updated'][a] = {}
        for name, shapes in start.items():
            o['updated'][a][name] = {u: describe(p * L / np.sum(p * L)) for u, p in shapes.items()}
    # other summaries of the evidence
    # cost x climate
    at_cost = lambda e: np.array([[np.interp(c * USD2020, TRUTHS, v) for v in np.array(e).T] for c in COST])
    T = {a: at_cost(e) for a, e in tv_.items()}
    xt = {a: float(f_(ob)) for a, f_ in T_VALUES.items()}
    like = {a: np.array([IY['EX']['density'](e, xt[a]) for e in E]) for a, E in T.items()}
    small, resp = T['smallest_t_years_2_to_8'], at_cost(est['years_2_to_6_raw'])
    like['full_pattern'] = (small > 1.96).mean(1)
    like['smallest_t_and_mean_response'] = np.array(
        [density2(u, w, xt['smallest_t_years_2_to_8'], x['years_2_to_6_raw']) for u, w in zip(small, resp)]
    )
    o['other_summaries'] = {'observed_t_by_year': [float(-b / s_) for b, s_ in ob], 'observed': xt}
    for a, L in like.items():
        L = np.where(COST * USD2020 > TRUTHS[-1], 0, L)
        ratio = float(np.interp(1206.97, COST * USD2020, L) / np.interp(185, COST, L))
        o['other_summaries'][a] = {'times_as_probable_if_1207': ratio, 'updated': {}}
        for name, shapes in start.items():
            q_ = o['other_summaries'][a]['updated']
            q_[name] = {u: describe(p * L / np.sum(p * L)) for u, p in shapes.items()}
    print(part, json.dumps(o), flush=True)
    return o


def temperature_response(T, s, P):
    """response of global temperature in years 0 to 10 to a shock of 1 degree, by the study's time-series regression: T(t+h) - T(t-1) on the shock, its lags, lags
    of the changes in temperature and in world output, recession indicators and a trend"""
    top = lambda x: np.where(np.isfinite(x).any(1), np.nanmax(np.where(np.isfinite(x), x, -np.inf), 1), np.nan)
    lag = lambda v, k: np.r_[np.full(k, np.nan), v[: len(v) - k]]
    n, rec, p = len(s), top(P.rec), range(1, P.P + 1)
    dT, dW = np.r_[np.nan, np.diff(T)], np.diff(top(P.W))
    X = np.column_stack([s] + [lag(v, k) for v in (s, dT, dW, rec) for k in p] + [rec, np.arange(n), np.ones(n)])
    o = []
    for h in range(11):
        y = np.r_[T[h:], np.full(h, np.nan)] - lag(T, 1)
        ok = np.isfinite(y) & np.isfinite(X).all(1)
        o.append(np.linalg.lstsq(X[ok], y[ok], rcond=None)[0][0])
    return np.array(o)


def variant(name):
    part, kind = name.split('_')
    k, ns, EX = part[0], IY['ns'], IY['EX']
    P, SH, _, _ = IY['setup'](k)
    f, t, v, tv, L = EX['CFG'][k]
    pub = pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t')
    y, T0 = pub['b' + v].values, pub[tv].values
    F = EX['forced'](k, ns) if part.endswith('F') else 0.0
    # temperature -> shocks of the sample years, before rescaling
    cut = ns['fe2'] if k == 'S' else (lambda x: ns['filt6'](x)[3 : 3 + P.nT])
    first = 3 if k == 'S' else 10
    sd = P.shock.std(ddof=1)
    W_ = [w for _, w in ns['windows'](L)]
    S = SH['with_actual_forcing' if part.endswith('F') else 'control']
    # factor by which the sum of natural variability and forced history is multiplied
    size = [sd / cut(w + F).std(ddof=1) for w in W_]
    o = {
        'n_climates': len(W_),
        'multiplier_of_the_whole_climate': [float(np.mean(size)), *(float(q) for q in np.percentile(size, [5, 95]))],
    }
    ratio = np.ones(11)
    if kind == 'full':
        S, scale = [], []
        for w in W_:
            miss = lambda a: cut(a * w + F).std(ddof=1) - sd
            g = np.linspace(0.02, 3, 60)
            z = np.array([miss(a) for a in g])
            i = np.where((z[:-1] < 0) & (z[1:] >= 0))[0]
            scale.append(optimize.brentq(miss, g[i[-1]], g[i[-1] + 1]) if len(i) else g[np.argmin(np.abs(z))])
            S.append(cut(scale[-1] * w + F))
        o['multiplier_of_natural_variability'] = [
            float(np.mean(scale)),
            *(float(q) for q in np.percentile(scale, [5, 95])),
        ]
        o['sd_of_shocks'] = [
            float(sd),
            float(np.min([s.std(ddof=1) for s in S])),
            float(np.max([s.std(ddof=1) for s in S])),
        ]
    else:
        z = [w + F for w in W_]
        T1 = np.mean([temperature_response(x[first : first + P.nT], cut(x), P) for x in z], 0)
        zeta, _ = M.damage(y, T0)
        a, b = (100 * M.output_matrix(x)[:11] @ zeta for x in (T0, T1))
        ratio[1:] = b[1:] / a[1:]
        d = pd.read_stata(f'{RAW}/bilal_kanzig/{f}', columns=['year', 'gtmp_bkly_aw' if k == 'S' else 'gtmp_noaa_aw'])
        seen = d.groupby('year').first().iloc[:, 0].reindex(P.years).values.astype(float)
        o['temperature_response'] = {
            'published': T0.tolist(),
            'published_reproduced': temperature_response(seen, P.shock, P).tolist(),
            'simulated': T1.tolist(),
        }
        o['response_multiplied_by'] = ratio.tolist()
        o['mean_response_years_2_to_6_multiplied_by'] = float((y * ratio)[2:7].mean() / y[2:7].mean())
    g, s_ = EX['scc_curve'](pub, v, tv)
    skip = IY['WARS'] if 'W' in part else ()
    ob = IY['fits'](P, {}, skip)[0]
    x = {a: float(-b) for a, b in IY['measures'](ob).items()}
    base, own = P.effect(P.shock), P.effect
    mine = [output_effect(w, y * ratio, P.P) for w in S]
    P.skip = tuple(skip)
    est, share = {}, {}
    for c in (*TRUTHS, 185 * USD2020):
        m, z = float(np.interp(c, s_, g)), []
        for w, e in zip(S, mine):
            gone = m * (base - e)
            P.effect = lambda _s: gone
            z.append([P.fit(P.prepare(h, 1.0), w) for h in IY['H']])
            P.effect = own
        est[c] = {a: -b for a, b in IY['measures'](np.array(z)).items()}
        share[c] = {a: float(np.mean(est[c][a] > 1.96)) for a in ('year_6_stud', 'years_2_to_6_stud')}
    P.skip = ()
    lo, hi = est[185 * USD2020], est[1207]
    o['significant_damage'] = {'if_185': share[185 * USD2020], 'if_1207': share[1207]}
    o['mean_loss_years_2_to_6'] = {
        'if_185': float(lo['years_2_to_6_raw'].mean()),
        'if_1207': float(hi['years_2_to_6_raw'].mean()),
    }
    o['times_as_probable_if_1207'] = {a: EX['density'](hi[a], x[a]) / EX['density'](lo[a], x[a]) for a in x}
    start, _ = starting_points()
    o['updated'] = {}
    for a in x:
        E = np.array([est[c][a] for c in TRUTHS])
        l = np.array([EX['density']([np.interp(c * USD2020, TRUTHS, e) for e in E.T], x[a]) for c in COST])
        l[COST * USD2020 > TRUTHS[-1]] = 0
        o['updated'][a] = {
            n: {u: describe(p * l / np.sum(p * l))['mean'] for u, p in q.items()} for n, q in start.items()
        }
    print(name, json.dumps(o), flush=True)
    return o


a = sys.argv[1:]
one = lambda p: variant(p) if '_' in p else run(p)
if a and a[0] != 'report':
    json.dump(one(a[0]), open(f'{RESULTS}/_update_{a[0]}.json', 'w'), indent=1)
else:
    if not a:
        for p in PARTS + VARIANTS:
            json.dump(one(p), open(f'{RESULTS}/_update_{p}.json', 'w'), indent=1)
    w, info = starting_points()
    out = {'starting_points': {n: {u: describe(p) | {'fit': info[n].get(u)} for u, p in w[n].items()} for n in w}}
    out.update({p: json.load(open(f'{RESULTS}/_update_{p}.json')) for p in PARTS})
    d = json.load(open(f'{RESULTS}/bk_panel_scc.json'))
    out['at_face_value'] = {}
    for part, q in (('S', d['1960_2019']), ('L', d['1860_2019']), ('LW', d['1860_2019_without_wars']['own_response'])):
        m, (lo, hi) = q['scc'] if 'scc' in q else q['scc_check']['published'], q['scc_interval_study_method']
        L = np.exp(-0.5 * ((COST * USD2020 - m) / ((hi - lo) / 3.92)) ** 2)
        out['at_face_value'][part] = {'estimate_and_interval': [m, lo, hi]}
        for n in w:
            out['at_face_value'][part][n] = {u: describe(x * L / np.sum(x * L)) for u, x in w[n].items()}
    out['variants'] = {p: json.load(open(f'{RESULTS}/_update_{p}.json')) for p in VARIANTS}
    json.dump(out, open(f'{RESULTS}/cost_of_carbon_update.json', 'w'), indent=1)
    [_os.remove(f'{RESULTS}/_update_{p}.json') for p in PARTS + VARIANTS]
    print('done')
