"""How much do the estimates of the five studies rest on a few years? One rule for all, fixed before it was applied to the other studies: the climate shocks of
every block of five consecutive years are left out, so that the estimate comes from all other years, and the largest change of the headline estimate is recorded.
The same search is applied to every simulated climate; 'share_at_least_as_large' is the share of them in which some five years change the estimate as much.
  elnino                 five-year cumulative effect on growth (Callahan & Mankin); the shocks of the block get their own response (lags 0 to 5)
  temperature_60, _160   mean response of the country panels over years two to six (Bilal & Kanzig, 1960-2019 and 1860-2019); block left out as shock years
  world_60, world_160    the same for world output
  cyclones               eight-year cumulative effect on growth (Krichene et al.); own response for the block (lags 0 to 8)
  hurricanes             172-month cumulative effect on mortality (Young & Hsiang); own response for the block; adjacent instead of overlapping blocks, and every
                         third simulated history, because of the size of the model
  local                  same-year effect of temperature on growth at 25 degrees C (Burke et al.); the years of the block are left out
Usage: python ... <part> | report; without arguments everything (1 to 10 minutes each). Output results/leave_out_years.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, sys, numpy as np

PARTS = ['elnino', 'temperature_60', 'temperature_160', 'world_60', 'world_160', 'cyclones', 'hurricanes', 'local']
N = 5


def source(path, end, start=None):
    """globals of a script up to the marked line"""
    g = {'__file__': f'{ROOT}/pipeline/{path}', '__name__': 'source'}
    s = open(g['__file__']).read().split(end)[0]
    exec(s if start is None else s.split(start, 2)[2], g)
    return g


def result(full, blocks, sims_full, sims_blocks, years):
    """full: estimate; blocks: estimate without each block; sims_*: the same for the simulated climates (climate, climate x block); years: first years"""
    d, D = np.abs(np.asarray(blocks) - full), np.abs(np.asarray(sims_blocks) - np.asarray(sims_full)[:, None]).max(1)
    towards = np.sign(full) * (full - np.asarray(blocks))  # positive: the estimate shrinks
    k = int(np.argmax(towards))
    return {
        'estimate': float(full),
        'smallest_without_five_years': float(blocks[k]),
        'years': [int(years[k]), int(years[k]) + N - 1],
        'share_of_estimate_lost': float(towards[k] / abs(full)),
        'largest_change': float(d.max()),
        'sd_of_simulated_estimates': float(np.std(sims_full, ddof=1)),
        'share_at_least_as_large': float(np.mean(D >= d.max())),
        'n_climates': len(D),
        'without_block_from': {str(int(y)): float(b) for y, b in zip(years, blocks)},
    }


def normal(A, r, c):
    return float(c @ np.linalg.pinv(A, rcond=1e-10, hermitian=True)[: len(c)] @ r)


def solve(X, y, c):
    return normal(X.T @ X, X.T @ y, c)


def elnino():
    g = source('03_case_studies/callahan_mankin.py', "res = {'gate'")
    sc = lambda e, c: (e / e.std(ddof=1) * g['obsE_sd'], c / c.std(ddof=1) * g['obsC_sd'])
    y0, T = 1960, len(g['E0'])
    years = np.arange(y0, y0 + T - N + 1)

    def both(e, c):
        X = g['design'](e, c)
        f = solve(X, g['yd'], g['cL'])
        b = []
        for y in years:
            m = np.zeros(T)
            m[y - y0 : y - y0 + N] = 1
            b.append(solve(np.column_stack([X, g['design'](e * m, c * m)]), g['yd'], g['cL']))
        return f, b

    f, b = both(g['E0'], g['C0'])
    S = [both(*sc(e, c)) for _, e, c in g['wins']]
    return result(f, b, [x[0] for x in S], [x[1] for x in S], years)


def temperature(k):
    IY = source('05_robustness/influential_years.py', 'for a in sys.argv[1:]')
    P, SH, _, _ = IY['setup'](k)
    SH = {'control': SH['control']}
    mean = lambda ob, s: (float(ob[:, 0].mean()), s['control'][..., 0].mean(1))
    f, F = mean(*IY['fits'](P, SH, ()))
    years = np.arange(1962 if k == 'S' else 1864, 2020 - N + 1)
    B = [mean(*IY['fits'](P, SH, range(y, y + N))) for y in years]
    return result(f, [x[0] for x in B], F, np.array([x[1] for x in B]).T, years)


def world(k):
    g = source('05_robustness/global_temperature_identical_processing.py', 'res = {}\nact = {}', '"""')
    H = range(2, 7)
    if k == 'S':
        W, obs, first = [g['shock60'](w) for _, w in g['windows'](63)], np.asarray(g['sh0'], float), 1960
        Y = np.asarray(g['ly0'], float)

        def est(s, drop):
            z = [np.where(np.isin(np.arange(60) + first, drop), 1.0, 0.0)]
            return np.mean([lp60(g, s, Y, h, z[0]) for h in H])

    else:
        W, obs, first = [g['shockL'](w) for _, w in g['windows'](g['LW'])], g['shL0'], 1860
        keep = {h: (a.copy(), b.copy()) for h, (a, b) in g['PRE'].items()}

        def est(s, drop):
            for h, (a, b) in keep.items():
                g['PRE'][h] = (a, b & ~np.isin(g['YL'], drop))
            return np.mean([g['lpl'](s, h=h)[0] for h in H])

    years = np.arange(first + (2 if k == 'S' else 4), 2020 - N + 1)
    both = lambda s: (est(s, []), [est(s, range(y, y + N)) for y in years])
    f, b = both(obs)
    S = [both(w) for w in W]
    return result(f, b, [x[0] for x in S], [x[1] for x in S], years)


def lp60(g, s, ly, h, drop):
    """the study's regression for 1960-2019 (bilal_kanzig.py), coefficient only, without the years in drop as years of the shock"""
    sh = lambda x, k: np.r_[np.full(k, np.nan), x[:-k]] if k > 0 else np.r_[x[-k:], np.full(-k, np.nan)] if k else x
    dy = np.r_[np.nan, np.diff(ly)]
    y = sh(ly, -h) - sh(ly, 1)
    X = [s, sh(s, 1), sh(s, 2), sh(dy, 1), sh(dy, 2), g['rec'], sh(g['rec'], 1), sh(g['rec'], 2)]
    X = np.column_stack(X + [np.arange(60.0), np.ones(60)])
    ok = np.isfinite(y) & np.isfinite(X).all(1) & (drop == 0)
    return np.linalg.lstsq(X[ok], y[ok], rcond=None)[0][0]


def cyclones():
    g = source('05_robustness/plan14_cyclones_growth.py', '# placebo OLS stats on y_obs')
    p, c, y = g['F'], g['cL'], g['yres']
    first, T = g['kc'].TC_PERIOD[0], p.P.shape[0]
    years = np.arange(g['kc'].PERIOD[0] - p.L, g['kc'].PERIOD[1] - N + 2)

    def both(E):
        X = p.resid(p.X(E))
        b = []
        for a in years:
            m = np.zeros((T, 1))
            m[a - first : a - first + N] = 1
            b.append(solve(np.column_stack([X, p.resid(p.X(E * m))]), y, c))
        return solve(X, y, c), b

    f, b = both(p.P)
    S = [both(E) for E in g['Ps']]
    return result(f, b, [x[0] for x in S], [x[1] for x in S], years)


def hurricanes():
    g = source('03_case_studies/young_hsiang.py', 'def analyse(')
    F, core = g['F'], g['core']
    c = core.omega_vec(172)
    years = np.arange(1930, 2015 - N + 1, N)

    def parts(W):
        X = core.storm_X(g['ds'], g['states'], W)
        return X, F.Q.T @ X

    def both(W):
        X, B = parts(W)
        A, r = X.T @ X - B.T @ B, X.T @ F.y  # normal equations without the controls; F.y is already residualized
        b = []
        for a in years:
            m = np.zeros(W.shape[1])
            m[(a - 1930) * 12 : (a - 1930 + N) * 12] = 1
            Z, D = parts(W * m)
            C = X.T @ Z - B.T @ D
            b.append(normal(np.block([[A, C], [C.T, Z.T @ Z - D.T @ D]]), np.r_[r, Z.T @ F.y], c))
        return normal(A, r, c), b

    f, b = both(g['W'])
    S = [both(g['qmap'](E)) for E in g['EXP'][::3]]
    return result(f, b, [x[0] for x in S], [x[1] for x in S], years)


def local():
    g = source('04_inference_audit/burke_hsiang_miguel_placebo.py', '# ---------- observed', '"""')
    s, w = g['Spec'](0), [g['t0'], *g['wins']]
    T = np.array([x[s.lagrows[0]] for x in w])
    c = np.array([1.0, 50.0])
    years = np.arange(1961, 2011 - N + 1)

    def est(drop):
        k = ~np.isin(s.year, drop)
        Z = s.Q[k]
        Q, R = np.linalg.qr(Z)
        Q = Q[:, np.abs(np.diag(R)) > 1e-8 * np.abs(np.diag(R)).max()]
        res = lambda M: M - Q @ (Q.T @ M)
        y = res(s.y[k][:, None])[:, 0]
        return np.array([solve(res(np.column_stack([t[k], t[k] ** 2])), y, c) for t in T])

    a, B = est([]), np.array([est(range(y, y + N)) for y in years]).T
    return result(a[0], B[0], a[1:], B[1:], years)


RUN = {
    'elnino': elnino,
    'temperature_60': lambda: temperature('S'),
    'temperature_160': lambda: temperature('L'),
    'world_60': lambda: world('S'),
    'world_160': lambda: world('L'),
    'cyclones': cyclones,
    'hurricanes': hurricanes,
    'local': local,
}
for a in sys.argv[1:] or PARTS + ['report']:
    if a == 'report':
        out = {p: json.load(open(f'{RESULTS}/_leave_{p}.json')) for p in PARTS}
        json.dump(out, open(f'{RESULTS}/leave_out_years.json', 'w'), indent=1)
        [_os.remove(f'{RESULTS}/_leave_{p}.json') for p in PARTS]
        print('done')
    else:
        o = RUN[a]()
        print(a, json.dumps({k: v for k, v in o.items() if k != 'without_block_from'}), flush=True)
        json.dump(o, open(f'{RESULTS}/_leave_{a}.json', 'w'), indent=1)
