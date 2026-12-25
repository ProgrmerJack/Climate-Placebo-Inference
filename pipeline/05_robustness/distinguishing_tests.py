"""Which test can tell a social cost of carbon of US$1,207 per tonne from US$185 with the records to 2019, and what do the records say? Added after the main
results were known. Block 'study': in the study's country panel the response that corresponds to US$1,207 is removed from output, the difference between the
two responses is planted through one simulated climate, and the study's regression is run for every simulated climate on that same output, for years 0 to 10
after the shock. A test rejects US$185 if the climate that carries the difference is among the 5% most extreme climates (two-sided; one-sided: towards
damage). Every simulated climate carries the difference once. Tests whose form does not use the study's result (23):
  the response in year six and the means over years two to six and zero to ten, each as an estimate and divided by its standard error;
  fingerprints for five simple time profiles of damage, weighted by the inverse covariance of the simulated estimates, restricted to its leading patterns
  as in climate detection: the patterns that hold 90% of the variance, three patterns, or all;
  a test without any assumed profile (Mahalanobis distance of the ten-year response), for the estimates and for the estimates divided by their standard errors.
For comparison, fingerprints for the true profile and for smoothed versions of it. They cannot be used on the real data, where the only profile available is
the study's own estimate: 'circular' gives the share of simulated climates without any effect that such a test calls significant when each uses its own
estimated profile. Block 'profiles': the same when the planted damage has one of the five simple profiles, with sizes that give the two values in the study's
growth model (about 100 or more climates carry the difference). Block 'real': p-values of the 23 tests for the observed climate, for no lasting effect,
US$185 and US$1,207 (published response scaled as a whole).
Parts: S (1960-2019), L (1860-2019), LW (1860-2019 without shocks in the years of the two world wars), each also with F: the actual forced history in every
simulated climate. Usage: python ... <part>:<block> | report; each block takes 1 to 30 minutes. Output results/distinguishing_tests.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import copy, json, sys, numpy as np, pandas as pd
import bk_model as M
from bk_panel import USD2020, WARS

PARTS = ['S', 'SF', 'L', 'LF', 'LW', 'LWF']
BLOCKS = ['study', 'profiles', 'real']
H = np.arange(11)
PROFILES = {
    'constant from year 1': np.r_[0, np.ones(10)],
    'constant from year 0': np.ones(11),
    'build-up over 3 years': np.minimum(H / 3, 1.0),
    'build-up over 5 years': np.minimum(H / 5, 1.0),
    'fading over 10 years': 1 - 0.09 * H,
}
EX = {'__file__': f'{ROOT}/pipeline/05_robustness/exaggeration.py', '__name__': 'exaggeration'}
exec(open(EX['__file__']).read().split('def scc_curve')[0], EX)  # Panel, CFG, forced


def smoothed(s):
    """versions of a profile that are close to it"""
    p = np.r_[s[0], s, s[-1]]
    fit = lambda d: np.polyval(np.polyfit(H, s, d), H)
    return {'three-year mean': (p[:-2] + p[1:-1] + p[2:]) / 3, 'cubic fit': fit(3), 'quadratic fit': fit(2)}


def scores(Z, shape=None):
    """Z: estimates and standard errors (climates x years x 2), damage counted as positive; returns {test: score of every climate, centred}"""
    B, T = Z[..., 0], Z[..., 0] / Z[..., 1]
    a = lambda x: x.mean(1)
    o = {
        'year 6': B[:, 6],
        'year 6, over s.e.': T[:, 6],
        'mean of years 2-6': a(B[:, 2:7]),
        'mean of years 2-6, over s.e.': a(B[:, 2:7]) / a(Z[:, 2:7, 1]),
        'mean of years 0-10': a(B),
        'mean of years 0-10, over s.e.': a(T),
    }
    C = np.cov(B.T)
    l, V = np.linalg.eigh(C)
    l, V = l[::-1], V[:, ::-1]
    k90 = int(np.searchsorted(np.cumsum(l) / l.sum(), 0.9) + 1)
    known = {} if shape is None else {'true profile known': shape}
    if shape is not None:
        known.update({f'true profile, {k}': v for k, v in smoothed(shape).items()})
    for k, v in {**{f'profile: {k}': v for k, v in PROFILES.items()}, **known}.items():
        for name, n in (('', None), (', patterns with 90%', k90), (', 3 patterns', 3)):
            w = np.linalg.inv(C) @ v if n is None else (V[:, :n] / l[:n]) @ (V[:, :n].T @ v)
            s = B @ w
            o[k + name] = s - np.median(s)
    for k, x in (('no profile', B), ('no profile, over s.e.', T)):
        d = x - x.mean(0)
        o[k] = np.einsum('ij,jk,ik->i', d, np.linalg.inv(np.cov(x.T)), d)
    return o


def setup(part):
    k = part[0]
    ns = {'__file__': __file__}
    exec(
        'from paths import *\n'
        + open(f'{ROOT}/pipeline/05_robustness/global_temperature_identical_processing.py')
        .read()
        .split('res = {}\nact = {}')[0]
        .split('"""', 2)[2],
        ns,
    )
    f, t, v, tv, L = EX['CFG'][k]
    pub = pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t')
    irf = pub['b' + v].values
    P = EX['Panel'](f'{RAW}/bilal_kanzig/{f}', k, irf)
    P.skip = WARS if 'W' in part else ()
    c = json.load(open(f'{RESULTS}/bk_panel_scc.json'))['1960_2019' if k == 'S' else '1860_2019']['scc_by_multiple']
    m_, s_ = np.array(sorted((float(a), b) for a, b in c.items())).T
    lo, hi = (float(np.interp(x, s_, m_)) for x in (185.0 * USD2020, 1206.97))
    F = EX['forced'](k, ns) if part.endswith('F') else 0.0
    sh = np.array([(ns['shock60'] if k == 'S' else ns['shockL'])(w + F) for _, w in ns['windows'](L)])
    return P, irf, sh, lo, hi, pub[tv].values


def sizes(shape, temp):
    """sizes of a time profile (log points at its largest value) that give US$185 and US$1,207 in the study's growth model"""
    a = np.r_[0:10, 10:50:2.5]
    p = M.pulse()[0]
    s = [M.counterfactual(M.damage(-x * shape, temp)[0], M.CO2SIZE * p, scc=True) for x in a]
    return [float(np.interp(x, s, a)) for x in (185.0 * USD2020, 1206.97)]


def planted(P, sh, base, d, J, shape=None):
    """share of the climates J for which each test detects the response d that they carry (two-sided, one-sided)"""
    G = copy.copy(P)
    G.irf = d
    response = lambda s: EX['Panel'].effect(G, s)  # the method of the class, because P.effect is replaced below
    own, hit = P.effect, {}
    for j in J:
        e = base - response(sh[j])
        P.effect = lambda _s: e
        q = [P.prepare(h, 1.0) for h in H]
        P.effect = own
        for a, s in scores(np.stack([P.fit_many(x, sh) for x in q], 1) * np.r_[-1.0, 1.0], shape).items():
            hit.setdefault(a, []).append(
                [np.mean(np.abs(s) >= abs(s[j]) - 1e-12) <= 0.05, np.mean(s >= s[j] - 1e-12) <= 0.05]
            )
    pw = {a: np.mean(b, 0) for a, b in hit.items()}
    return {
        'power_two_sided': {a: float(b[0]) for a, b in pw.items()},
        'power_one_sided': {a: float(b[1]) for a, b in pw.items() if not a.startswith('no profile')},
    }


def run(part, block):
    P, irf, sh, lo, hi, temp = setup(part)
    n = len(sh)
    base = hi * P.effect(P.shock)
    if block == 'study':
        o = {'n_climates': n, 'multiples': [lo, hi], **planted(P, sh, base, (hi - lo) * irf, range(n), -irf)}
        # a climate without any effect, tested with its own estimated response as the profile
        own = P.effect
        P.effect = lambda _s: base
        q = [P.prepare(h, 1.0) for h in H]
        P.effect = own
        B = np.stack([P.fit_many(x, sh)[:, 0] for x in q], 1)
        d = B - B.mean(0)
        G = np.abs(
            d @ np.linalg.inv(np.cov(B.T)) @ d.T
        )  # score of climate i (row) with the profile of climate j (column)
        o['circular'] = float(np.mean((G >= np.diag(G) - 1e-12).mean(0) <= 0.05))
        return o
    if block == 'profiles':
        o = {}
        J = range(0, n, max(1, n // 100))
        for a, v in PROFILES.items():
            s = sizes(v, temp)
            o[a] = {'sizes': s, 'n_carriers': len(J), **planted(P, sh, base, -(s[1] - s[0]) * v, J)}
        return o
    S = np.vstack([sh, P.shock])  # the observed climate is the last one
    o = {}
    for name, m in (('no lasting effect', 0.0), ('US$185', lo), ('US$1,207', hi)):
        Z = np.stack([P.fit_many(P.prepare(h, m), S) for h in H], 1) * np.r_[-1.0, 1.0]
        for a, s in scores(Z).items():
            o.setdefault(a, {})[name] = float(np.mean(np.abs(s) >= abs(s[-1]) - 1e-12))
    return o


for a in sys.argv[1:] or [f'{p}:{b}' for p in PARTS for b in BLOCKS] + ['report']:
    if a == 'report':
        rd = lambda p, b: json.load(open(f'{RESULTS}/_tests_{p}_{b}.json'))
        json.dump(
            {p: {**rd(p, 'study'), 'profiles': rd(p, 'profiles'), 'p_real': rd(p, 'real')} for p in PARTS},
            open(f'{RESULTS}/distinguishing_tests.json', 'w'),
            indent=1,
        )
        [_os.remove(f'{RESULTS}/_tests_{p}_{b}.json') for p in PARTS for b in BLOCKS]
        print('done')
    else:
        p, b = a.split(':')
        o = run(p, b)
        print(a, json.dumps(o, indent=0), flush=True)
        json.dump(o, open(f'{RESULTS}/_tests_{p}_{b}.json', 'w'), indent=1)
