"""How long must the record be before it can tell a high social cost of carbon (US$1,207 per tonne, the published value) from the conventional US$185? Added after
the main results were known. The study's country panels are extended beyond 2019: blocks of ten consecutive years of the panel (output growth with
the true effect of the observed climate removed, world growth, prices, interest rate, recession indicators) are resampled from 1970-2019 and appended. In each extended
record the difference between the two responses is planted through one simulated climate of the full length, and the simulation-based test is applied;
power is the share of cases in which the smaller value is rejected at 5% when the larger one is true (reverse: the larger when the smaller is true). This treats the whole record as random.
Two measures: the response in year six (power_raw, power_stud) and the mean response over years two to six, on which the study's own interval is
based (power_raw_2_6, power_stud_2_6); both also one-sided (towards damage).
Usage: python ... <S|L> <last year> [variant] | report; variants: base, block5, allyears (L), warming (forced history to 2019, then its last 30-year trend continued),
conditional (the observed climate of the sample is kept in the climate that
carries the true response, and only later years are simulated), to2025 (the same with the temperatures observed in 2020-2025, NOAA), synthetic (every year of the record resampled, for L from all its years; checks the method against the actual record).
Four more, also with _warming added for the forced history: noeffect (the smaller value is replaced by no response at all), reverse (US$185 is true and
US$1,207 is tested), overlap (1860-2019 with climates cut at half-length steps, as for the longer records) and nowars (without shocks in the years of the
two world wars). Last addition: tests (also tests_warming), all tests of distinguishing_tests.py whose form does not depend on the study's result, applied to
the longer records (power_by_test, two-sided). Output results/record_length.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import copy, glob, json, sys, warnings, numpy as np, pandas as pd
from bk_panel import USD2020, WARS, Panel

warnings.filterwarnings('ignore', category=RuntimeWarning)
CFG = {
    'S': ('micc_pwt_panel.dta', 'gshock_plS.tab', 'lnrgdppc_pwt', 3),
    'L': ('micc_bu_panel.dta', 'gshock_plL.tab', 'lnrgdppc_bud', 12),
}
NG, NJ = 60, 12


def extended(P, T, src, block, r, synthetic=False, true=1.0):
    """a copy of the panel with T years; years after the sample (or, if synthetic, all but the first five) are resampled blocks of growth; the response to the observed climate that corresponds to the larger value (true times the published one) is removed"""
    e = true * P.effect(P.shock)
    Y = P.Y0.copy()
    Y[1:] -= e[:, None]
    W = P.W.copy()
    W[1:] -= e[:, None]
    n0 = 5 if synthetic else P.nT
    gY, gW = np.diff(Y, axis=0), np.diff(W, axis=0)
    m = np.nanmean(gY, 1)
    gY = np.where(
        np.isfinite(gY), gY, m[:, None]
    )  # a missing country-year in a resampled block takes the mean growth of that year
    s0 = np.arange(src[0] - P.y0, src[1] - P.y0 - block + 2)
    ix = np.concatenate([np.arange(a, a + block) for a in r.choice(s0, T // block + 1)])[: T - n0]
    Q = copy.copy(P)
    Q.nT = T
    last = np.where(
        np.isfinite(Y[n0]), Y[n0], np.nanmean(Y, 0)
    )  # a country without data at the join enters after it, at any level (country effects absorb it)
    Q.Y0 = np.vstack([Y[: n0 + 1], last + np.cumsum(gY[ix], 0)])
    Q.W = np.vstack([W[: n0 + 1], W[n0] + np.cumsum(gW[ix], 0)])
    Q.other = [np.vstack([o[:n0], o[ix]]) for o in P.other]
    Q.rec = np.vstack([P.rec[:n0], P.rec[ix]])
    return Q


def recent_shocks(k):
    """temperature shocks of 2020-2025 from NOAA's annual global means, with the study's filter fitted on dependent years up to 2022 as in the study"""
    T = (
        pd.read_csv(f'{RAW}/observations/NOAA_global_annual_1850_2025.csv', comment='#', index_col=0)
        .iloc[:, 0]
        .astype(float)
    )
    p, y0 = (2, 1953) if k == 'S' else (6, 1857)
    y = np.arange(y0, 2026)
    X = np.column_stack([T.reindex(y - 2 - j).values for j in range(p)] + [np.ones(len(y))])
    v = T.reindex(y).values
    fit = y <= 2022
    return (v - X @ np.linalg.lstsq(X[fit], v[fit], rcond=None)[0])[y >= 2020]


def run(k, last, variant='base'):
    ns = {'__file__': __file__}
    exec(
        'from paths import *\n'
        + open(f'{ROOT}/pipeline/05_robustness/global_temperature_identical_processing.py')
        .read()
        .split('res = {}\nact = {}')[0]
        .split('"""', 2)[2],
        ns,
    )
    f, t, v, pad = CFG[k]
    pub = pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t')
    irf = pub['b' + v].values
    P = Panel(f'{RAW}/bilal_kanzig/{f}', k, irf)
    P.skip = WARS if variant.startswith('nowars') else ()
    T = last - P.y0 + 1
    L = T + pad
    c = {
        float(a): b
        for a, b in json.load(open(f'{RESULTS}/bk_panel_scc.json'))['1960_2019' if k == 'S' else '1860_2019'][
            'scc_by_multiple'
        ].items()
    }
    a = np.array(sorted(c))
    m = lambda x: float(np.interp(x, [c[q] for q in a], a))
    lo, hi = 0.0 if variant.startswith('noeffect') else m(185.0 * USD2020), m(1206.97)
    true, gap = (lo, lo - hi) if variant.startswith('reverse') else (hi, hi - lo)

    def shock(x):
        if k == 'S':
            s = ns['fe2'](x)
            return s / s.std(ddof=1) * ns['obs_sd']
        s = ns['filt6'](x)[3 : 3 + T]
        return s / s.std(ddof=1) * ns['sdL']

    G = {q: x for q, x in ns['GC'].items() if k == 'S' or q in ns['passL']}
    step = L if T <= 160 and not variant.startswith('overlap') else L // 2
    W = [(q, x[i : i + L] - x[i : i + L].mean()) for q, x in G.items() for i in range(0, len(x) - L + 1, step)]
    F = np.zeros(L)
    if variant.endswith('warming'):
        import re

        x = open(f'{ROOT}/pipeline/05_robustness/exaggeration.py').read()
        e = {'glob': glob, 'np': np, '_os': _os, 'DERIVED': DERIVED}
        exec('def forced' + x.split('def forced')[1].split('def scc_curve')[0], e)
        h = e['forced'](k, ns)
        z = np.polyfit(np.arange(30), h[-30:], 1)[0]
        F = np.r_[h, h[-1] + z * np.arange(1, L)][:L]
    sh = np.array([shock(w + F) for _, w in W])
    n = len(sh)
    r = np.random.default_rng(2050)
    src, blk = ((1860, 2019) if variant == 'allyears' or (k, variant) == ('L', 'synthetic') else (1970, 2019)), (
        5 if variant == 'block5' else 10
    )
    rows, noise, by_test = [], [], []
    if variant.startswith('tests'):
        DT = {'__file__': f'{ROOT}/pipeline/05_robustness/distinguishing_tests.py', '__name__': 'distinguishing_tests'}
        exec(open(DT['__file__']).read().split('def setup(part)')[0], DT)  # scores
    real = T == P.nT and variant != 'synthetic'
    ng = 1 if real else NG
    nj = n if real else NJ
    seen = variant in ('conditional', 'to2025')
    known = np.r_[P.shock, recent_shocks(k)] if variant == 'to2025' else P.shock
    tr = np.array([np.r_[known, x[len(known) :]] for x in sh]) if seen else sh  # climates that carry the true response
    for g in range(ng):
        Q = extended(P, T, src, blk, r, variant == 'synthetic', true)
        b0 = Q.fit_many(Q.prepare(6), sh)
        noise.append([b0[:, 0].std(ddof=1), b0[:, 0].mean(), np.mean(np.abs(b0[:, 0] / b0[:, 1]) > 1.96)])
        base = Q.Y0, Q.W
        hit, more = [], []
        for j in (range(n) if real else r.choice(n, nj, replace=False)):
            e = gap * Q.effect(tr[j])
            Q.Y0, Q.W = base[0].copy(), base[1].copy()
            Q.Y0[1:] += e[:, None]
            Q.W[1:] += e[:, None]
            hs = range(11) if variant.startswith('tests') else range(2, 7)
            z = np.stack([Q.fit_many(Q.prepare(h), np.vstack([sh, tr[[j]]]) if seen else sh) for h in hs], 1)
            if variant.startswith('tests'):
                more.append(
                    {
                        a: np.mean(np.abs(s) >= abs(s[j]) - 1e-12) <= 0.05
                        for a, s in DT['scores'](z * np.r_[-1.0, 1.0]).items()
                    }
                )
                z = z[:, 2:7]
            own = len(sh) if seen else j
            t = [z[:, 4, 0], z[:, 4, 0] / z[:, 4, 1], z[..., 0].mean(1), z[..., 0].mean(1) / z[..., 1].mean(1)]
            hit.append(
                [np.mean(np.abs(q) >= abs(q[own]) - 1e-12) <= 0.05 for q in t]
                + [np.mean(-np.sign(gap) * q >= -np.sign(gap) * q[own] - 1e-12) <= 0.05 for q in t]
            )
        rows.append(np.mean(hit, 0))
        by_test.append({a: np.mean([q[a] for q in more]) for a in more[0]} if more else {})
    R, N = np.array(rows), np.array(noise)
    se = (
        (lambda j: float(R[:, j].std(ddof=1) / np.sqrt(ng)))
        if ng > 1
        else (lambda j: float(np.sqrt(R[0, j] * (1 - R[0, j]) / nj)))
    )
    o = {
        'sample': k,
        'last_year': last,
        'variant': variant,
        'years': T,
        'windows': n,
        'models': len({q for q, _ in W}),
        'output_records': ng,
        'climates_per_record': nj,
        'gap_multiple': gap,
        'gap_log_points': gap * abs(float(irf[6])),
        'power_raw': float(R[:, 0].mean()),
        'se_raw': se(0),
        'power_stud': float(R[:, 1].mean()),
        'se_stud': se(1),
        'power_raw_2_6': float(R[:, 2].mean()),
        'se_raw_2_6': se(2),
        'power_stud_2_6': float(R[:, 3].mean()),
        'se_stud_2_6': se(3),
        'power_one_sided': {a: float(R[:, 4 + i].mean()) for i, a in enumerate(('raw', 'stud', 'raw_2_6', 'stud_2_6'))},
        'noise_sd': float(N[:, 0].mean()),
        'noise_sd_range_over_output_records': [float(q) for q in np.percentile(N[:, 0], [2.5, 97.5])],
        'noise_mean': float(N[:, 1].mean()),
        'study_test_rejects_without_effect': float(N[:, 2].mean()),
    }
    if by_test[0]:
        o['power_by_test'] = {a: float(np.mean([q[a] for q in by_test])) for a in by_test[0]}
        o['se_by_test'] = {a: float(np.std([q[a] for q in by_test], ddof=1) / np.sqrt(ng)) for a in by_test[0]}
    print({a: (round(b, 3) if isinstance(b, float) else b) for a, b in o.items()}, flush=True)
    json.dump(o, open(f'{RESULTS}/_reclen_{k}_{last}_{variant}.json', 'w'), indent=1)


JOBS = [(k, y, 'base') for k in 'SL' for y in (2019, 2035, 2050, 2075, 2100)] + [
    ('S', 2019, 'warming'),
    ('L', 2019, 'warming'),
    ('S', 2050, 'conditional'),
    ('L', 2050, 'conditional'),
    ('S', 2100, 'conditional'),
    ('L', 2100, 'conditional'),
    ('S', 2050, 'to2025'),
    ('L', 2050, 'to2025'),
    ('S', 2025, 'base'),
    ('L', 2025, 'base'),
    ('S', 2025, 'warming'),
    ('L', 2025, 'warming'),
    ('S', 2025, 'to2025'),
    ('L', 2025, 'to2025'),
    ('S', 2035, 'warming'),
    ('L', 2035, 'warming'),
    ('S', 2035, 'to2025'),
    ('L', 2035, 'to2025'),
    ('L', 2035, 'allyears'),
    ('S', 2050, 'block5'),
    ('L', 2050, 'block5'),
    ('L', 2050, 'allyears'),
    ('S', 2050, 'warming'),
    ('L', 2050, 'warming'),
    ('S', 2075, 'warming'),
    ('L', 2075, 'warming'),
    ('S', 2100, 'warming'),
    ('L', 2100, 'warming'),
    ('S', 2019, 'synthetic'),
    ('L', 2019, 'synthetic'),
    *[(k, 2019, v + w) for v in ('noeffect', 'reverse') for w in ('', '_warming') for k in 'SL'],
    *[('S', y, 'noeffect' + w) for y in (2050, 2100) for w in ('', '_warming')],
    *[('L', 2019, 'overlap' + w) for w in ('', '_warming')],
    *[('L', y, 'nowars' + w) for y in (2019, 2035, 2050) for w in ('', '_warming')],
    *[('L', y, 'tests' + w) for y in (2035, 2050, 2075, 2100) for w in ('', '_warming')],
    *[('S', y, 'tests' + w) for y in (2050, 2075, 2100) for w in ('', '_warming')],
]
a = sys.argv[1:]
if a == ['report'] or not a:
    if not a:
        [run(*j) for j in JOBS]
    fs = [f'{RESULTS}/_reclen_{k}_{y}_{v}.json' for k, y, v in JOBS]
    json.dump([json.load(open(f)) for f in fs], open(f'{RESULTS}/record_length.json', 'w'), indent=1)
    [_os.remove(f) for f in fs]
    print('done')
else:
    run(a[0], int(a[1]), *a[2:])
