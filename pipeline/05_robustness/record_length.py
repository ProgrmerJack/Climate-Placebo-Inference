"""How long must the record be before it can tell a high social cost of carbon (US$1,207 per tonne, the published value) from the conventional US$185? Added after
the main results were known. The study's country panels are extended beyond 2019: blocks of ten consecutive years of the panel (output growth with
the true effect of the observed climate removed, world growth, prices, interest rate, recession indicators) are resampled from 1970-2019 and appended. In each extended
record the difference between the two responses is planted through one simulated climate of the full length, and the simulation-based test is applied;
power is the share of cases in which the smaller value is rejected at 5% when the larger one is true. This treats the whole record as random.
Usage: python ... <S|L> <last year> [variant] | report; variants: base, block5, allyears (L), warming (forced history to 2019, then its last 30-year trend continued),
conditional (the observed climate of the sample is kept in the climate that
carries the true response, and only later years are simulated), synthetic (every year of the record resampled, for L from all its years; checks the method against the actual record). Output results/record_length.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import copy, glob, json, sys, warnings, numpy as np, pandas as pd
from bk_panel import Panel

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
    gap = m(1206.97) - m(185.0)

    def shock(x):
        if k == 'S':
            s = ns['fe2'](x)
            return s / s.std(ddof=1) * ns['obs_sd']
        s = ns['filt6'](x)[3 : 3 + T]
        return s / s.std(ddof=1) * ns['sdL']

    G = {q: x for q, x in ns['GC'].items() if k == 'S' or q in ns['passL']}
    step = L if T <= 160 else L // 2
    W = [(q, x[i : i + L] - x[i : i + L].mean()) for q, x in G.items() for i in range(0, len(x) - L + 1, step)]
    F = np.zeros(L)
    if variant == 'warming':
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
    rows, noise = [], []
    real = T == P.nT and variant != 'synthetic'
    ng = 1 if real else NG
    nj = n if real else NJ
    seen = variant == 'conditional'
    tr = np.array([np.r_[P.shock, x[P.nT :]] for x in sh]) if seen else sh  # climates that carry the true response
    for g in range(ng):
        Q = extended(P, T, src, blk, r, variant == 'synthetic', m(1206.97))
        b0 = Q.fit_many(Q.prepare(6), sh)
        noise.append([b0[:, 0].std(ddof=1), b0[:, 0].mean(), np.mean(np.abs(b0[:, 0] / b0[:, 1]) > 1.96)])
        base = Q.Y0, Q.W
        hit = []
        for j in (range(n) if real else r.choice(n, nj, replace=False)):
            e = gap * Q.effect(tr[j])
            Q.Y0, Q.W = base[0].copy(), base[1].copy()
            Q.Y0[1:] += e[:, None]
            Q.W[1:] += e[:, None]
            z = Q.fit_many(Q.prepare(6), np.vstack([sh, tr[[j]]]) if seen else sh)
            own = len(sh) if seen else j
            hit.append(
                [
                    np.mean(np.abs(z[:, 0]) >= abs(z[own, 0]) - 1e-12) <= 0.05,
                    np.mean(np.abs(z[:, 0] / z[:, 1]) >= abs(z[own, 0] / z[own, 1]) - 1e-12) <= 0.05,
                ]
            )
        rows.append(np.mean(hit, 0))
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
        'noise_sd': float(N[:, 0].mean()),
        'noise_sd_range_over_output_records': [float(q) for q in np.percentile(N[:, 0], [2.5, 97.5])],
        'noise_mean': float(N[:, 1].mean()),
        'study_test_rejects_without_effect': float(N[:, 2].mean()),
    }
    print({a: (round(b, 3) if isinstance(b, float) else b) for a, b in o.items()}, flush=True)
    json.dump(o, open(f'{RESULTS}/_reclen_{k}_{last}_{variant}.json', 'w'), indent=1)


JOBS = [(k, y, 'base') for k in 'SL' for y in (2019, 2035, 2050, 2075, 2100)] + [
    ('S', 2019, 'warming'),
    ('L', 2019, 'warming'),
    ('S', 2050, 'conditional'),
    ('L', 2050, 'conditional'),
    ('S', 2100, 'conditional'),
    ('L', 2100, 'conditional'),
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
