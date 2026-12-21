"""How large must a lasting effect be before these records can detect it? Added after the main results were known. The published effect is removed from the
outcome, an effect of m times the published response is planted through one simulated climate, and that climate is tested against all others;
every simulated climate serves once as the truth (simulation-based test, studentized; F for the local panel). Reported: power at each m, and the m at which power reaches 80%.
Usage: python ... <part> | report, parts CM BK60 BK160 PANEL60 PANEL160 KR BHM (no argument: everything). Output results/detectable_effects.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, sys, numpy as np, pandas as pd

A, B = f'{ROOT}/pipeline/03_case_studies/', f'{ROOT}/pipeline/05_robustness/'
PARTS = ['CM', 'BK60', 'BK160', 'PANEL60', 'PANEL160', 'KR', 'BHM']


def share(T, idx, n):
    """T: windows x truths, statistic of every window on the outcome with the effect planted through truth j; share of truths with p <= 0.05"""
    T = np.abs(T)
    own = T[idx, np.arange(len(idx))]
    return float(np.mean(((T >= own - 1e-12).sum(0)) / n <= 0.05))


def finish(tag, ms, pw, nt, unit, size, n):
    ms, pw = np.array(ms, float), np.array(pw)
    k = np.where(pw >= 0.8)[0]
    i = int(k[0]) if len(k) else None
    m80 = None if i is None else float(ms[i] if i == 0 else np.interp(0.8, pw[i - 1 : i + 1], ms[i - 1 : i + 1]))
    o = {
        'multiples': ms.tolist(),
        'power': pw.tolist(),
        'n_truths': nt,
        'n_windows': n,
        'mc_se_at_80': float(np.sqrt(0.16 / nt)),
        'multiple_at_80': m80,
        'unit': unit,
        'published_size': size,
        'detectable_size': None if m80 is None else m80 * size,
    }
    json.dump(o, open(f'{RESULTS}/_detect_{tag}.json', 'w'), indent=1)
    print(
        tag,
        'power',
        dict(zip(ms.tolist(), np.round(pw, 2).tolist())),
        '80% at',
        m80,
        '=',
        o['detectable_size'],
        unit,
        flush=True,
    )


def linear(tag, ms, y0, V, idx, stat, unit, size):
    """stat(k, Y) -> (estimate, scores) linear in the outcome; V: planted effects of the chosen truths (observations x truths)"""
    n = stat.n
    Y = np.column_stack([y0, V])
    P = [stat(k, Y) for k in range(n)]
    pw = []
    for m in ms:
        pw.append(
            share(
                np.array(
                    [(e[0] + m * e[1:]) / np.sqrt(stat.fac * ((s[:, [0]] + m * s[:, 1:]) ** 2).sum(0)) for e, s in P]
                ),
                idx,
                n,
            )
        )
    finish(tag, ms, pw, len(idx), unit, size, n)


def bk(tag):
    ns = {'__file__': __file__}
    src = open(B + 'global_temperature_identical_processing.py').read()
    exec('from paths import *\n' + src.split('res = {}\nact = {}')[0].split('"""', 2)[2], ns)
    S = '60' in tag[-2:] and not tag.endswith('160')
    W = ns['windows'](63 if S else 172)
    sh = [ns['shock60'](w) if S else ns['shockL'](w) for _, w in W]
    n = len(sh)
    idx = np.arange(n)
    ms = [0.5, 1, 1.5, 2, 3, 4]
    if tag.startswith('BK'):
        irf = pd.read_csv(f"{RAW}/bilal_kanzig/gshock_ts{'S' if S else 'L'}.tab", sep='\t').iloc[:, 3].values
        ly, s0 = (ns['ly0'], np.asarray(ns['sh0'], float)) if S else (ns['lyL'], ns['shL0'])
        eff = lambda s: np.array([sum(irf[min(t - k, 10)] * s[k] for k in range(t + 1)) for t in range(len(s))])
        fit = (lambda s, y: ns['lpn'](s, y)) if S else (lambda s, y: ns['lpl'](s, y))
        y0 = ly - eff(s0)
        stat = lambda y: np.array([np.divide(*fit(s, y)) for s in sh])
        size = abs(irf[6])
        pw = [share(np.column_stack([stat(y0 + m * eff(sh[j])) for j in idx]), idx, n) for m in ms]
    else:
        from bk_panel import Panel

        t, v, f = (
            ('gshock_plS.tab', 'lnrgdppc_pwt', 'micc_pwt_panel.dta')
            if S
            else ('gshock_plL.tab', 'lnrgdppc_bud', 'micc_bu_panel.dta')
        )
        irf = pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t')['b' + v].values
        P = Panel(f'{RAW}/bilal_kanzig/{f}', 'S' if S else 'L', irf)
        size = abs(irf[6])
        base = P.effect(P.shock)
        eff = P.effect

        def col(j, m):
            P.effect = lambda s: base - m * eff(sh[j])
            q = P.prepare(6, 1.0)
            P.effect = eff
            r = P.fit_many(q, sh)
            return r[:, 0] / r[:, 1]

        pw = [share(np.column_stack([col(j, m) for j in idx]), idx, n) for m in ms]
    finish(tag, ms, pw, len(idx), 'log points of GDP per degree C after six years', float(size), n)


def cm():
    ns = {'__file__': __file__}
    exec(open(A + 'callahan_mankin.py').read().split("res = {'gate'")[0], ns)
    g, G, gc = ns, ns['G'], ns['gc']
    sc = lambda e, c: (e / e.std(ddof=1) * g['obsE_sd'], c / c.std(ddof=1) * g['obsC_sd'])
    Xs = [g['design'](*sc(e, c)) for _, e, c in g['wins']]
    X0 = g['design'](g['E0'], g['C0'])
    b0 = np.linalg.lstsq(X0, g['yd'], rcond=None)[0]
    Lo = float(g['cL'] @ b0)
    pub = np.where([n.startswith('e') for n in g['names']], b0, 0.0)
    pub *= Lo / (pub @ g['cL'])
    idx = np.arange(len(Xs))

    def stat(k, Y):
        X = Xs[k]
        Xi = np.linalg.inv(X.T @ X)
        a = X @ (Xi @ g['cL'])
        E = (Y - X @ (Xi @ (X.T @ Y))) * a[:, None]
        s = np.zeros((G, Y.shape[1]))
        np.add.at(s, gc, E)
        return a @ Y, s

    stat.n, stat.fac = len(Xs), G / (G - 1)
    linear(
        'CM',
        [0.25, 0.5, 0.75, 1, 1.5, 2],
        g['yd'] - X0 @ pub,
        np.column_stack([Xs[j] @ pub for j in idx]),
        idx,
        stat,
        'per cent of cumulative growth over five years per unit of the El Nino index, at the teleconnection of Peru',
        100 * abs(Lo),
    )


def kr():
    ns = {'__file__': __file__}
    src = open(B + 'plan15_local_panel_cyclones.py').read()
    exec(open(A + 'krichene.py').read().split("obs = analyse(P0)")[0], ns)
    g = ns
    Ps = [g['qmap'](g['EXP'][w]) for w in range(g['EXP'].shape[0])]
    F, G, gi, cL, yres = g['F'], g['G'], g['gi'], g['cL'], g['yres']
    X = [F.resid(F.X(P)) for P in Ps]
    Lo = float(cL @ np.linalg.lstsq(F.resid(F.X(g['P0'])), yres, rcond=None)[0])
    inc = np.diff(np.r_[0.0, g['PUB_CUM']])
    pub = inc * (Lo / inc.sum())
    y0 = yres - F.resid((F.X(g['P0']) @ pub)[:, None])[:, 0]
    idx = np.arange(len(X))

    def stat(k, Y):
        Xi = np.linalg.inv(X[k].T @ X[k])
        a = X[k] @ (Xi @ cL)
        E = (Y - X[k] @ (Xi @ (X[k].T @ Y))) * a[:, None]
        s = np.zeros((G, Y.shape[1]))
        np.add.at(s, gi, E)
        return a @ Y, s

    stat.n, stat.fac = len(X), G / (G - 1)
    linear(
        'KR',
        [0.5, 1, 1.5, 2, 3, 4],
        y0,
        np.column_stack([F.resid((F.X(Ps[j]) @ pub)[:, None])[:, 0] for j in idx]),
        idx,
        stat,
        'per cent of cumulative growth over eight years per unit of exposure',
        100 * abs(Lo),
    )


def bhm():
    src = open(B + 'plan15_local_panel_cyclones.py').read()
    ns = {'__file__': __file__}
    exec(src.split("out = {'BHM': {}}")[0].split('"""', 2)[2], ns)
    s5, wins, X5, R5, rawX, Fstat = (ns[k] for k in ('s5', 'wins', 'X5', 'R5', 'rawX', 'Fstat'))
    n = len(wins)
    b, g5 = ns['b5o'], ns['RX0'] @ ns['b5o']
    idx = np.arange(n)
    ms = [1, 2, 3, 4, 6]
    # everything is linear in the planted size m: regressions and cluster scores are computed once for the outcome without effect and for each planted effect
    Y = s5.res(np.column_stack([s5.y - g5] + [rawX(wins[j], s5) @ b for j in idx]))
    o = np.argsort(s5.gc, kind='stable')
    cut = np.r_[0, np.where(np.diff(s5.gc[o]))[0] + 1]
    Yo = Y[o]
    T = np.zeros((len(ms), n, n))
    for k, X in enumerate(X5):
        Xo = X[o]
        Xi = np.linalg.inv(X.T @ X)
        H = Xo @ (Xi @ R5.T)
        be = Xi @ (Xo.T @ Yo)
        E = Yo - Xo @ be
        r = R5 @ be
        S = np.stack([np.add.reduceat(H[:, [q]] * E, cut) for q in range(2)], 2)  # cluster x outcome x 2
        for a_, m in enumerate(ms):
            rm, Sm = r[:, [0]] + m * r[:, 1:], S[:, [0]] + m * S[:, 1:]
            V = s5.fac * np.einsum('gji,gjk->jik', Sm, Sm)
            T[a_, k] = np.einsum('ij,jik,kj->j', rm, np.linalg.inv(V), rm) / 2
    pw = [share(T[a_], idx, n) for a_ in range(len(ms))]
    finish('BHM', ms, pw, len(idx), 'multiple of the published five-lag response (joint F)', 1.0, n)


a = sys.argv[1:] or PARTS + ['report']
for k in a:
    if k == 'report':
        o = {p: json.load(open(f'{RESULTS}/_detect_{p}.json')) for p in PARTS}
        json.dump(o, open(f'{RESULTS}/detectable_effects.json', 'w'), indent=1)
        [os.remove(f'{RESULTS}/_detect_{p}.json') for p in PARTS]
        print('done')
    else:
        {'CM': cm, 'KR': kr, 'BHM': bhm}.get(k, lambda: bk(k))()
