"""What does a significant estimate say about the size of the effect? Added after the main results were known. If the true response is m times the published one, m times
the published effect of the observed climate is removed from the outcome, the same response is planted through one simulated climate, and the study's own regression and test are applied to that climate; every
simulated climate serves once. Among the significant estimates of damage we record the size relative to the truth (exaggeration ratio, Gelman & Carlin 2014)
and the share with the wrong sign. For global temperature (country panel) sizes are expressed as a multiple of the published response and as a
social cost of carbon with the study's growth model: scaled (the published ten-year response shape times the multiple) and, for true values of US$185 and
US$1,207, full (the model fitted to each climate's own response over years 0 to 10, as the study does, with the published temperature response).
Parts: S, L (global temperature, 1960-2019 and 1860-2019; control runs), SF, LF (the same with the actual forced history added), CM (El Nino).
Usage: python ... <part> | report. Output results/exaggeration.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, sys, numpy as np, pandas as pd
import bk_model as M
from bk_panel import Panel

PARTS = ['S', 'L', 'SF', 'LF', 'CM']
TRUTHS = (0, 44, 185, 413, 800, 1207, 2000)
CFG = {
    'S': ('micc_pwt_panel.dta', 'gshock_plS.tab', 'lnrgdppc_pwt', 'bgtmp_bkly_awbasetsS', 63),
    'L': ('micc_bu_panel.dta', 'gshock_plL.tab', 'lnrgdppc_bud', 'bgtmp_noaa_awbasetsL', 172),
}


def describe(est, sig, truth, mods, conv=None):
    """est: estimates in the direction of damage; truth in the same unit; conv: estimate -> social cost of carbon. 95% intervals from resampling climate models."""
    est, sig, mods = np.asarray(est, float), np.asarray(sig, bool), np.asarray(mods)
    um = np.unique(mods)
    ix = [np.where(mods == m)[0] for m in um]
    r = np.random.default_rng(412)

    def st(i):
        e, s = est[i], sig[i]
        d = s & (e > 0)
        x = e[d]
        v = conv(x) if conv else None
        return [
            s.mean(),
            d.mean(),
            (s & (e < 0)).sum() / max(s.sum(), 1),
            x.mean() if len(x) else np.nan,
            np.median(x) if len(x) else np.nan,
            v.mean() if conv and len(x) else np.nan,
            np.median(v) if conv and len(x) else np.nan,
        ]

    a = st(np.arange(len(est)))
    B = np.array([st(np.concatenate([ix[k] for k in r.integers(0, len(um), len(um))])) for _ in range(2000)])
    names = (
        'significant',
        'significant_damage',
        'wrong_sign_among_significant',
        'mean_significant_damage',
        'median_significant_damage',
        'mean_scc',
        'median_scc',
    )
    o = {
        k: {'value': float(v), 'CI': [float(q) for q in np.nanpercentile(b, [2.5, 97.5])]}
        for k, v, b in zip(names, a, B.T)
        if np.isfinite(v)
    }
    o.update(
        n=len(est),
        n_significant_damage=int((sig & (est > 0)).sum()),
        truth=float(truth),
        mean_of_all=float(est.mean()),
        sd_of_all=float(est.std(ddof=1)),
    )
    if truth > 0 and 'mean_significant_damage' in o:
        o['exaggeration'] = {
            'mean': o['mean_significant_damage']['value'] / truth,
            'mean_CI': [q / truth for q in o['mean_significant_damage']['CI']],
            'median': o['median_significant_damage']['value'] / truth,
            'smallest': float(est[sig & (est > 0)].min() / truth),
            'mean_relative_to_average_estimate': o['mean_significant_damage']['value'] / float(est.mean()),
        }  # the last removes the average bias of the regression
    return o


def forced(k, ns):
    if k == 'S':
        z = [np.load(f) for f in sorted(glob.glob(f'{DERIVED}/cmip6_hist_ssp245/gmst_*.npz'))]
        T = [q['T'] for q in z if len(q['years']) == 63 and q['years'][0] == 1957]
        return np.mean([t - t.mean() for t in T], 0)
    lng = {}
    for f in sorted(glob.glob(f'{DERIVED}/bhm_country_tas_historical/btas_*.npz')):
        z = np.load(f)
        m = _os.path.basename(f)[5:-4].rsplit('_', 1)[0]
        if len(z['gyears']) == 172 and z['gyears'][0] == 1850 and m not in lng:
            lng[m] = z['G'] - z['G'].mean()
    return np.mean(list(lng.values()), 0)


def scc_curve(pub, v, tv):
    pulse, _ = M.pulse()
    zeta, _ = M.damage(pub['b' + v].values, pub[tv].values)
    g = np.arange(-6, 10.01, 0.5)
    s = np.array([M.counterfactual(m * zeta, M.CO2SIZE * pulse, scc=True) for m in g])
    return g, s


def panel(part):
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
    f, t, v, tv, L = CFG[k]
    pub = pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t')
    irf = pub['b' + v].values
    P = Panel(f'{RAW}/bilal_kanzig/{f}', k, irf)
    W = ns['windows'](L)
    mods = [m for m, _ in W]
    F = forced(k, ns) if part.endswith('F') else 0.0
    sh = [(ns['shock60'] if k == 'S' else ns['shockL'])(w + F) for _, w in W]
    g, s = scc_curve(pub, v, tv)
    conv = lambda x: np.interp(x, g, s)
    base = P.effect(P.shock)
    eff = P.effect
    H = range(2, 9)
    pulse, _ = M.pulse()
    temp = pub[tv].values
    o = {
        'published': {'h6': irf[6], 'mean_2_6': irf[2:7].mean(), 'scc': float(conv(1.0))},
        'n_windows': len(sh),
        'models': len(set(mods)),
        'by_truth': {},
    }
    for scc in TRUTHS:
        m = float(np.interp(scc, s, g))
        R = np.zeros((len(sh), len(H), 2))
        cal = np.full(len(sh), np.nan)
        for j, x in enumerate(sh):
            P.effect = lambda _s: m * (
                base - eff(x)
            )  # remove m times the published response to the observed climate, plant it through climate j
            for a, h in enumerate(H):
                q = P.prepare(h, 1.0)
                R[j, a] = P.fit(q, x)
                if h == 6 and scc in (0, 185, 1207):
                    z = P.fit_many(q, sh)
                    z = np.abs(z[:, 0] / z[:, 1])
                    cal[j] = np.mean(z >= z[j] - 1e-12)  # simulation-based p-value of this estimate
        P.effect = eff
        full = {}
        if scc in (185, 1207):  # the study's own conversion, for significant damage at year six
            for j in np.where((R[:, 4, 0] / R[:, 4, 1]) * np.sign(irf[6]) > 1.96)[0]:
                x = sh[j]
                P.effect = lambda _s: m * (base - eff(x))
                y = np.array([P.fit(P.prepare(h, 1.0), x)[0] for h in range(11)])
                full[int(j)] = float(M.counterfactual(M.damage(y, temp)[0], M.CO2SIZE * pulse, scc=True))
            P.effect = eff
        e6, tt = R[:, 4, 0] / irf[6], R[:, :, 0] / R[:, :, 1]
        e26, t26 = R[:, :5, 0].mean(1) / irf[2:7].mean(), R[:, :5, 0].mean(1) / R[:, :5, 1].mean(1)
        allsig = (np.abs(tt) > 1.96).all(1) & (np.abs(np.sign(tt).sum(1)) == len(H))
        d = {
            'multiple': m,
            'year_6': describe(e6, np.abs(tt[:, 4]) > 1.96, m, mods, conv),
            'years_2_to_6': describe(e26, np.abs(t26) > 1.96, m, mods, conv),
            'significant_every_year_2_to_8': describe(e6, allsig, m, mods, conv),
        }
        if np.isfinite(cal).all():
            d['year_6_simulation_based_test'] = describe(e6, cal <= 0.05, m, mods, conv)
        if full:
            v_ = np.array(list(full.values()))
            ix_ = [v_[[mods[j] == q for j in full]] for q in sorted({mods[j] for j in full})]
            rs = np.random.default_rng(413)
            bt = [np.median(np.concatenate([ix_[i] for i in rs.integers(0, len(ix_), len(ix_))])) for _ in range(2000)]
            d['full_conversion_year_6'] = {
                'n': len(v_),
                'share_of_climates': len(v_) / len(sh),
                'median_CI': [float(q) for q in np.percentile(bt, [2.5, 97.5])],
                'estimates': [round(float(q), 1) for q in v_],
                'mean': float(v_.mean()),
                'median': float(np.median(v_)),
                'quartiles': [float(q) for q in np.percentile(v_, [25, 75])],
                'share_within_half_of_published': float(np.mean(np.abs(v_ / 1206.97 - 1) <= 0.5)),
            }
            print(part, scc, 'full', len(v_), np.median(v_), flush=True)
        if scc == 185:
            d['estimates_year_6'] = {
                'multiple': [round(float(q), 4) for q in e6],
                'scc': [round(float(q), 1) for q in conv(e6)],
                'significant': [bool(q) for q in np.abs(tt[:, 4]) > 1.96],
            }
        o['by_truth'][str(scc)] = d
        for q in d:
            if q not in ('multiple', 'estimates_year_6', 'full_conversion_year_6'):
                u = d[q]
                print(
                    part,
                    scc,
                    q,
                    {
                        a: round(u[a]['value'], 3)
                        for a in (
                            'significant',
                            'significant_damage',
                            'wrong_sign_among_significant',
                            'mean_scc',
                            'median_scc',
                        )
                        if a in u
                    },
                    'n',
                    u['n_significant_damage'],
                    'ratio',
                    {a: np.round(b, 2).tolist() for a, b in u.get('exaggeration', {}).items()},
                    'all',
                    round(u['mean_of_all'], 2),
                    round(u['sd_of_all'], 2),
                    flush=True,
                )
    return o


def cm():
    g = {'__file__': __file__}
    exec(open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0], g)
    G, gc = g['G'], g['gc']
    sc = lambda e, c: (e / e.std(ddof=1) * g['obsE_sd'], c / c.std(ddof=1) * g['obsC_sd'])
    mods = [w[0] for w in g['wins']]
    Xs = [g['design'](*sc(e, c)) for _, e, c in g['wins']]
    X0 = g['design'](g['E0'], g['C0'])
    b0 = np.linalg.lstsq(X0, g['yd'], rcond=None)[0]
    Lo = float(g['cL'] @ b0)
    pub = np.where([n.startswith('e') for n in g['names']], b0, 0.0)
    pub *= Lo / (pub @ g['cL'])
    o = {'published': Lo, 'n_windows': len(Xs), 'by_truth': {}}
    for m in (0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5):
        e, t = [], []
        for X in Xs:
            Xi = np.linalg.inv(X.T @ X)
            a = X @ (Xi @ g['cL'])
            y = g['yd'] + m * ((X - X0) @ pub)
            u = y - X @ (Xi @ (X.T @ y))
            s = np.bincount(gc, weights=a * u, minlength=G)
            b = a @ y
            e.append(b / Lo)
            t.append(b / np.sqrt(G / (G - 1) * (s**2).sum()))
        d = describe(e, np.abs(t) > 1.96, m, mods)
        o['by_truth'][str(m)] = d
        print(
            'CM',
            m,
            {a: round(d[a]['value'], 3) for a in ('significant', 'significant_damage', 'wrong_sign_among_significant')},
            d.get('exaggeration'),
            'all',
            round(d['mean_of_all'], 2),
            round(d['sd_of_all'], 2),
            flush=True,
        )
    return o


for a in sys.argv[1:] or PARTS + ['report']:
    if a == 'report':
        json.dump(
            {p: json.load(open(f'{RESULTS}/_exag_{p}.json')) for p in PARTS},
            open(f'{RESULTS}/exaggeration.json', 'w'),
            indent=1,
        )
        [_os.remove(f'{RESULTS}/_exag_{p}.json') for p in PARTS]
        print('done')
    else:
        json.dump(cm() if a == 'CM' else panel(a), open(f'{RESULTS}/_exag_{a}.json', 'w'), indent=1, default=float)
