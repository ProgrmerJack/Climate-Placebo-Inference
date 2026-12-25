"""Global temperature: the study's country panel, and what calibrated uncertainty means for the social cost of carbon (SCC). Added after the main results
were known. The published SCC (US$1,207; 95% interval 399-2,015) rests on the country-panel response to the global temperature shock, so
(1) the panel is reproduced (lib/bk_panel.py) and tested with the same placebo climates as the world aggregate, and (2) the study's growth model
(lib/bk_model.py) translates scaled responses into the SCC and the welfare loss. (3) the calibrated intervals are repeated with the actual forced history added to every
placebo climate, uncentred and centred on the placebo mean. (4) the same for 1860-2019 without shocks in the years of the two world wars (see influential_years.py).
Usage: python ... S | L | LW | SF | LF | LWF | report (S: 1960-2019, L: 1860-2019, W: without the war years, F: with forcing; without argument everything).
Output results/bk_panel_scc.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, sys, numpy as np, pandas as pd
import bk_model as M
from bk_panel import USD2020, WARS, Panel

ident = (
    open(f'{ROOT}/pipeline/05_robustness/global_temperature_identical_processing.py')
    .read()
    .split('res = {}\nact = {}')[0]
    .split('"""', 2)[2]
)
CFG = {
    'S': (
        'micc_pwt_panel.dta',
        'gshock_plS.tab',
        'lnrgdppc_pwt',
        'bgtmp_bkly_awbasetsS',
        63,
        1206.96927919086,
        34.8677058262644,
    ),
    'L': (
        'micc_bu_panel.dta',
        'gshock_plL.tab',
        'lnrgdppc_bud',
        'bgtmp_noaa_awbasetsL',
        172,
        1519.6266973214,
        41.8263685923952,
    ),
}
GRID = np.round(np.arange(-3, 8.0001, 0.05), 2)


def run(k):
    tag, k = k, k[0]
    ns = {'__file__': __file__}
    exec('from paths import *\n' + ident, ns)
    f, t, v, tv, L, scc0, w0 = CFG[k]
    pub = pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t')
    irf, se = pub['b' + v].values, pub['se' + v].values
    P = Panel(f'{RAW}/bilal_kanzig/{f}', k, irf)
    W = ns['windows'](L)
    mods = np.array([m for m, _ in W])
    sh = [ns['shock60'](w) if k == 'S' else ns['shockL'](w) for _, w in W]
    pre = {h: P.prepare(h) for h in range(11)}
    ob = np.array([P.fit(pre[h], P.shock) for h in range(11)])
    dmax = float(np.abs(ob - np.column_stack([irf, se])).max())
    assert dmax < 1e-4, dmax
    if tag == 'LW':
        P.skip = WARS
        pre = {h: P.prepare(h) for h in range(11)}
        ob = np.array([P.fit(pre[h], P.shock) for h in range(11)])
    B = np.stack([P.fit_many(pre[h], sh) for h in range(11)], 1)
    T = B[:, :, 0] / B[:, :, 1]
    rej = np.abs(T) > 1.96
    to = ob[:, 0] / ob[:, 1]
    rate, pval = ns['rate'], ns['pval']
    o = {
        'check_max_abs_diff': dmax,
        'n_windows': len(sh),
        'models': len(set(mods)),
        'countries': pre[6]['countries'],
        'n_obs_h6': pre[6]['n'],
        'obs_h6': ob[6].tolist(),
    }
    o['FPR_by_h'] = {str(h): rate(rej[:, h]) for h in range(11)}
    o['FPR_any_h'] = rate(rej.any(1))
    o['p'] = {str(h): {'raw': pval(B[:, h, 0], ob[h, 0]), 'stud': pval(T[:, h], to[h])} for h in (0, 6, 10)}
    o['WY'] = ns['wy'](B[:, 6, 0], T[:, 6], ob[6, 0], to[6])[0]
    o['mboot_p_stud'] = ns['mboot'](T[:, 6], to[6], mods, 360)
    avg = lambda b: (
        b[..., 2:7, 0].mean(-1),
        b[..., 2:7, 0].mean(-1) / b[..., 2:7, 1].mean(-1),
    )  # the study's SCC interval uses horizons 2-6
    a0, a1 = avg(B), avg(ob)
    o['p_mean_h2_6'] = {'raw': pval(a0[0], a1[0]), 'stud': pval(a0[1], a1[1])}
    o['FPR_all_years_2_to_8'] = rate(rej[:, 2:9].all(1))
    QS = ('raw', 'stud', 'raw_2_6', 'stud_2_6')
    at = {}

    def pcurve(m):
        """p-values of 'true effect = m x published response' for the four statistics (cached)"""
        m = round(float(m), 2)
        if m in at:
            return at[m]
        pm = {h: P.prepare(h, m) for h in range(2, 7)}
        bo = np.array([P.fit(pm[h], P.shock) for h in range(2, 7)])
        R = np.stack([P.fit_many(pm[h], sh) for h in range(2, 7)], 1)
        at[m] = {
            'raw': pval(R[:, 4, 0], bo[4, 0]),
            'stud': pval(R[:, 4, 0] / R[:, 4, 1], bo[4, 0] / bo[4, 1]),
            'raw_2_6': pval(R[:, :, 0].mean(1), bo[:, 0].mean()),
            'stud_2_6': pval(R[:, :, 0].mean(1) / R[:, :, 1].mean(1), bo[:, 0].mean() / bo[:, 1].mean()),
        }
        if m == 1.0:
            o['FPR_effect_removed_h6'] = rate(np.abs(R[:, 4, 0] / R[:, 4, 1]) > 1.96)
        return at[m]

    cur = {q: [pcurve(m)[q] for m in GRID] for q in QS}
    edge = {}
    for q in QS:  # ends of the calibrated sets, refined to steps of 0.01
        a = GRID[np.array(cur[q]) > 0.05]
        lo, hi = a.min(), a.max()
        f = [m for m in np.round(np.arange(lo - 0.05, lo + 0.005, 0.01), 2) if pcurve(m)[q] > 0.05]
        g = [m for m in np.round(np.arange(hi, hi + 0.055, 0.01), 2) if pcurve(m)[q] > 0.05]
        edge[q] = (float(min(f)), float(max(g)))
    o['p_curves'] = cur
    o['published_multiples_h6'] = [1 - 1.96 / abs(to[6]), 1 + 1.96 / abs(to[6])]
    # ---- social cost of carbon as a function of the size of the response
    pulse, _ = M.pulse()
    temp = pub[tv].values
    zeta, par = M.damage(irf, temp)
    scc = lambda m: M.counterfactual(m * zeta, M.CO2SIZE * pulse, scc=True)
    wel = lambda m: -100 * M.counterfactual(m * zeta, M.warming())[0]
    o['scc_check'] = {'port': scc(1.0), 'published': scc0, 'welfare_port': wel(1.0), 'welfare_published': w0}
    assert abs(scc(1.0) / scc0 - 1) < 1e-3 and abs(wel(1.0) / w0 - 1) < 1e-3
    d = (scc(1.01) - scc(0.99)) / 0.02
    z = 1.96 * np.mean(se[2:7] / np.abs(irf[2:7]))
    o['scc_interval_study_method'] = [scc(1.0) - z * d, scc(1.0) + z * d]
    if tag == 'LW':  # the response without the war years, converted as in the study (published temperature response)
        zw = M.damage(ob[:, 0], temp)[0]
        f = lambda m: M.counterfactual(m * zw, M.CO2SIZE * pulse, scc=True)
        z = 1.96 * np.mean(ob[2:7, 1] / np.abs(ob[2:7, 0]))
        d = (f(1.01) - f(0.99)) / 0.02
        o['own_response'] = {
            'est_se': ob.tolist(),
            'scc': f(1.0),
            'scc_interval_study_method': [f(1.0) - z * d, f(1.0) + z * d],
        }
    o['scc_by_multiple'] = {str(m): scc(m) for m in GRID}
    o['welfare_by_multiple'] = {str(m): wel(m) for m in GRID if -1 <= m <= 4}
    for q, p in cur.items():
        a, b = edge[q]
        o[f'calibrated_{q}'] = {
            'multiples': [a, b],
            'scc': [scc(a), scc(b)],
            'welfare': [wel(a), wel(b)],
            'touches_grid_edge': bool(a <= GRID[0] or b >= GRID[-1]),
        }
    val = np.array([o['scc_by_multiple'][str(m)] for m in GRID])
    o['multiple_with_scc_185'] = float(np.interp(185.0 * USD2020, val, GRID))
    s0 = o['multiple_with_scc_185']
    # p of a social cost of carbon of US$185, for the main windows and for every other way of cutting the control runs (window starts shifted by o steps of 10 or 11 years, or 29)
    GC = ns['GC']
    ms = list(GC) if k == 'S' else [q for q in GC if q in ns['passL']]
    pm = [P.prepare(h, s0) for h in range(2, 7)]
    bo = np.array([P.fit(z, P.shock) for z in pm])
    o['p_at_scc_185_by_window_set'] = []
    for st in ((10, 11) if k == 'S' else (29,)):
        for of in range(6):
            x = [
                (
                    ns['shock60'](GC[c][i : i + L] - GC[c][i : i + L].mean())
                    if k == 'S'
                    else ns['shockL'](GC[c][i : i + L] - GC[c][i : i + L].mean())
                )
                for c in ms
                for i in range(of * st, len(GC[c]) - L + 1, L)
            ]
            R = np.stack([P.fit_many(z, x) for z in pm], 1)
            o['p_at_scc_185_by_window_set'].append(
                {
                    'step': st,
                    'offset': of,
                    'n': len(x),
                    'raw': pval(R[:, 4, 0], bo[4, 0]),
                    'stud': pval(R[:, 4, 0] / R[:, 4, 1], bo[4, 0] / bo[4, 1]),
                    'raw_2_6': pval(R[:, :, 0].mean(1), bo[:, 0].mean()),
                    'stud_2_6': pval(R[:, :, 0].mean(1) / R[:, :, 1].mean(1), bo[:, 0].mean() / bo[:, 1].mean()),
                }
            )
    o['p_at_scc_185'] = {q: o['p_at_scc_185_by_window_set'][0][q] for q in QS}
    json.dump(o, open(f'{RESULTS}/_bk_panel_scc_{tag}.json', 'w'), indent=1, default=float)
    print(
        tag,
        json.dumps(
            {a: b for a, b in o.items() if a not in ('p_curves', 'scc_by_multiple', 'welfare_by_multiple', 'FPR_by_h')},
            default=float,
            indent=0,
        ),
        flush=True,
    )


def run_forced(k):
    """calibrated intervals and p-values of US$185 when every placebo climate also contains the actual forced history"""
    import glob

    tag, k = k, k[0]
    ns = {'__file__': __file__}
    exec('from paths import *\n' + ident, ns)
    f, t, v, tv, L, scc0, w0 = CFG[k]
    pub = pd.read_csv(f'{RAW}/bilal_kanzig/{t}', sep='\t')
    irf = pub['b' + v].values
    P = Panel(f'{RAW}/bilal_kanzig/{f}', k, irf)
    P.skip = WARS if tag == 'LW' else ()
    W = ns['windows'](L)
    e = {'glob': glob, 'np': np, '_os': _os, 'DERIVED': DERIVED}
    exec(
        'def forced'
        + open(f'{ROOT}/pipeline/05_robustness/exaggeration.py')
        .read()
        .split('def forced')[1]
        .split('def scc_curve')[0],
        e,
    )
    F = e['forced'](k, ns)
    sh = [(ns['shock60'] if k == 'S' else ns['shockL'])(w + F) for _, w in W]
    pval = ns['pval']
    pulse, _ = M.pulse()
    zeta, _ = M.damage(irf, pub[tv].values)
    scc = lambda m: M.counterfactual(m * zeta, M.CO2SIZE * pulse, scc=True)
    at = {}

    def ps(m):
        m = round(float(m), 3)
        if m not in at:
            pm = [P.prepare(h, m) for h in range(2, 7)]
            b = np.array([P.fit(q, P.shock) for q in pm])
            R = np.stack([P.fit_many(q, sh) for q in pm], 1)
            r = {}
            for q, x, o_ in (
                ('raw', R[:, 4, 0], b[4, 0]),
                ('stud', R[:, 4, 0] / R[:, 4, 1], b[4, 0] / b[4, 1]),
                ('raw_2_6', R[:, :, 0].mean(1), b[:, 0].mean()),
                ('stud_2_6', R[:, :, 0].mean(1) / R[:, :, 1].mean(1), b[:, 0].mean() / b[:, 1].mean()),
            ):
                r[q] = pval(x, o_)
                r[q + '_centred'] = pval(x - x.mean(), o_ - x.mean())
            at[m] = r
        return at[m]

    s0 = float(
        np.interp(185.0 * USD2020, [scc(m) for m in (0, 0.05, 0.1, 0.15, 0.2, 0.25)], (0, 0.05, 0.1, 0.15, 0.2, 0.25))
    )
    o = {'n_windows': len(sh), 'multiple_with_scc_185': s0, 'p_no_effect': ps(0.0), 'p_at_scc_185': ps(s0)}
    for q in ps(0.0):
        a = np.array([m for m in GRID if ps(m)[q] > 0.05])
        lo, hi = a.min(), a.max()
        lo = min(m for m in np.round(np.arange(lo - 0.05, lo + 0.005, 0.01), 2) if ps(m)[q] > 0.05)
        hi = max(m for m in np.round(np.arange(hi, hi + 0.055, 0.01), 2) if ps(m)[q] > 0.05)
        o[f'calibrated_{q}'] = {
            'multiples': [float(lo), float(hi)],
            'scc': [scc(lo), scc(hi)],
            'touches_grid_edge': bool(lo <= GRID[0] or hi >= GRID[-1]),
            'gaps_inside': int(sum(lo < m < hi and ps(m)[q] <= 0.05 for m in GRID)),
        }
    json.dump(o, open(f'{RESULTS}/_bk_panel_scc_{tag}F.json', 'w'), indent=1, default=float)
    print(tag + 'F', json.dumps(o, default=float), flush=True)


a = sys.argv[1:] or ['S', 'L', 'LW', 'SF', 'LF', 'LWF', 'report']
for k in a:
    if k in ('S', 'L', 'LW'):
        run(k)
    elif k in ('SF', 'LF', 'LWF'):
        run_forced(k[:-1])
    else:
        fs = {
            '1960_2019': 'S',
            '1860_2019': 'L',
            '1960_2019_with_actual_forcing': 'SF',
            '1860_2019_with_actual_forcing': 'LF',
            '1860_2019_without_wars': 'LW',
            '1860_2019_without_wars_with_actual_forcing': 'LWF',
        }
        json.dump(
            {n: json.load(open(f'{RESULTS}/_bk_panel_scc_{q}.json')) for n, q in fs.items()},
            open(f'{RESULTS}/bk_panel_scc.json', 'w'),
            indent=1,
        )
        for q in fs.values():
            os.remove(f'{RESULTS}/_bk_panel_scc_{q}.json')
        print('done')
