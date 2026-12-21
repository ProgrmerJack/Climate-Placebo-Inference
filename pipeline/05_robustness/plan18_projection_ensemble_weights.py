"""Dependence of the projection result on ensemble composition.
Regenerates the SSP2-4.5 draws of plan17_projection_consequences.py (same code and seeds), checks them against plan17_projection.json, then reports
model-equal-weighted and one-simulation-per-model statistics and a three-way variance split. Output results/plan18_ensemble.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, os, sys, numpy as np

src = open(f'{ROOT}/pipeline/05_robustness/plan17_projection_consequences.py').read()
pre = src.split("res = {'seen_before'")[0]
exec(pre)  # coefficients, SSP data, climate(), dg_of(), losses()
pc = json.load(open(f'{RES}/plan12_BC.json'))['C_CM']
GRID = np.round(np.arange(-3, 6.0001, 0.05), 2)


def cd_sampler(p):
    H = np.where(GRID <= 1, p / 2, 1 - p / 2)
    H = np.maximum.accumulate(H)
    return lambda u: np.interp(u, H, GRID)


samp = {
    'P2': cd_sampler(np.array(pc['p_curve'])),
    'P2s': cd_sampler(np.array(json.load(open(f'{OUT}/plan17_stud_pcurve.json'))['p_curve'])),
}
tpub = -6.940922808553571
NM = 2000
MG = np.round(np.arange(-3, 6.0001, 0.01), 2)
bbar_m, bbar_i = Bm.mean(0), Bi.mean(0)
P17 = json.load(open(f'{OUT}/plan17_projection.json'))
RI = RATES.index(0.02)


def wquant(x, w, q):
    o = np.argsort(x)
    x, w = x[o], w[o]
    c = (np.cumsum(w) - 0.5 * w) / w.sum()
    return float(np.interp(q, c, x))


def summ(A, wsim):
    """A: sims x draws (one rate); wsim: weight per simulation (sums to 1)."""
    n = A.shape[1]
    w = np.repeat(wsim / n, n)
    f = A.ravel()
    q = {k: wquant(f, w, v) for k, v in (('q025', 0.025), ('median', 0.5), ('q975', 0.975))}
    q['width95'] = q['q975'] - q['q025']
    q['P_net_loss'] = float(np.sum(w * (f < 0)))
    return q


def decomp(A, wsim, fam):
    """weighted three-way split: within simulation (coefficient), between members within model, between models."""
    n = A.shape[1]
    mu = A.mean(1)
    tot_mean = np.sum(wsim * mu)
    within = np.sum(wsim * A.var(1))
    fams = sorted(set(fam))
    fm = {f: np.sum(wsim[fam == f] * mu[fam == f]) / np.sum(wsim[fam == f]) for f in fams}
    between_mem = np.sum(wsim * (mu - np.array([fm[f] for f in fam])) ** 2)
    between_mod = np.sum(wsim * (np.array([fm[f] for f in fam]) - tot_mean) ** 2)
    tot = within + between_mem + between_mod
    return {
        'coefficient': float(within / tot),
        'between_members_within_model': float(between_mem / tot),
        'between_models': float(between_mod / tot),
    }


res = {}
for persist in ('partial', 'full'):
    Pm, Pi = persist_expand(Bm, persist), persist_expand(Bi, persist)
    pbm, pbi = persist_expand(bbar_m[None], persist)[0], persist_expand(bbar_i[None], persist)[0]
    e = 'ssp245'
    gpc, pop, gdp, gr = ssp_series(e)
    CL = climate(e)
    mods = sorted(CL)
    r_ = rng(200)
    U = r_.random((len(mods), NM))
    Z = r_.standard_normal((len(mods), NM))
    D = {'P0': [], 'P1': [], 'P2': [], 'P2s': []}
    for j, m in enumerate(mods):
        C = CL[m]
        dgb = np.stack([dg_of(Pm[b], Pi[b], C) for b in range(NB)])
        dg1 = dg_of(pbm, pbi, C)
        D['P0'].append(losses(dgb, gpc, pop, gdp, gr)[:, RI])
        Lg = losses(MG[:, None, None] * dg1[None], gpc, pop, gdp, gr)[:, RI]
        for k, mv in (('P1', 1 + Z[j] / abs(tpub)), ('P2', samp['P2'](U[j])), ('P2s', samp['P2s'](U[j]))):
            D[k].append(np.interp(mv, MG, Lg))
        print(persist, j, m, flush=True)
    D = {k: np.array(v) for k, v in D.items()}
    fam = np.array([m.split('_')[0] for m in mods])
    fams = sorted(set(fam))
    w_sim = np.full(len(mods), 1 / len(mods))
    w_mod = np.array([1 / (len(fams) * np.sum(fam == f)) for f in fam])
    first = np.array([j == min(np.where(fam == f)[0]) for j, f in enumerate(fam)])
    w_one = first / first.sum()
    key = f'ssp245_{persist}'
    o = {'models': {f: int(np.sum(fam == f)) for f in fams}}
    # check vs plan17_projection.json (equal simulation weights; numpy percentiles as there)
    k17 = P17.get(key)
    if k17:
        o['check_vs_plan17'] = {
            k: bool(
                abs(np.median(D[k].ravel()) - k17[k]['0.02']['median']) < 1e-9
                and abs(np.percentile(D[k].ravel(), 2.5) - k17[k]['0.02']['q025']) < 1e-9
            )
            for k in D
        }
    for tag, w in (('equal_simulation', w_sim), ('model_equal', w_mod), ('one_per_model', w_one)):
        S = {k: summ(D[k], w) for k in D}
        S['ratios'] = {
            'P2_over_P1': S['P2']['width95'] / S['P1']['width95'],
            'P2_over_P0': S['P2']['width95'] / S['P0']['width95'],
            'P2s_over_P1': S['P2s']['width95'] / S['P1']['width95'],
        }
        S['variance_P0'] = decomp(D['P0'], w, fam)
        S['variance_P2'] = decomp(D['P2'], w, fam)
        o[tag] = S
    res[key] = o
    print(
        key,
        {
            t: (
                round(o[t]['P0']['median'], 1),
                round(o[t]['P0']['q025'], 1),
                round(o[t]['P0']['q975'], 1),
                round(o[t]['ratios']['P2_over_P1'], 3),
                o[t]['variance_P0'],
            )
            for t in ('equal_simulation', 'model_equal', 'one_per_model')
        },
        o.get('check_vs_plan17'),
        flush=True,
    )
    json.dump(res, open(f'{OUT}/plan18_ensemble.json', 'w'), indent=1, default=float)
for t in ('equal_simulation', 'model_equal', 'one_per_model'):
    res.setdefault('persistence_median_ratio', {})[t] = (
        res['ssp245_full'][t]['P0']['median'] / res['ssp245_partial'][t]['P0']['median']
    )
res['reading'] = (
    'robust to ensemble composition'
    if all(res['ssp245_partial'][t]['ratios']['P2_over_P1'] < 1.25 for t in ('model_equal', 'one_per_model'))
    else 'composition-dependent'
)
print(res['persistence_median_ratio'], res['reading'], flush=True)
json.dump(res, open(f'{OUT}/plan18_ensemble.json', 'w'), indent=1, default=float)
