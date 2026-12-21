"""Consequences of the physics-calibrated El Niño uncertainty for Callahan & Mankin's
projected losses. Numpy translation of their ENSO_Future_Damages.py (E index, "main"), reproduction checks G1/G2, projections P0-P3.
Output results/plan17_projection.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, os, sys, numpy as np, pandas as pd, xarray as xr
from functools import reduce

CMR = os.environ.get('CM_REPO', f'{RAW}/callahan_mankin') + '/'
OUT = os.environ.get('OUT', f'{RESULTS}')
RES = os.environ.get('RESIN', f'{RESULTS}')
EXPS = ['ssp245', 'ssp126', 'ssp370', 'ssp585'] if not os.environ.get('SMOKE') else ['ssp245']
RATES = [0.01, 0.02, 0.03, 0.05]
YD = np.arange(2020, 2100)
YS = np.arange(2020, 2101)
DF = {r: np.exp(-r * (YD - 2020)) for r in RATES}


def rng(k):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, k])))


# ---------------- coefficients (lag 5, PWT growth, no trend), their bootstrap draws
def coefs(kind):
    f = f'{CMR}RegressionResults/ENSO_teleconnection-{kind}_coefs_bootstrap-dist_lag5_e_e-and-c_gr_pwt_frac_trendnone.csv'
    d = pd.read_csv(f, index_col=0)
    return d.boot.values, d.iloc[:, 1:].values  # boot x 6


boot, Bm = coefs('interacted')
_, Bi = coefs('interaction')
NB = len(boot)


def persist_expand(B, persist):
    if persist == 'full':
        return B
    out = np.full((B.shape[0], 15), np.nan)
    out[:, 0:6] = B
    out[:, 9:15] = -B[:, ::-1]
    return out


# ---------------- observed teleconnections and SSP data
tc = xr.open_dataset(f'{CMR}Teleconnections/ENSO_observed_teleconnections_DJF_1960-2019.nc')
otc = tc.combined_corr_e_running
otc = otc.where(otc > 0)
gdp_in = pd.read_csv(f'{CMR}SSP/GDP/SSP_GDP.csv')
pop_in = pd.read_csv(f'{CMR}SSP/population/SSP_Population.csv')
countries = np.array([x for x in np.unique(sorted(gdp_in.Region.values)) if x in otc.iso.values])
countries_pop = np.array([x for x in np.unique(sorted(pop_in.Region.values)) if x in otc.iso.values])
obs_tc = otc.sel(iso=countries).values  # iso


def ssp_series(e):
    nm = e[0:4].upper()
    yrs5 = np.arange(2020, 2105, 5)
    G = np.full((len(countries), len(YS)), np.nan)
    P = np.full_like(G, np.nan)
    for i, c in enumerate(countries):
        v = gdp_in.loc[(gdp_in.Region == c) & (gdp_in.Scenario == nm), '2020':'2100'].values[0]
        G[i] = np.interp(YS, yrs5, v.astype(float)) * 1e9
        if c in countries_pop:
            v = pop_in.loc[
                (pop_in.Region == c) & (pop_in.Scenario == nm) & (pop_in.Model == 'IIASA-WiC POP'), '2020':'2100'
            ].values[0]
            P[i] = np.interp(YS, yrs5, v.astype(float)) * 1e6
    gpc = G / P
    gr = np.full((len(countries), len(YD)), np.nan)
    gr[:, 1:] = (gpc[:, 1:-1] - gpc[:, :-2]) / gpc[:, :-2]
    return gpc[:, :-1], P[:, :-1], G[:, :-1], gr  # iso x 2020..2099


def yearly_jfm(x, t):
    """their monthly_to_yearly_mean on months <= 3 after a one-month shift (DJF), weighted by month length."""
    s = pd.Series(x, index=t).shift(1)
    s = s[s.index.month <= 3]
    w = s.index.days_in_month.values.astype(float)
    v = s.values
    ok = np.isfinite(v)
    yrs = s.index.year.values
    out = {}
    for y in np.unique(yrs):
        k = yrs == y
        ww = w[k] / w[k].sum()
        out[y] = np.sum((v[k] * ww)[ok[k]]) / np.sum(ww[ok[k]]) if ok[k].any() else np.nan
    return pd.Series(out)


def climate(e):
    ef = sorted(x for x in os.listdir(f'{CMR}ENSO_Indices/CMIP6/') if ('historical-' + e in x) and x.endswith('.nc'))
    tf = sorted(x for x in os.listdir(f'{CMR}Teleconnections/CMIP6/') if ('historical-' + e in x) and x.endswith('.nc'))
    pre = lambda L: np.array([x.split('_')[0] + '_' + x.split('_')[1] for x in L])
    mods = reduce(np.intersect1d, (pre(ef), pre([x for x in tf if 'country_teleconnections_1940' in x])))
    out = {}
    for m in mods:
        d = xr.open_dataset(f'{CMR}ENSO_Indices/CMIP6/{m}_historical-{e}_ENSO_indices_1850-2099.nc')
        if not float(d.alpha) < -0.17:
            continue
        ey = yearly_jfm(d.e_index.values, pd.DatetimeIndex(d.time.values))
        eh, efu = ey.loc[1940:2019].values, ey.loc[2020:2099].values
        amp = efu.std(ddof=0) / eh.std(ddof=0) - 1  # xarray .std default ddof=0
        t = xr.open_dataset(
            f'{CMR}Teleconnections/CMIP6/{m}_historical-{e}_country_teleconnections_1940-2099.nc'
        ).teleconnections_corr_running
        ch = (t.sel(index='e', period='future') - t.sel(index='e', period='hist')).sel(iso=countries).values
        out[m] = dict(e_fut=efu, e_hist_amp=efu * (1 - amp), tc_fut=obs_tc + ch, tc_hist=obs_tc, alpha=float(d.alpha))
    return out


def dg_of(cm, cint, C):
    """change in growth (iso x time) for one coefficient vector (lags), their formula; lag 0 not NaN-guarded (as theirs)."""
    nl = len(cm)
    ef, eh = C['e_fut'], C['e_hist_amp']
    me_f = lambda l: cm[l] + cint[l] * C['tc_fut']
    me_h = lambda l: cm[l] + cint[l] * C['tc_hist']
    dg = me_f(0)[:, None] * ef[None, :] - me_h(0)[:, None] * eh[None, :]
    for l in range(1, nl):
        efs = np.r_[np.full(l, np.nan), ef[:-l]]
        ehs = np.r_[np.full(l, np.nan), eh[:-l]]
        d = me_f(l)[:, None] * efs[None, :] - me_h(l)[:, None] * ehs[None, :]
        dg = dg + np.where(np.isnan(d), 0.0, d)
    return dg


def losses(dg, gpc, pop, gdp, gr):
    """dg: (..., iso, time). Returns discounted global loss (trillions, sign: GDP change) per rate, shape (..., rates)."""
    cfg = gr + dg
    cf = np.full(dg.shape, np.nan)
    prev = np.broadcast_to(gpc[:, 0], dg.shape[:-1]).copy()
    for t in range(1, len(YD)):
        prev = prev + cfg[..., t] * prev
        cf[..., t] = prev
    chg = cf * pop - gdp  # GDP change, (..., iso, time)
    glob = np.nansum(chg, axis=-2)  # sum over iso (skipna, as xarray)
    return np.stack([np.nansum(glob * DF[r], axis=-1) / 1e12 for r in RATES], -1)


res = {'seen_before': 'published median 84.17 (SSP2-4.5, r=0.02, partial)'}
# ---------------- G2: scale consistency with our point estimate
pc = json.load(open(f'{RES}/plan12_BC.json'))['C_CM']
Lo = pc['Lo']
Lb = Bm.sum(1) + 1.18 * Bi.sum(1)
res['G2'] = {
    'mean_boot_L': float(Lb.mean()),
    'L_obs_ours': Lo,
    'ratio': float(Lb.mean() / Lo),
    'sd_boot_L': float(Lb.std(ddof=1)),
    'pass': bool(abs(Lb.mean() / Lo - 1) <= 0.10),
}
print('G2', res['G2'], flush=True)
# ---------------- confidence distributions for m
GRID = np.round(np.arange(-3, 6.0001, 0.05), 2)


def cd_sampler(p):
    H = np.where(GRID <= 1, p / 2, 1 - p / 2)
    H = np.maximum.accumulate(H)
    return lambda u: np.interp(u, H, GRID)


p_raw = np.array(pc['p_curve'])
GATE_ONLY = bool(os.environ.get('GATE_ONLY'))
p_stud = p_raw if GATE_ONLY else np.array(json.load(open(f'{OUT}/plan17_stud_pcurve.json'))['p_curve'])
samp = {'P2': cd_sampler(p_raw), 'P2s': cd_sampler(p_stud)}
tpub = -6.940922808553571
K_INFL = 1.948
NM = 2000
MG = np.round(np.arange(-3, 6.0001, 0.01), 2)
bbar_m, bbar_i = Bm.mean(0), Bi.mean(0)
for persist in ('partial', 'full'):
    Pm, Pi = persist_expand(Bm, persist), persist_expand(Bi, persist)
    pbm, pbi = persist_expand(bbar_m[None], persist)[0], persist_expand(bbar_i[None], persist)[0]
    for e in EXPS:
        if persist == 'full' and e != 'ssp245':
            continue
        if GATE_ONLY and (persist != 'partial' or e != 'ssp245'):
            continue
        gpc, pop, gdp, gr = ssp_series(e)
        CL = climate(e)
        mods = sorted(CL)
        print(persist, e, 'models', len(mods), flush=True)
        r_ = rng(200)
        U = r_.random((len(mods), NM))
        Z = r_.standard_normal((len(mods), NM))
        P0, P3, D = [], [], {'P1': [], 'P2': [], 'P2s': []}
        for j, m in enumerate(mods):
            C = CL[m]
            dgb = np.stack([dg_of(Pm[b], Pi[b], C) for b in range(NB)])  # boot x iso x time
            dg1 = dg_of(pbm, pbi, C)  # at beta-bar
            L0 = losses(dgb, gpc, pop, gdp, gr)
            P0.append(L0)
            if GATE_ONLY:
                P3.append(L0)
                [D[k].append(L0[:NM]) for k in D]
                continue
            P3.append(losses(dg1[None] + K_INFL * (dgb - dg1[None]), gpc, pop, gdp, gr))
            Lg = losses(MG[:, None, None] * dg1[None], gpc, pop, gdp, gr)  # grid of m x rates
            ms = {'P1': 1 + Z[j] / abs(tpub), 'P2': samp['P2'](U[j]), 'P2s': samp['P2s'](U[j])}
            for k, mv in ms.items():
                D[k].append(np.stack([np.interp(mv, MG, Lg[:, ri]) for ri in range(len(RATES))], -1))
        P0 = np.array(P0)
        P3 = np.array(P3)
        D = {k: np.array(v) for k, v in D.items()}  # model x draws x rates
        key = f'{e}_{persist}'
        out = {'models': mods, 'n_models': len(mods)}

        def summ(A):
            o = {}
            for ri, r in enumerate(RATES):
                x = A[:, :, ri]
                f = x.ravel()
                tot = f.var()
                within = x.var(1).mean()
                between = x.mean(1).var()
                o[str(r)] = {
                    'median': float(np.median(f)),
                    'q025': float(np.percentile(f, 2.5)),
                    'q975': float(np.percentile(f, 97.5)),
                    'q05': float(np.percentile(f, 5)),
                    'q95': float(np.percentile(f, 95)),
                    'P_net_loss': float(np.mean(f < 0)),
                    'width95': float(np.percentile(f, 97.5) - np.percentile(f, 2.5)),
                    'share_var_coef': float(within / tot),
                    'share_var_climate_model': float(between / tot),
                }
            return o

        for k, A in (('P0', P0), ('P1', D['P1']), ('P2', D['P2']), ('P2s', D['P2s']), ('P3', P3)):
            out[k] = summ(A)
        for r in map(str, RATES):
            out.setdefault('ratios', {})[r] = {
                'P2_over_P1': out['P2'][r]['width95'] / out['P1'][r]['width95'],
                'P2_over_P0': out['P2'][r]['width95'] / out['P0'][r]['width95'],
                'P2s_over_P1': out['P2s'][r]['width95'] / out['P1'][r]['width95'],
                'P3_over_P0': out['P3'][r]['width95'] / out['P0'][r]['width95'],
            }
        if e == 'ssp245':
            # G1 against their per-(sample, model) file (only meaningful for the persistence they used)
            fd = pd.read_csv(f'{CMR}SummaryData/full_damages_ssp245_2020-2099.csv', index_col=0)
            fd = fd[fd['discount rate'] == 0.02]
            ours = pd.DataFrame(
                [(m, int(boot[b]), P0[j, b, 1]) for j, m in enumerate(mods) for b in range(NB)],
                columns=['model', 'sample', 'ours'],
            )
            mg = fd.merge(ours, on=['model', 'sample'])
            out['G1'] = {
                'median_ours': out['P0']['0.02']['median'],
                'published': -84.17261846614062,
                'rel_diff': out['P0']['0.02']['median'] / -84.17261846614062 - 1,
                'n_matched': int(len(mg)),
                'n_theirs': int(len(fd)),
                'corr': float(np.corrcoef(mg.damages, mg.ours)[0, 1]) if len(mg) > 2 else None,
                'max_abs_diff': float(np.max(np.abs(mg.damages - mg.ours))) if len(mg) else None,
            }
            out['G1']['pass'] = bool(abs(out['G1']['rel_diff']) <= 0.02 and (out['G1']['corr'] or 0) >= 0.99)
            print('G1', persist, out['G1'], flush=True)
        res[key] = out
        if GATE_ONLY:
            json.dump(res, open(f'{OUT}/plan17_projection_gate.json', 'w'), indent=1, default=float)
            print('reproduction checks only', flush=True)
            sys.exit()
        print(key, {k: out[k]['0.02'] for k in ('P0', 'P1', 'P2', 'P2s', 'P3')}, out['ratios']['0.02'], flush=True)
        json.dump(res, open(f'{OUT}/plan17_projection.json', 'w'), indent=1, default=float)
json.dump(res, open(f'{OUT}/plan17_projection.json', 'w'), indent=1, default=float)
print('done', flush=True)
