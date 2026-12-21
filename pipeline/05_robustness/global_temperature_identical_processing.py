"""Global temperature (Bilal & Kanzig): observed and placebo climates processed identically, with and without the actual climate forcing. Added after the
main results were known. Nothing is detrended (as in the study, and in the main analysis since this check; the first version detrended the placebo
windows only, which control_detrended_first reproduces; both_detrended treats both series that way). Placebos are control-run windows alone or plus the actual forced history F: the multi-model
mean global temperature of historical + SSP2-4.5 runs for 1957-2019 (data/derived/cmip6_hist_ssp245) or 1850-2021 (data/derived/bhm_country_tas_historical).
Because F is not random, the placebo mean need not be zero; p-values are given uncentred (|T|) and centred on the placebo mean (Borusyak & Hull 2023).
Parts: A 1960-2019 sample; B 1860-2019 sample; each with the response to F alone, F split into smooth and other parts, observed-series detrending,
the study's published alternative shocks, the size of the control-run test for forced climates, the same rejection rates with the published effect
removed from the outcome, and a split of the estimate into the part carried by the forced shock and the rest. Output results/bk_identical_processing.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, os, numpy as np, pandas as pd
from scipy import stats

# 1860-2019 model and helpers (ci, rate, pval, rng, ar1, detr, lpl, shockL, filt6, U, ...)
exec(
    open(f'{ROOT}/pipeline/05_robustness/global_temperature_1860_2019.py')
    .read()
    .split("# ---------------- check against the package")[0]
    .split('"""', 2)[2]
)
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)
_p14 = open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read()
exec('def lpn(shock, ly, h=6):' + _p14.split('def lpn(shock, ly, h=6):')[1].split('modsb = np.array')[0])
OUT = f'{RESULTS}'
passB = sorted(m for m, v in gate.items() if isinstance(v, dict) and v['pass'])
GC = {m: np.load(f'{PICTRL}/gmst_{m}.npy')[50:] for m in passB}
passL = {
    m for m, v in json.load(open(f'{RESULTS}/bk_1860_2019.json'))['gate'].items() if isinstance(v, dict) and v['pass']
}  # the longer sample's own criterion


def windows(L):
    return [
        (m, x[i : i + L] - x[i : i + L].mean())
        for m, x in GC.items()
        if L == 63 or m in passL
        for i in range(0, len(x) - L + 1, L)
    ]


poly = lambda x, d: np.polyval(np.polyfit(np.arange(len(x)) / len(x), x, d), np.arange(len(x)) / len(x))
shock60 = lambda x: (lambda s: s / s.std(ddof=1) * obs_sd)(fe2(np.asarray(x, float)))


def summary(rows, ob, null=None):
    m_ = np.array([r[0] for r in rows])
    R = np.array([r[1:] for r in rows], float)
    R = np.column_stack([R[:, 0], R[:, 0] / R[:, 1]])
    um = np.unique(m_)
    ix = {m: np.where(m_ == m)[0] for m in um}
    o = {
        'n': len(R),
        'models': len(um),
        'FPR': rate(np.abs(R[:, 1]) > 1.96),
        'mean': float(R[:, 0].mean()),
        'sd': float(R[:, 0].std(ddof=1)),
    }
    for j, k in enumerate(('raw', 'stud')):
        v = R[:, j]
        to_ = ob[0] if j == 0 else ob[0] / ob[1]
        o[f'p_{k}'] = pval(v, to_)
        o[f'p_{k}_centred'] = pval(v - v.mean(), to_ - v.mean())
        r = rng(330)
        ps = []
        for _ in range(2000):
            w = v[np.concatenate([ix[m] for m in r.choice(um, len(um))])]
            ps.append(pval(w - w.mean(), to_ - w.mean()))
        o[f'p_{k}_centred_model_resampling'] = [float(x) for x in np.percentile(ps, [2.5, 97.5])]
        if null is not None:
            o[f'share_rejected_by_control_null_{k}'] = float(np.mean([pval(null[:, j], x) <= 0.05 for x in v]))
    return o, R


def split(package, sF, Z, y, ok):
    """b = (M s)'y / (M s)'(M s), with M the residual maker of all other regressors Z; s = fitted part (regression of s on the forced shock) + rest."""
    k = np.cov(package, sF)[0, 1] / sF.var(ddof=1)
    f = k * (sF - sF.mean())
    M = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
    D = M(package[ok]) @ M(package[ok])
    return {
        'r_shocks': float(np.corrcoef(package, sF)[0, 1]),
        'forced_part': float(M(f[ok]) @ y / D),
        'rest': float(M((package - f)[ok]) @ y / D),
    }


def part(tag, L, shock, model, hs, F, xobs, package, alternatives, own, removed, regs):
    """shock: series -> rescaled shock; model(s, h) -> (estimate, s.e.); F: forced history; xobs: observed temperature; package: the study's shock;
    removed: model with the published effect removed from the outcome; regs: (other regressors, outcome, sample) of the six-year regression.
    """
    W_ = windows(L)
    ob = model(package, 6)
    o = {'observed_package_shock': [float(v) for v in ob], 'n_forcing_models': int(own[1])}
    s0 = shock(xobs)
    o['observed_own_filter'] = {
        'est_se': [float(v) for v in model(s0, 6)],
        'r_with_package': float(np.corrcoef(s0, package)[0, 1]),
    }
    o['observed_detrended_first'] = {
        f'order{d}': [float(v) for v in model(shock(xobs - poly(xobs, d)), 6)] for d in (1, 2, 3)
    }
    o['published_alternative_shocks'] = {k: [float(v) for v in model(s, 6)] for k, s in alternatives.items()}
    o['forced_history_alone'] = {str(h): [float(v) for v in model(shock(F), h)] for h in hs}
    o['corr_forced_shock_with_observed'] = float(np.corrcoef(shock(F), package)[0, 1])
    o['control_only'], N0 = summary([(m, *model(shock(w), 6)) for m, w in W_], ob)
    o['control_detrended_first'], _ = summary([(m, *model(shock(detr(w)), 6)) for m, w in W_], ob)
    s1 = shock(xobs - poly(xobs, 1))
    o['both_detrended'], _ = summary([(m, *model(shock(detr(w)), 6)) for m, w in W_], model(s1, 6))
    sm = poly(F, 3)
    for k, F_ in (
        ('control_plus_linear_trend_of_F', poly(F, 1)),
        ('control_plus_smooth_F', sm),
        ('control_plus_F', F),
        ('control_plus_0.5F', 0.5 * F),
        ('control_plus_1.5F', 1.5 * F),
    ):
        o[k], _ = summary([(m, *model(shock(w + F_), 6)) for m, w in W_], ob, N0)
    o['by_horizon_control_plus_F'] = {}
    for h in hs:
        a, _ = summary([(m, *model(shock(w + F), h)) for m, w in W_], model(package, h))
        o['by_horizon_control_plus_F'][str(h)] = {
            'observed': [float(v) for v in model(package, h)],
            **{k: a[k] for k in ('mean', 'FPR', 'p_raw_centred', 'p_stud_centred')},
        }
    for k, F_ in (('control_only', 0 * F), ('control_plus_F', F)):
        E_ = np.array([removed(shock(w + F_)) for _, w in W_])
        o[k]['effect_removed'] = {'mean': float(E_[:, 0].mean()), 'rejects': rate(np.abs(E_[:, 0] / E_[:, 1]) > 1.96)}
    o['split_of_estimate'] = split(np.asarray(package, float), shock(F), *regs)
    print(
        'split',
        o['split_of_estimate'],
        'effect removed',
        {k: o[k]['effect_removed'] for k in ('control_only', 'control_plus_F')},
        flush=True,
    )
    o['each_model_own_run'], _ = summary([(m, *model(shock(T), 6)) for m, T in own[0].items()], ob, N0)
    print(
        '=====',
        tag,
        'observed',
        ob,
        'forced alone h6',
        o['forced_history_alone']['6'],
        'detrended',
        {k: np.round(v, 2).tolist() for k, v in o['observed_detrended_first'].items()},
        'alt',
        {k: np.round(v, 2).tolist() for k, v in o['published_alternative_shocks'].items()},
        flush=True,
    )
    for k, v in o.items():
        if isinstance(v, dict) and 'p_raw_centred' in v:
            print(
                f"{k:34s} n {v['n']} FPR {v['FPR']['FPR']:.3f} {np.round(v['FPR']['CI'], 3)} mean {v['mean']:.2f} p {v['p_raw']:.3f}/{v['p_stud']:.3f} centred {v['p_raw_centred']:.3f}/{v['p_stud_centred']:.3f} size {v.get('share_rejected_by_control_null_raw')}/{v.get('share_rejected_by_control_null_stud')}",
                flush=True,
            )
    print(
        'by horizon',
        {
            h: (
                round(v['observed'][0], 1),
                round(v['mean'], 1),
                round(v['p_raw_centred'], 3),
                round(v['p_stud_centred'], 3),
            )
            for h, v in o['by_horizon_control_plus_F'].items()
        },
        flush=True,
    )
    return o


res = {}
act = {}
for fn in sorted(glob.glob(f'{DERIVED}/cmip6_hist_ssp245/gmst_*.npz')):
    z = np.load(fn)
    if len(z['years']) == 63 and z['years'][0] == 1957:
        act[os.path.basename(fn)[5:-4]] = z['T'] - z['T'].mean()
irf = pd.read_csv(f'{RAW}/bilal_kanzig/gshock_tsS.tab', sep='\t').blnrgdppc_world_pwt.values
irfL = pd.read_csv(f'{RAW}/bilal_kanzig/gshock_tsL.tab', sep='\t').blnrgdppc_world_bud.values
effect = lambda s, r: np.array([sum(r[min(t - k, 10)] * s[k] for k in range(t + 1)) for t in range(len(s))])
y60 = ly0 - effect(np.asarray(sh0, float), irf)
yL = lyL - effect(shL0, irfL)
_dy = np.r_[np.nan, np.diff(ly0)]
_Y = shift(ly0, -6) - shift(ly0, 1)
_Z = np.column_stack(
    [
        shift(np.asarray(sh0, float), 1),
        shift(np.asarray(sh0, float), 2),
        shift(_dy, 1),
        shift(_dy, 2),
        rec,
        shift(rec, 1),
        shift(rec, 2),
        np.arange(60.0),
        np.ones(60),
    ]
)
_ok = np.isfinite(_Y) & np.isfinite(_Z).all(1)
regs60 = (_Z[_ok], _Y[_ok], _ok)
_r = lpl(shL0, full=True)
regsL = (_r[2][:, 1:], _r[2] @ np.linalg.lstsq(_r[2], outcome(lyL, 6)[0][PRE[6][1]], rcond=None)[0] + _r[3], PRE[6][1])
alt = {k: S[k].reindex(YRS).values.astype(float) for k in ('gtmp_bkly_aw_dtfe1s', 'gtmp_bkly_aw_dthp1100s')}
res['1960_2019'] = part(
    '1960-2019',
    63,
    shock60,
    lambda s, h: lpn(s, ly0, h),
    range(0, 11, 2),
    np.mean(list(act.values()), 0),
    S.gtmp_bkly_aw.reindex(range(1957, 2020)).values.astype(float),
    sh0,
    alt,
    (act, len(act)),
    lambda s: lpn(s, y60),
    regs60,
)
# Newey-West lag 12 instead of 4 (false-positive rate only)
exec(
    ('def lpn12(shock, ly, h=6):' + _p14.split('def lpn(shock, ly, h=6):')[1].split('modsb = np.array')[0])
    .replace('range(1, 5)', 'range(1, 13)')
    .replace('j / 5', 'j / 13')
)
_r = np.array([lpn12(shock60(w), ly0) for _, w in windows(63)])
res['1960_2019']['control_only_newey_west_lag12'] = rate(np.abs(_r[:, 0] / _r[:, 1]) > 1.96)
print('lag 12', res['1960_2019']['control_only_newey_west_lag12'])
_a = np.array([[np.divide(*lpn(shock60(w), ly0, h)) for h in range(2, 9)] for _, w in windows(63)])
res['1960_2019']['control_only_significant_in_all_years_2_to_8'] = rate((np.abs(_a) > 1.96).all(1))
lng = {}
for fn in sorted(glob.glob(f'{DERIVED}/bhm_country_tas_historical/btas_*.npz')):
    z = np.load(fn)
    m = os.path.basename(fn)[5:-4].rsplit('_', 1)[0]
    if len(z['gyears']) == LW and z['gyears'][0] == F0 and m not in lng:
        lng[m] = z['G'] - z['G'].mean()
alt = {k: U[k].reindex(YL).values.astype(float) for k in ('gtmp_noaa_aw_dtfe1s', 'gtmp_noaa_aw_dthp1100s')}
res['1860_2019'] = part(
    '1860-2019',
    LW,
    shockL,
    lambda s, h: lpl(s, h=h),
    range(0, 11, 2),
    np.mean(list(lng.values()), 0),
    U.gtmp_noaa_aw.loc[F0:F1].values.astype(float),
    shL0,
    alt,
    (lng, len(lng)),
    lambda s: lpl(s, yL),
    regsL,
)
json.dump(res, open(f'{OUT}/bk_identical_processing.json', 'w'), indent=1, default=float)
print('done')
