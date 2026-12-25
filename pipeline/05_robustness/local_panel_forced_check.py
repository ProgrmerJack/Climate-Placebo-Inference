"""Local temperature panel (Burke, Hsiang & Miguel): forced-simulation check and identical processing, added after the main results were known.
(1) CMIP6 historical country temperatures used as pseudo-observed climates: every 51-year window starting 1850, 1855, ..., 1900, processed exactly as the
control-run windows and tested against the unchanged control-run null. Criterion as for the single-series designs: mean share p <= 0.05 at most 7.5% and
upper bound at most 15%. (2) In the main analysis placebo windows are linearly detrended, whereas the observed temperatures keep their warming trend.
Here the actual forced history is kept: control-run windows plus the
multi-model mean country temperature of 1960-2010, and each model's own 1960-2010 run. (3) Added last: the checks that the global-temperature study gets
elsewhere, for the effect in the year of the warmth. Country trends of another order (none, linear or cubic instead of quadratic), the two periods into which
the study itself divides its data (1961-1989 and 1990-2010), two equal halves, 1995-2010, and all years without the six country-years that Curtin & Burgess
(2026) leave out (Rwanda 1994, Armenia 1992, Georgia 1992, Oman 1968, Iraq 2004, Guinea-Bissau 1998); each with the simulated climates of (1) and with the
actual forced history added as in (2). Output results/bhm_forced_check.json.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE

src = (
    open(f'{ROOT}/pipeline/04_inference_audit/burke_hsiang_miguel_placebo.py').read().split("# ---------- observed")[0]
)
exec(src)  # wins, models, specs, stat, ...
exec(
    open(f'{ROOT}/pipeline/05_robustness/plan14_enso_globaltemp.py').read().split("res = {}")[0].split('"""', 2)[2]
)  # rate, pval, rng
OUT = f'{RESULTS}'
s0_, s5_ = specs[0], specs[5]
tt = np.arange(W)
V2 = np.vander(tt, 2)


def to_panel(S, resid_sd):
    """S: W x country anomalies; scaled so that the detrended s.d. equals the observed detrended s.d., then put on the observed mean."""
    full = np.full(len(D), np.nan)
    for c, k in col.items():
        if c not in stat:
            continue
        mu, sd = stat[c]
        a = S[:, k] / resid_sd[k] * sd + mu
        rows = (rowiso == c) & inwin
        full[rows] = a[rowyr[rows] - Y0]
    return full


resid = lambda S: S - V2 @ np.linalg.lstsq(V2, S, rcond=None)[0]


def stats_(w):
    b, V, X, e = s0_.fit(w)
    F2, p2 = s0_.Ftest(b, V, s0_.R_joint())
    tq = b[1] / np.sqrt(V[1, 1])
    b, V, X, e = s5_.fit(w)
    F1, p1 = s5_.Ftest(b, V, s5_.R_joint())
    est, se, t3, p3 = s5_.ttest(b, V, s5_.c_cum(25.0))
    return [F2, p2, tq, 2 * stats.t.sf(abs(tq), s0_.G - 1), F1, p1, est, t3, p3]


CN = ['F_contemp', 'pF_contemp', 't_sq', 'p_sq', 'F_lag5', 'pF_lag5', 'cum25', 't_cum25', 'p_cum25']
t_obs = D.UDel_temp_popweight.values
Ob = dict(zip(CN, stats_(t_obs)))
N0 = pd.DataFrame([stats_(w) for w in wins], columns=CN)
N0['model'] = models
res = {'observed': Ob, 'control_null_n': len(N0)}


def describe(T_, refs=True):
    o = {
        'n': len(T_),
        'models': int(T_.model.nunique()),
        'FPR': {
            k: rate(T_[p] < 0.05)
            for k, p in (
                ('contemp_joint_F', 'pF_contemp'),
                ('squared_term_t', 'p_sq'),
                ('five_lag_joint_F', 'pF_lag5'),
                ('cumulative_25C', 'p_cum25'),
            )
        },
    }
    if refs:
        o['p_observed'] = {k: pval(T_[k], Ob[k]) for k in ('F_contemp', 't_sq', 'F_lag5', 't_cum25')}
    return o


res['control_detrended (main analysis)'] = describe(N0)
H = {}
for fn in sorted(glob.glob(f'{DERIVED}/bhm_country_tas_historical/btas_*.npz')):
    z = np.load(fn)
    assert list(z['iso']) == ISOS
    m = os.path.basename(fn)[5:-4].rsplit('_', 1)[0]
    T = z['T'].astype(float)
    if z['years'][0] == 1850 and np.isfinite(T).all():
        H.setdefault(m, T)
print('historical models', len(H), flush=True)
rows = []
starts = list(range(1850, 1901, 5))
for m, T in H.items():
    for st_ in starts:
        S = resid(T[st_ - 1850 : st_ - 1850 + W])
        v = dict(zip(CN, stats_(to_panel(S, S.std(0, ddof=1)))))
        rows.append(
            {
                'model': m,
                'start': st_,
                **v,
                **{f'phys_{k}': pval(N0[k], v[k]) for k in ('F_contemp', 't_sq', 'F_lag5', 't_cum25')},
            }
        )
P_ = pd.DataFrame(rows)
chk = {}
for k in ('F_contemp', 't_sq', 'F_lag5', 't_cum25'):
    M_ = (P_.pivot(index='start', columns='model', values=f'phys_{k}') <= 0.05).values.astype(float)
    r = rng(350)
    bs = [
        M_[r.integers(0, M_.shape[0], M_.shape[0])][:, r.integers(0, M_.shape[1], M_.shape[1])].mean()
        for _ in range(4000)
    ]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    chk[k] = {
        'mean': float(M_.mean()),
        'joint_CI': [float(lo), float(hi)],
        'by_start': M_.mean(1).tolist(),
        'reading': (
            'consistent' if (M_.mean() <= 0.075 and hi <= 0.15) else ('inconsistent' if lo > 0.05 else 'inconclusive')
        ),
    }
res['forced_check'] = {'n_models': len(H), 'starts': starts, **chk, 'FPR_study': describe(P_, False)['FPR']}
print(
    'forced check',
    {k: (round(v['mean'], 3), np.round(v['joint_CI'], 3).tolist(), v['reading']) for k, v in chk.items()},
    flush=True,
)
# ---------- (2) the actual forced history, not detrended
i0 = 1960 - 1850
F = np.mean([T[i0 : i0 + W] - T[i0 : i0 + W].mean(0) for T in H.values()], 0)
rows, forced_panels = [], []
gate_ = [m for m in passm if os.path.exists(f'{DERIVED}/bhm_country_tas/btas_{m}.npz')]
for m in gate_:
    T = np.load(f'{DERIVED}/bhm_country_tas/btas_{m}.npz')['T'][50:].astype(float)
    if not np.isfinite(T).all():
        continue
    for i in range(0, T.shape[0] - W + 1, W):
        S = T[i : i + W] - T[i : i + W].mean(0) + F
        forced_panels.append(to_panel(S, resid(S).std(0, ddof=1)))
        rows.append([m, *stats_(forced_panels[-1])])
C_ = pd.DataFrame(rows, columns=['model'] + CN)
res['control_plus_actual_forcing'] = describe(C_)
own = pd.DataFrame(
    [
        [m, *stats_(to_panel(T[i0 : i0 + W] - T[i0 : i0 + W].mean(0), resid(T[i0 : i0 + W]).std(0, ddof=1)))]
        for m, T in H.items()
    ],
    columns=['model'] + CN,
)
res['each_model_own_run_1960_2010'] = describe(own)
for k in ('control_detrended (main analysis)', 'control_plus_actual_forcing', 'each_model_own_run_1960_2010'):
    print(
        k,
        res[k]['n'],
        {a: round(b['FPR'], 3) for a, b in res[k]['FPR'].items()},
        {a: round(b, 4) for a, b in res[k]['p_observed'].items()},
        flush=True,
    )
# ---------- (3) other trends, periods and influential country-years
d_ = D.iloc[s0_.idx]
iso_, yr_, y_ = d_.iso.values, d_.year.values, d_.growthWDI.values
rain = d_[['UDel_precip_popweight', 'UDel_precip_popweight_2']].values
SIX = {('RWA', 1994), ('ARM', 1992), ('GEO', 1992), ('OMN', 1968), ('IRQ', 2004), ('GNB', 1998)}
six = np.array([q in SIX for q in zip(iso_, yr_)])
assert six.sum() == 6
CLIMATES = {'control': np.array(wins), 'with_actual_forcing': np.array(forced_panels)}


def variant(keep, order):
    """effect in the same year, with country trends up to the given order, for the observations in keep: observed estimates and p-values"""
    # countries with too few years are fitted exactly by their own trend and carry no information
    n_ = pd.Series(iso_).map(pd.Series(iso_[keep]).value_counts()).fillna(0).values
    k = np.where(keep & (n_ > order + 1))[0]
    c = pd.get_dummies(iso_[k]).values.astype(float)
    u = (yr_[k] - yr_[k].mean()) / 10
    Z = [c, pd.get_dummies(yr_[k], drop_first=True).values.astype(float)] + [
        c * u[:, None] ** q for q in range(1, order + 1)
    ]
    Q, R = np.linalg.qr(np.column_stack(Z + [rain[k]]))
    Q = np.linalg.qr(np.column_stack(Z + [rain[k]])[:, np.abs(np.diag(R)) > 1e-8 * np.abs(np.diag(R)).max()])[0]
    left = lambda M: M - Q @ (Q.T @ M)
    y, gc = left(y_[k][:, None])[:, 0], pd.Categorical(iso_[k]).codes
    G, N = gc.max() + 1, len(k)
    fac = G / (G - 1) * (N - 1) / (N - Q.shape[1] - 2)

    def one(t):
        t = t[s0_.idx[k]]
        X = left(np.column_stack([t, t**2]))
        A = np.linalg.inv(X.T @ X)
        b = A @ (X.T @ y)
        sc = np.zeros((G, 2))
        np.add.at(sc, gc, X * (y - X @ b)[:, None])
        V = fac * A @ (sc.T @ sc) @ A
        c25 = np.array([1.0, 50.0])
        return [b @ np.linalg.solve(V, b) / 2, 100 * c25 @ b, c25 @ b / np.sqrt(c25 @ V @ c25)]

    ob = one(t_obs)
    o = {'n': N, 'countries': int(G), 'F': ob[0], 'effect_at_25C_per_cent': ob[1], 't_at_25C': ob[2]}
    for name, W_ in CLIMATES.items():
        P0 = np.array([one(t) for t in W_])
        o[f'p_{name}'] = {
            a: pval(P0[:, j], ob[j]) for j, a in enumerate(('joint', 'effect_at_25C_raw', 'effect_at_25C_stud'))
        }
    return o


ALL = np.ones(len(yr_), bool)
VARIANTS = {
    'as published (quadratic country trends)': (ALL, 2),
    'no country trends': (ALL, 0),
    'linear country trends': (ALL, 1),
    'cubic country trends': (ALL, 3),
    '1961-1989': (yr_ <= 1989, 2),
    '1990-2010': (yr_ >= 1990, 2),
    '1961-1985': (yr_ <= 1985, 2),
    '1986-2010': (yr_ >= 1986, 2),
    '1995-2010': (yr_ >= 1995, 2),
    'without six country-years': (~six, 2),
}
res['other_trends_and_periods'] = {}
for name, v in VARIANTS.items():
    q = res['other_trends_and_periods'][name] = variant(*v)
    print(
        name,
        q['n'],
        round(q['effect_at_25C_per_cent'], 2),
        {a: [round(x, 3) for x in q[f'p_{a}'].values()] for a in CLIMATES},
        flush=True,
    )
json.dump(res, open(f'{OUT}/bhm_forced_check.json', 'w'), indent=1, default=float)
print('done')
