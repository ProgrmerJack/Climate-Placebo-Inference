"""Extended Data Figs. 1, 2, 5 and 7 (static PNG, light mode, dpi 200). Same palette as fig2.py.
Data: results/*.json and the stored placebo climate series (enso_*.npz, gmst_*.npy).
Per-window climate diagnostics in ED Fig. 2 are descriptive (post hoc); they use the same window construction as callahan_mankin.py / bilal_kanzig.py.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, glob, os, numpy as np, pandas as pd, matplotlib
from scipy import stats

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

R = f'{RESULTS}/'
O = f'{FIG}/'
S1, S2, S3, S4, TXT, TXT2, GRID = '#257de0', '#f47230', '#00b894', '#f2a600', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update(
    {
        'font.size': 8.5,
        'axes.edgecolor': TXT2,
        'axes.labelcolor': TXT,
        'xtick.color': TXT2,
        'ytick.color': TXT2,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'font.family': 'DejaVu Sans',
    }
)
pct = matplotlib.ticker.PercentFormatter(1.0, decimals=0)
J = lambda f: json.load(open(R + f))
cm, bk, kr, yh = J('pi_cm.json'), J('pi_bk.json'), J('pi_kr.json'), J('pi_yh.json')
p13, bh, neg, fix, ph3 = (
    J('plan13.json'),
    J('plan12_bhm.json'),
    J('pi_negctl.json'),
    J('plan12_fix.json'),
    J('posthoc_v3.json'),
)
bym, fid = J('plan12_bhm_bymodel_posthoc.json'), J('plan12_bhm_fidelity_posthoc.json')


def cp(k, n, a=0.05):
    lo = stats.beta.ppf(a / 2, k, n - k + 1) if k > 0 else 0.0
    hi = stats.beta.ppf(1 - a / 2, k + 1, n - k) if k < n else 1.0
    return lo, hi


diag = {}

# ---------------- ED Fig 1: study selection
fig, ax = plt.subplots(figsize=(6.8, 4.6), dpi=200)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis('off')


def box(x, y, w, h, t, c=TXT2, fs=7.4):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.02,rounding_size=0.12', fc='white', ec=c, lw=1.1))
    ax.text(x + w / 2, y + h / 2, t, ha='center', va='center', fontsize=fs, color=TXT, wrap=True)


def arr(x0, y0, x1, y1):
    ax.annotate('', (x1, y1), (x0, y0), arrowprops=dict(arrowstyle='-|>', color=TXT2, lw=1))


box(
    2.2,
    8.8,
    5.6,
    1.0,
    '4,099 unique works (OpenAlex queries, citation mining;\n18 journals, 2010 to 10 Dec 2026)',
)
box(
    2.2,
    7.3,
    5.6,
    0.9,
    '~590 matching weather, outcome and persistence vocabulary\n(505 with abstracts, 82 by title only); ~70 abstracts assessed',
)
box(
    2.2,
    5.8,
    5.6,
    0.9,
    '12 papers meet the inclusion rule\n(abstract claims an effect ≥ 3 years; lag or local-projection design)',
)
box(0.2, 4.0, 3.6, 1.1, '5 with data not obtainable\nwithout login or terms')
box(4.6, 4.0, 5.2, 1.1, '7 with obtainable data')
box(
    4.6,
    2.0,
    2.5,
    1.5,
    'Not analysed (3):\nDell et al.: reproduction\ncriterion not met; Petrova et al.:\nnot attempted; Choi et al.:\nwind-model criterion not met',
    fs=6.6,
)
box(
    7.3,
    2.0,
    2.5,
    1.5,
    'Analysed (4):\nCallahan & Mankin;\nBilal & Känzig;\nKrichene et al.;\nYoung & Hsiang',
    c=S1,
    fs=6.8,
)
box(7.3, 0.1, 2.5, 1.3, '+ Burke, Hsiang & Miguel\n(added separately;\noutside the abstract rule)', c=S2, fs=6.8)
arr(5, 8.8, 5, 8.2)
arr(5, 7.3, 5, 6.7)
arr(4.2, 5.8, 2.0, 5.1)
arr(5.8, 5.8, 7.2, 5.1)
arr(6.4, 4.0, 5.85, 3.5)
arr(8.0, 4.0, 8.55, 3.5)
fig.tight_layout()
fig.savefig(O + 'ed1_selection.png')
plt.close(fig)

# ---------------- ED Fig 2: fidelity of placebo climates (descriptive)
panel = pd.read_csv(f'{RAW}/callahan_mankin/Panel/ENSO_Growth_Panel_1960-2019.csv')
E0 = panel.groupby('year').e.first().values
r1E_obs, skE_obs = np.corrcoef(E0[:-1], E0[1:])[0, 1], stats.skew(E0)
r1E, skE, ecE = [], [], []
C0 = panel.groupby('year').c.first().values
for m, g in cm['gate'].items():
    if not (isinstance(g, dict) and g['pass']):
        continue
    z = np.load(PICTRL + f'/enso_{m}.npz')
    E, C = z['E'][50:], z['C'][50:]
    for i in range(0, len(E) - 59, 60):
        t = np.arange(60)
        e = E[i : i + 60] - np.polyval(np.polyfit(t, E[i : i + 60], 1), t)
        c = C[i : i + 60] - np.polyval(np.polyfit(t, C[i : i + 60], 1), t)
        r1E.append(np.corrcoef(e[:-1], e[1:])[0, 1])
        skE.append(stats.skew(e))
        ecE.append(np.corrcoef(e, c)[0, 1])


def fe2(x):
    X = np.column_stack([x[1:-2], x[:-3], np.ones(len(x) - 3)])
    y = x[3:]
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


S = pd.read_stata(f'{RAW}/bilal_kanzig/micc_pwt_ts.dta').set_index('year')
S.index = S.index.astype(int)
sh0 = S.gtmp_bkly_aw_dtfe2s.reindex(np.arange(1960, 2020)).values
r1B_obs = pd.Series(sh0).autocorr(1)
r1B = []
for m, g in bk['gate'].items():
    if not (isinstance(g, dict) and g['pass']):
        continue
    x = np.load(PICTRL + f'/gmst_{m}.npy')[50:]
    t = np.arange(63)
    r1B += [pd.Series(fe2(gmst_window(x[i : i + 63]))).autocorr(1) for i in range(0, len(x) - 62, 63)]
r1E, skE, ecE, r1B = map(np.array, (r1E, skE, ecE, r1B))
diag.update(
    n_cm=len(r1E),
    n_bk=len(r1B),
    r1E_obs=r1E_obs,
    skE_obs=skE_obs,
    skE_pctile=float(np.mean(skE < skE_obs)),
    r1E_med=float(np.median(r1E)),
    ecE_med=float(np.median(ecE)),
    ecE_obs=float(np.corrcoef(E0, C0)[0, 1]),
    r1B_obs=r1B_obs,
    r1B_med=float(np.median(r1B)),
    r1B_pctile=float(np.mean(r1B < r1B_obs)),
)
fig, axs = plt.subplots(1, 4, figsize=(9.6, 2.6), dpi=200)
for ax, v, o, ttl, xl in (
    (axs[0], r1E, r1E_obs, 'a  El Niño index E', 'lag-1 autocorrelation'),
    (axs[1], skE, skE_obs, 'b  El Niño index E', 'skewness'),
    (axs[2], r1B, r1B_obs, 'c  Global-temperature shock', 'lag-1 autocorrelation'),
):
    ax.hist(v, bins=30, color=S1, edgecolor='white', lw=0.5)
    ax.axvline(o, color=TXT, lw=2)
    right = o < np.median(v)
    ax.text(
        0.03 if not right else 0.97,
        0.95,
        f'observed {o:.2f}\n{np.mean(v < o):.0%} of windows below',
        transform=ax.transAxes,
        ha='left' if not right else 'right',
        va='top',
        fontsize=6.6,
        color=TXT,
        bbox=dict(fc='white', ec='none', alpha=0.85, pad=1),
    )
    ax.set_ylim(0, ax.get_ylim()[1] * 1.62)
    ax.set_title(ttl + f' (n = {len(v)})', loc='left', fontsize=8, color=TXT)
    ax.set_xlabel(xl, fontsize=7.5)
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)
cs = np.array([v[0] for v in fid['models'].values()])
ax = axs[3]
ax.hist(cs, bins=15, color=S3, edgecolor='white', lw=0.5)
ax.set_ylim(0, ax.get_ylim()[1] * 1.62)
ax.axvline(fid['obs'][0], color=TXT, lw=2)
ax.text(
    0.03, 0.93, f'observed\n{fid["obs"][0]:.3f}', transform=ax.transAxes, ha='left', va='top', fontsize=6.8, color=TXT
)
ax.set_title(f'd  Country temperatures ({len(cs)} models)', loc='left', fontsize=8, color=TXT)
ax.set_xlabel('variance share of cross-country mean', fontsize=7.5)
ax.set_yticks([])
ax.spines['left'].set_visible(False)
fig.tight_layout()
fig.savefig(O + 'ed2_fidelity.png')
plt.close(fig)

# ---------------- ED Fig 3: size of the physics test (leave-model-out) and real-exposure checks
rows = [
    ('El Niño, raw', neg['CM']['negctl']['rate'], neg['CM']['negctl']['CI'], 450),
    ('El Niño, studentized', p13['CM']['negctl_stud']['FPR'], p13['CM']['negctl_stud']['CI'], 450),
    ('Global temperature, raw', neg['BK']['negctl']['rate'], neg['BK']['negctl']['CI'], 505),
    ('Global temperature, studentized', p13['BK']['negctl_stud_h6']['FPR'], p13['BK']['negctl_stud_h6']['CI'], 505),
    ('Local temperature, five lags', bh['negctl']['S1']['FPR'], bh['negctl']['S1']['CI'], 602),
    ('Local temperature, same year', bh['negctl']['S2']['FPR'], bh['negctl']['S2']['CI'], 602),
]
fig, axs = plt.subplots(1, 2, figsize=(9.2, 2.9), dpi=200, gridspec_kw={'width_ratios': [1.25, 1]})
ax = axs[0]
y = np.arange(len(rows))[::-1]
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
for yy, (lab, f, ci, n) in zip(y, rows):
    ax.plot(ci, [yy] * 2, color=S1, lw=2, solid_capstyle='round')
    ax.plot(f, yy, 'o', color=S1, ms=6, mec='white', mew=1)
    ax.text(ci[1] + 0.004, yy, f'{f:.1%}', va='center', fontsize=7, color=TXT)
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], color=TXT)
ax.set_xlim(0, 0.12)
ax.xaxis.set_major_formatter(pct)
ax.set_title('a  Leave-model-out size (each window tested against other models)', loc='left', fontsize=8, color=TXT)
ax.set_xlabel('Rejection rate at 5% (95% CI)')
ax.grid(axis='x', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax = axs[1]
re = [
    ('El Niño, HadISST 1871–1959\n(30 windows)', p13['CM']['real_exposure_negctl']),
    ('Global temp., Berkeley Earth\n1850–1949 (38 windows)', p13['BK']['real_exposure_negctl']),
    ('Global temp., NOAA 1850–1949\n(38 windows; post hoc)', ph3['BK_NOAA_negctl_posthoc']),
]
y = np.arange(len(re))[::-1]
for yy, (lab, d) in zip(y, re):
    ax.barh(yy + 0.18, d['share_p_raw_le05'], height=0.32, color=S1)
    ax.barh(yy - 0.18, d['share_p_stud_le05'], height=0.32, color=S3)
    ax.text(
        d['share_p_raw_le05'] + 0.003,
        yy + 0.18,
        f"{d['share_p_raw_le05']:.1%}  (mean p {d['mean_p_raw']:.2f})",
        va='center',
        fontsize=6.8,
        color=TXT2,
    )
    ax.text(
        d['share_p_stud_le05'] + 0.003,
        yy - 0.18,
        f"{d['share_p_stud_le05']:.1%}  (mean p {d['mean_p_stud']:.2f})",
        va='center',
        fontsize=6.8,
        color=TXT2,
    )
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in re], color=TXT, fontsize=7)
ax.set_xlim(0, 0.12)
ax.xaxis.set_major_formatter(pct)
from matplotlib.patches import Patch

ax.legend(
    handles=[Patch(color=S1, label='raw'), Patch(color=S3, label='studentized')],
    frameon=False,
    fontsize=7,
    loc='lower right',
)
ax.set_title('b  Observed pre-outcome climates', loc='left', fontsize=8, color=TXT)
ax.set_xlabel('Share of windows with simulation-based p ≤ 0.05')
fig.tight_layout()
fig.savefig(O + 'ed3_size.png')
plt.close(fig)

# ---------------- ED Fig 4: study inference on simulated vs observed pre-outcome climates
nB = p13['BK']['real_exposure_negctl']['n_windows']
nC = p13['CM']['real_exposure_negctl']['n_windows']
kC = round(p13['CM']['real_exposure_negctl']['FPR_cr1'] * nC)
kB = round(p13['BK']['real_exposure_negctl']['FPR_nw'] * nB)
kN = round(ph3['BK_NOAA_negctl_posthoc']['FPR_nw'] * nB)
rows = [
    (
        'El Niño and growth',
        [
            ('simulated (450 windows)', p13['CM']['FPR_check_L']['FPR'], p13['CM']['FPR_check_L']['CI'], S1),
            ('observed 1871–1959 (30)', kC / nC, cp(kC, nC), S2),
        ],
    ),
    (
        'Global temperature shocks (h = 6)',
        [
            ('simulated (505 windows)', p13['BK']['FPR_check_h6']['FPR'], p13['BK']['FPR_check_h6']['CI'], S1),
            (
                'simulated, observed-like r1 (159)',
                p13['BK']['obslike']['FPR_h6']['FPR'],
                p13['BK']['obslike']['FPR_h6']['CI'],
                S3,
            ),
            ('Berkeley Earth 1850–1949 (38)', kB / nB, cp(kB, nB), S2),
            ('NOAA 1850–1949 (38; post hoc)', kN / nB, cp(kN, nB), S4),
        ],
    ),
]
fig, axs = plt.subplots(1, 2, figsize=(9.2, 2.7), dpi=200, gridspec_kw={'width_ratios': [1, 1.4]})
for ax, (ttl, rr), xm in zip(axs, rows, (0.85, 0.45)):
    y = np.arange(len(rr))[::-1]
    ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
    for yy, (lab, f, ci, c) in zip(y, rr):
        ax.plot(ci, [yy] * 2, color=c, lw=2, solid_capstyle='round')
        ax.plot(f, yy, 'o', color=c, ms=6, mec='white', mew=1)
        ax.text(ci[1] + 0.01, yy, f'{f:.0%}', va='center', fontsize=7, color=TXT)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rr], color=TXT, fontsize=7.2)
    ax.set_xlim(0, xm)
    ax.xaxis.set_major_formatter(pct)
    ax.set_title(ttl, loc='left', fontsize=8, color=TXT)
    ax.set_xlabel("Rejection rate of the study's inference (95% CI)", fontsize=7.5)
    ax.grid(axis='x', color=GRID, lw=0.8)
    ax.set_axisbelow(True)
fig.text(
    0.01,
    0.01,
    'Observed windows overlap heavily (about one to two independent windows per design); their binomial intervals are nominal and too narrow.',
    fontsize=6.6,
    color=TXT2,
)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(O + 'ed4_realexposure.png')
plt.close(fig)

# ---------------- ED Fig 5: global-temperature design, sensitivity of the physics test
var = [
    (
        'All windows, scaled (primary)',
        bk['p_phys'] if 'p_phys' in bk else None,
        p13['BK']['p_raw_h6'],
        p13['BK']['p_stud_h6'],
    ),
    (
        f"Observed-like shock autocorrelation (n = {p13['BK']['obslike']['n']})",
        None,
        p13['BK']['obslike']['p_raw_h6'],
        p13['BK']['obslike']['p_stud_h6'],
    ),
    ('Volcanic-eruption indicators', None, p13['BK']['volcanic']['p_raw_h6'], p13['BK']['volcanic']['p_stud_h6']),
    ('Horizon 10 years', None, p13['BK']['p_raw_h10'], p13['BK']['p_stud_h10']),
]
fig, ax = plt.subplots(figsize=(6.8, 2.6), dpi=200)
y = np.arange(len(var))[::-1]
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.text(0.052, y.max() + 0.45, 'p = 0.05', fontsize=7, color=TXT2)
for yy, (lab, _, pr, ps) in zip(y, var):
    ax.plot(pr, yy + 0.12, 'o', color=S1, ms=7, mec='white', mew=1)
    ax.plot(ps, yy - 0.12, 'o', color=S3, ms=7, mec='white', mew=1)
    ax.text(1.02, yy, f'{pr:.3f} / {ps:.3f}', va='center', fontsize=7, color=TXT2, transform=ax.get_yaxis_transform())
ax.set_xscale('log')
ax.set_xlim(0.02, 1.0)
ax.set_xticks([0.02, 0.05, 0.1, 0.2, 0.5, 1])
ax.set_xticklabels(['0.02', '0.05', '0.1', '0.2', '0.5', '1'])
ax.set_yticks(y)
ax.set_yticklabels([v[0] for v in var], color=TXT)
ax.plot([], [], 'o', color=S1, label='raw')
ax.plot([], [], 'o', color=S3, label='studentized')
ax.legend(frameon=False, fontsize=7, loc='upper right', bbox_to_anchor=(1.0, 1.18), ncol=2)
ax.set_xlabel('Simulation-based p (log scale)')
ax.text(1.02, 1.02, 'raw / stud.', transform=ax.transAxes, fontsize=6.8, color=TXT2)
ax.grid(axis='x', color=GRID, lw=0.8)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(O + 'ed5_bk_sensitivity.png')
plt.close(fig)

# ---------------- ED Fig 6: power of the physics-based test (all designs)
m = [0, 1, 2, 4, 8]
ser = [
    (m, [neg['CM']['power_by_multiple'][f'{x}x'] for x in m], S1, 'El Niño (5-year cumulative)'),
    (m, [neg['BK']['power_by_multiple'][f'{x}x'] for x in m], S2, 'Global temperature shocks (6 years)'),
    ([1, 2, 4], [bh['power_S1'][f'{x}x'] for x in (1, 2, 4)], S3, 'Local temperature (five lags)'),
    ([1, 2, 4, 8, 16], [0.0776, 0.0603, 0.0948, 0.0690, 0.0603], S4, 'US hurricanes (172 months)'),
]
fig, ax = plt.subplots(figsize=(6.0, 3.2), dpi=200)
ax.axhline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
for xs, ys, c, lab in ser:
    ax.plot(xs, ys, color=c, lw=2, marker='o', ms=6, mec='white', mew=1.5, label=lab)
ax.plot(
    [1, 2],
    [0.238, 0.861],
    color=TXT2,
    lw=1.5,
    ls=(0, (2, 2)),
    marker='s',
    ms=5,
    mec='white',
    label='Cyclones and growth (lags 0–8)',
)
ax.errorbar([1], [0.47], yerr=[[0.47 - 0.41], [0.54 - 0.47]], fmt='none', ecolor=S2, elinewidth=1.2, capsize=3)
ax.set_xscale('symlog', linthresh=1)
ax.set_xticks([0, 1, 2, 4, 8, 16])
ax.set_xticklabels(['0', '1', '2', '4', '8', '16'])
ax.set_xlim(-0.1, 20)
ax.set_ylim(0, 1.08)
ax.legend(loc='upper left', frameon=False, fontsize=7)
ax.grid(axis='y', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.yaxis.set_major_formatter(pct)
ax.set_xlabel('Planted effect (multiple of the published estimate)')
ax.set_ylabel('Rejection rate, simulation-based test')
fig.tight_layout()
fig.savefig(O + 'ed6_power.png')
plt.close(fig)

# ---------------- ED Fig 7: local panel, false-positive rate by model
bm, nm = bym['by_model'], bym['n_by_model']
ms_ = sorted(bm, key=lambda k: bm[k])
fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.0), dpi=200, gridspec_kw={'width_ratios': [1.5, 1]})
ax = axs[0]
x = np.arange(len(ms_))
ax.bar(x, [bm[k] for k in ms_], color=S1, width=0.8)
ax.axhline(bym['pooled'], color=S2, lw=1.5)
ax.axhline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.text(1, bym['pooled'] + 0.02, f"pooled {bym['pooled']:.1%}", color=S2, fontsize=7)
ax.set_xticks([])
ax.yaxis.set_major_formatter(pct)
ax.set_xlabel(f'{len(ms_)} models, sorted')
ax.set_ylabel('False-alarm rate (same-year test)')
ax.set_title('a  By model', loc='left', fontsize=8, color=TXT)
ax = axs[1]
nn = np.array([nm[k] for k in ms_])
ff = np.array([bm[k] for k in ms_])
ax.scatter(nn, ff, s=16, color=S1, edgecolor='white', lw=0.5)
ax.axhline(bym['pooled'], color=S2, lw=1.5)
nx = np.arange(3, nn.max() + 1)
p0 = bym['pooled']
ax.plot(nx, [stats.binom.ppf(0.975, n, p0) / n for n in nx], color=TXT2, lw=1, ls=(0, (2, 2)))
ax.plot(nx, [stats.binom.ppf(0.025, n, p0) / n for n in nx], color=TXT2, lw=1, ls=(0, (2, 2)))
ax.set_xlabel('Windows per model')
ax.yaxis.set_major_formatter(pct)
ax.set_title('b  Rate against windows per model (95% binomial band)', loc='left', fontsize=8, color=TXT)
diag['bhm_models_outside_band'] = int(
    sum((f > stats.binom.ppf(0.975, n, p0) / n) or (f < stats.binom.ppf(0.025, n, p0) / n) for n, f in zip(nn, ff))
)
fig.tight_layout()
fig.savefig(O + 'ed7_bhm_bymodel.png')
plt.close(fig)
json.dump(
    {k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in diag.items()},
    open(O + 'ed_diagnostics_posthoc.json', 'w'),
    indent=1,
)
print(json.dumps({k: (round(float(v), 3) if not isinstance(v, int) else v) for k, v in diag.items()}))
