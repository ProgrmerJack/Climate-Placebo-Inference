"""Main figures: Fig. 1 (the placebo idea, and false-positive rates of each study's own inference), Fig. 2 (which effects are distinguishable from
chance), Fig. 3 (global temperature: what the actual forced climate history contributes to the published response) and Fig. 4 (what follows for the
social cost of carbon, what a significant estimate reveals, when the record could settle it, and the smallest effects that can be detected).
Data: results/*.json and the simulated and observed global temperatures."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, numpy as np, pandas as pd, matplotlib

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
c14, b14, k14, y14 = J('plan14_cmbk.json'), J('plan14_bhm.json'), J('plan14_kr.json'), J('plan14_yh.json')
p13, bh, eb, bl, oos = (
    J('plan13.json'),
    J('plan12_bhm.json'),
    J('enso_study_bootstrap.json'),
    J('bk_1860_2019.json'),
    J('plan19_outofsample.json'),
)
sc, det, ex, rl = J('bk_panel_scc.json'), J('detectable_effects.json'), J('exaggeration.json'), J('record_length.json')
c15, bk15 = J('plan15_cmbk.json'), J('plan15_bhm_kr.json')
f = lambda d: (d['FPR'], d['CI'][0], d['CI'][1])
# ------------------------------------------------ Fig. 1
fig = plt.figure(figsize=(7.6, 7.9), dpi=200)
sx = fig.add_axes([0.02, 0.705, 0.96, 0.28])
sx.set_xlim(0, 100)
sx.set_ylim(0, 30)
sx.axis('off')
pan = (
    pd.read_csv(f'{RAW}/callahan_mankin/Panel/ENSO_Growth_Panel_1960-2019.csv', usecols=['year', 'e'])
    .groupby('year')
    .e.first()
    .values
)
z = np.load(PICTRL + '/enso_CESM2.npz')['E'][50:]
sims = [z[i : i + 60] for i in (0, 60, 120)]


def box(x, y, w, h, t, c, fs=7.4, bold=False):
    sx.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.1,rounding_size=0.9', fc='white', ec=c, lw=1.2))
    sx.text(
        x + w / 2,
        y + h / 2,
        t,
        ha='center',
        va='center',
        fontsize=fs,
        color=TXT,
        fontweight='bold' if bold else None,
        linespacing=1.35,
    )


def line(v, x, y, w, h, c):
    v = (v - v.min()) / (v.max() - v.min())
    sx.plot(x + w * np.arange(len(v)) / (len(v) - 1), y + h * v, color=c, lw=0.9, solid_joinstyle='round')


def arr(a, b, c=TXT2):
    sx.annotate('', b, a, arrowprops=dict(arrowstyle='-|>', color=c, lw=1.1, shrinkA=0, shrinkB=0))


sx.text(0, 28.8, 'a', fontweight='bold', fontsize=10, color=TXT, va='center')
sx.text(3, 28.8, 'Published analysis', fontsize=8, color=TXT, va='center', fontweight='bold')
line(pan, 3, 20.3, 22, 5.2, TXT)
sx.text(14, 18.6, 'observed climate', ha='center', fontsize=7.2, color=TXT2)
sx.text(3, 14.6, 'Placebo analysis', fontsize=8, color=S1, va='center', fontweight='bold')
for k, v in enumerate(sims):
    line(v, 3 + 0.9 * k, 8.6 - 3.2 * k, 22, 3.4, S1)
sx.text(
    15,
    -0.2,
    'hundreds of simulated climates that\ncannot have affected any real economy',
    ha='center',
    fontsize=7.2,
    color=TXT2,
    va='center',
    linespacing=1.3,
)
box(46, 12.6, 18, 8.6, "the study's own\nestimator and test", TXT2)
box(46, 0.6, 18, 6.6, 'real outcomes\n(growth, mortality)', TXT2)
arr((26.5, 23.0), (45.7, 18.6), TXT)
arr((28.5, 8.6), (45.7, 15.2), S1)
arr((55, 7.5), (55, 12.3))
box(80, 19.5, 19, 6.6, 'published result', TXT, bold=True)
box(80, 2.6, 19, 10.4, 'any "significant"\nresult is a\nfalse positive', S1, bold=True)
arr((64.4, 18.6), (79.7, 22.6), TXT)
arr((64.4, 15.2), (79.7, 8.6), S1)
ax = fig.add_axes([0.34, 0.115, 0.63, 0.545])
fig.text(0.02, 0.675, 'b', fontweight='bold', fontsize=10, color=TXT, va='center')
rows = [
    (
        'US hurricanes and mortality\n(172 months; Young & Hsiang)',
        (0.681, 0.588, 0.764),
        f(y14['FPR_iid_nullimposed']),
        (0.224, 0.152, 0.311),
    ),
    (
        'El Niño and growth\n(5-year cumulative; Callahan & Mankin)',
        f(eb['FPR']['country']),
        f(c14['CM']['nullimposed_FPR']['1']),
        (0.251, 0.212, 0.294),
    ),
    (
        'Cyclones and growth\n(lags 0–8; Krichene et al.)',
        (0.503, 0.421, 0.586),
        f(k14['FPR_meboot_nullimposed']),
        (0.086, 0.047, 0.143),
    ),
    (
        'Global temperature, 1960–2019\n(6-year response; Bilal & Känzig)',
        f(p13['BK']['FPR_check_h6']),
        f(c14['BK']['nullimposed_FPR']['1']),
        f(J('pi_remedies.json')['BK']['lag_augmented_EHW']),
    ),
    (
        'Global temperature, 1960–2019, country\npanel (6-year response; Bilal & Känzig)',
        f(sc['1960_2019']['FPR_by_h']['6']),
        f(sc['1960_2019']['FPR_effect_removed_h6']),
        None,
    ),
    (
        'Global temperature, 1860–2019\n(6-year response; Bilal & Känzig)',
        f(bl['FPR_by_h']['6']),
        f(bl['FPR_effect_removed']['1.0']),
        f(bl['remedies']['fixed_b_5_over_T']),
    ),
    (
        'Global temperature, 1860–2019, country\npanel (6-year response; Bilal & Känzig)',
        f(sc['1860_2019']['FPR_by_h']['6']),
        f(sc['1860_2019']['FPR_effect_removed_h6']),
        None,
    ),
    ('Local temperature and growth\n(squared term; Burke et al.)', f(bh['FPR']['S2b_temp2']), None, None),
    ('Local temperature and growth\n(5-year cumulative at 25 °C; Burke et al.)', f(bh['FPR']['S3_cum25']), None, None),
]
y = np.arange(len(rows))[::-1].astype(float)
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.text(0.056, y.max() + 0.62, 'nominal 5%', color=TXT2, fontsize=7.2)
for yy, (lab, *vals) in zip(y, rows):
    for dy, v, col, mk in zip((0.24, 0.0, -0.24), vals, (S1, S2, TXT2), 'ooo'):
        if v is None:
            continue
        ax.plot(v[1:], [yy + dy] * 2, color=col, lw=1.8, solid_capstyle='round')
        ax.plot(v[0], yy + dy, mk, ms=5.2 if mk == 'o' else 4.6, color=col, mec='white', mew=0.8)
    ax.text(vals[0][2] + 0.012, yy + 0.24, f'{vals[0][0]:.0%}', va='center', fontsize=7.4, color=TXT, fontweight='bold')
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], color=TXT, fontsize=7.4)
ax.set_xlim(0, 0.82)
ax.set_ylim(-0.6, y.max() + 0.95)
ax.xaxis.set_major_formatter(pct)
ax.grid(axis='x', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.set_xlabel('Placebo climates declared to have a significant effect (95% CI)', fontsize=8)
for col, mk, lab in (
    (S1, 'o', "study's own inference"),
    (S2, 'o', 'same, published effect removed from the outcomes'),
    (TXT2, 'o', 'best tested correction'),
):
    ax.plot([], [], mk, color=col, ms=5, label=lab)
ax.legend(
    loc='upper left',
    bbox_to_anchor=(-0.52, -0.115),
    frameon=False,
    fontsize=7,
    ncol=3,
    columnspacing=1.2,
    handletextpad=0.3,
)
fig.savefig(O + 'fig1_placebo_idea.png')
plt.close(fig)
# ------------------------------------------------ Fig. 2: (label, p, model-resampling range, power, adjusted p; None: secondary test)
CMr, BKr, BHr = c14['CM']['robust'], c14['BK']['robust'], b14['robust']
pw1 = lambda k: det[k]['power'][det[k]['multiples'].index(1.0)]
HOLM = J('plan17_dense.json')['holm']['registered_six']
tests = [
    ('Local temperature: same-year effect', bh['p_phys']['S2'], BHr['mboot_p_S2'], None, HOLM['BHM_S2']),
    ('El Niño: 5-year cumulative, 1965–2019', p13['CM']['p_stud_scaled'], CMr['mboot_p_stud'], pw1('CM'), HOLM['CM']),
    ('El Niño: years 1–5 only', c15['CM']['persistence_physics_region']['BB_p_stud'], None, None, None),
    ('El Niño: 5-year cumulative, 1905–1959', oos['CM']['p_stud'], None, None, None),
    ('Global temperature: 6 years, 1960–2019', p13['BK']['p_stud_h6'], BKr['mboot_p_stud'], pw1('BK60'), HOLM['BK']),
    (
        'the same, country panel',
        sc['1960_2019']['p']['6']['stud'],
        sc['1960_2019']['mboot_p_stud'],
        pw1('PANEL60'),
        None,
    ),
    ('Global temperature: 6 years, 1860–2019', bl['p']['6']['stud'], bl['robust']['mboot_p_stud'], pw1('BK160'), None),
    (
        'the same, country panel',
        sc['1860_2019']['p']['6']['stud'],
        sc['1860_2019']['mboot_p_stud'],
        pw1('PANEL160'),
        None,
    ),
    ('Global temperature: 6 years, 1900–1959', oos['BK']['primary_negative_growth']['p_stud'], None, None, None),
    ('Global temperature: 10 years, 1960–2019', p13['BK']['p_stud_h10'], None, None, None),
    ('Cyclones and growth: 8 years', p13['KR']['p_stud'], None, pw1('KR'), HOLM['KR']),
    ('Local temperature: years 1–5 only', bk15['BHM']['persistence_physics_region']['BB_p'], None, None, None),
    ('Local temperature: 5-year cumulative', bh['p_phys']['S1'], BHr['mboot_p_S1'], pw1('BHM'), 1.0),
    ('US hurricanes: 172 months', 0.547, None, y14['power_consistent']['1x']['power'], 1.0),
]
fig = plt.figure(figsize=(8.0, 5.2), dpi=200)
ax = fig.add_axes([0.335, 0.10, 0.42, 0.755])
tx = fig.add_axes([0.765, 0.10, 0.23, 0.755], sharey=ax)
tx.axis('off')
y = np.arange(len(tests))[::-1]
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
for yy, (lab, p, rng_, pw, adj) in zip(y, tests):
    col = S1 if (adj is not None and adj <= 0.05) else (S2 if p <= 0.05 else TXT2)
    if rng_:
        ax.plot([rng_[0], rng_[2]], [yy, yy], color=col, lw=2, solid_capstyle='round')
    ax.plot(
        p,
        yy,
        'o' if adj is not None else 'D',
        ms=7 if adj is not None else 6,
        color=col if adj is not None else 'white',
        mec=col,
        mew=1.6 if adj is None else 1,
    )
    tx.text(0.02, yy, f'{p:.3f}', va='center', fontsize=7.4, color=TXT)
    tx.text(
        0.33,
        yy,
        (
            (f'{adj:.3f}' if adj < 0.1 else f'{adj:.2f}')
            if adj is not None and adj < 1
            else ('1' if adj == 1.0 else '—')
        ),
        va='center',
        fontsize=7.2,
        color=TXT,
    )
    tx.text(0.76, yy, (f'{100 * pw + 1e-9:.0f}%' if pw is not None else '—'), va='center', fontsize=7.4, color=TXT)
tx.set_xlim(0, 1)
tx.text(0.02, y.max() + 0.75, 'p', fontsize=7.4, color=TXT2, va='bottom')
tx.text(0.33, y.max() + 0.75, 'adjusted\np', fontsize=7.2, color=TXT2, va='bottom')
tx.text(0.76, y.max() + 0.75, 'power', fontsize=7.2, color=TXT2, va='bottom')
ax.set_xscale('log')
ax.set_xlim(0.001, 1)
ax.set_xticks([0.001, 0.01, 0.05, 0.1, 1])
ax.set_xticklabels(['0.001', '0.01', '0.05', '0.1', '1'])
ax.minorticks_off()
ax.set_ylim(-0.6, y.max() + 0.6)
ax.set_yticks(y)
ax.set_yticklabels([t[0] for t in tests], color=TXT, fontsize=7.8)
ax.grid(axis='x', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.set_xlabel('p-value against simulated climates (log scale)', fontsize=8)
ax.legend(
    handles=[
        plt.Line2D([], [], marker='o', color=S1, lw=0, label='p < 0.05 after adjustment'),
        plt.Line2D([], [], marker='o', color=S2, lw=0, label='p < 0.05 before adjustment only'),
        plt.Line2D([], [], marker='o', color=TXT2, lw=0, label='p ≥ 0.05'),
        plt.Line2D([], [], marker='D', color='white', mec=TXT2, mew=1.4, lw=0, label='secondary test (not adjusted)'),
    ],
    loc='lower center',
    bbox_to_anchor=(0.2, 1.0),
    ncol=2,
    frameon=False,
    fontsize=7,
)
fig.savefig(O + 'fig2_evidence.png')
plt.close(fig)
# ------------------------------------------------ Fig. 4
fig, ((hx, px), (ax, bx)) = plt.subplots(2, 2, figsize=(9.4, 6.9), dpi=200, gridspec_kw={'width_ratios': [1.2, 1]})
a, b = sc['1960_2019'], sc['1860_2019']
pub_ = [399, 2015]
rows = [
    (
        '1960–2019',
        [
            pub_,
            a['calibrated_stud']['scc'],
            a['calibrated_stud_2_6']['scc'],
            sc['1960_2019_with_actual_forcing']['calibrated_stud']['scc'],
        ],
        a['scc_check']['published'],
    ),
    (
        '1860–2019',
        [
            b['scc_interval_study_method'],
            b['calibrated_stud']['scc'],
            b['calibrated_stud_2_6']['scc'],
            sc['1860_2019_with_actual_forcing']['calibrated_stud']['scc'],
        ],
        b['scc_check']['published'],
    ),
]
for y0_, (lab, iv, mid) in zip((1, 0), rows):
    for dy, (lo, hi), col in zip((0.3, 0.1, -0.1, -0.3), iv, (S1, S3, S2, S4)):
        ax.plot([lo, hi], [y0_ + dy] * 2, color=col, lw=5, solid_capstyle='butt')
        ax.plot(mid, y0_ + dy, 'o', ms=5, color='white', mec=col, mew=1.5, zorder=4)
        ax.text(hi + 60, y0_ + dy, f'{lo:,.0f} to {hi:,.0f}'.replace('-', '−'), va='center', fontsize=7, color=TXT2)
ax.axvline(185, color=TXT, lw=1.1, ls=(0, (3, 2)))
ax.text(440, 1.52, 'conventional estimate,\n\\$185 (5–95%: 44–413)', fontsize=7, color=TXT, va='center')
ax.axvline(0, color=GRID, lw=0.8, zorder=0)
ax.set_yticks([1, 0])
ax.set_yticklabels([r[0] for r in rows], color=TXT)
ax.set_ylim(-0.55, 1.68)
ax.set_xlim(-1500, 4900)
ax.set_xlabel('Social cost of carbon (US\\$ per tonne of CO₂)')
ax.grid(axis='x', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.xaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter('{x:,.0f}'))
for col, lab in (
    (S1, "study's 95% interval"),
    (S3, 'calibrated, year six'),
    (S2, 'calibrated, years two to six'),
    (S4, 'calibrated, year six, with actual forcing'),
):
    ax.plot([], [], color=col, lw=5, label=lab)
ax.axvspan(44, 413, color=GRID, zorder=0, lw=0)
ax.legend(loc='upper center', bbox_to_anchor=(0.45, -0.2), ncol=2, frameon=False, fontsize=7, handlelength=1.4)
ax.set_title('c  Global temperature: what calibration means for policy', loc='left', fontsize=8.5, color=TXT)
rw = [
    ('El Niño, 55 years', 'CM'),
    ('Global temperature, 160 years', 'BK160'),
    ('the same, country panel', 'PANEL160'),
    ('Global temperature, 60 years', 'BK60'),
    ('the same, country panel', 'PANEL60'),
    ('Cyclones, 35 years', 'KR'),
    ('Local temperature,\nfive lags, 51 years', 'BHM'),
]
yy = np.arange(len(rw))[::-1]
m8 = [det[k]['multiple_at_80'] for _, k in rw]
for y_, m, (_, k_) in zip(yy, m8, rw):
    c_ = S1 if m <= 1 else TXT2
    bx.plot([0, m], [y_, y_], color=c_, lw=1.6)
    bx.plot(m, y_, 'o', ms=7, color=c_, mec='white', mew=1)
    bx.text(
        m + 0.14,
        y_,
        f'{m:.1f}×' + (f" ({det[k_]['detectable_size']:.0f} log points)" if k_[:2] in ('BK', 'PA') else ''),
        va='center',
        fontsize=7.6,
        color=TXT,
        zorder=5,
        bbox=dict(fc='white', ec='none', pad=0.8),
    )
bx.axvline(1, color=TXT, lw=1.1, ls=(0, (3, 2)))
bx.text(1.07, -0.38, 'published size', fontsize=7, color=TXT, va='center')
bx.set_yticks(yy)
bx.set_yticklabels([r[0] for r in rw], color=TXT, fontsize=7.6)
bx.set_ylim(-0.6, len(rw) - 0.1)
bx.set_xlim(0, max(m8) * 1.3)
bx.plot([], [], 'o', color=S1, ms=6, label='power ≥ 80% at published size')
bx.plot([], [], 'o', color=TXT2, ms=6, label='power < 80%')
bx.legend(loc='upper right', bbox_to_anchor=(1.0, 0.99), frameon=False, fontsize=6.8, handletextpad=0.2)
bx.set_xlabel('Smallest effect detected in 80% of cases\n(multiple of the published effect)')
bx.grid(axis='x', color=GRID, lw=0.8)
bx.set_axisbelow(True)
bx.set_title('d  What the records can detect', loc='left', fontsize=8.5, color=TXT)
fu = {T: ex['S']['by_truth'][T]['full_conversion_year_6'] for T in ('185', '1207')}
nw = ex['S']['n_windows']
bn = np.arange(0, 6001, 300)
top = 0.115
for T, col, sh_, lab in (('1207', S1, 0, 'if \\$1,207 is true'), ('185', S2, 0, 'if \\$185 is true')):
    v = np.clip(fu[T]['estimates'], 0, 5999)
    hx.hist(
        v,
        bins=bn,
        weights=np.full(len(v), 1 / nw),
        color=col,
        alpha=0.55 if T == '1207' else 0.85,
        edgecolor='white',
        lw=0.5,
        label=f"{lab}: {fu[T]['share_of_climates']:.0%} of climates",
    )
for T, col, yy_ in (('1207', S1, 0.103), ('185', S2, 0.096)):
    hx.plot(fu[T]['median'], yy_, 'v', color=col, ms=6)
    hx.text(fu[T]['median'] + 130, yy_, f"median \\${fu[T]['median']:,.0f}", fontsize=7.2, color=col, va='center')
hx.axvline(185, color=TXT, lw=1.1, ls=(0, (3, 2)))
hx.axvline(1206.97, color=TXT, lw=1.1)
hx.text(1150, top * 0.985, 'published', fontsize=7, ha='right', va='top', color=TXT)
hx.set_ylim(0, top)
hx.set_xlim(-100, 6050)
hx.yaxis.set_major_formatter(pct)
hx.set_ylabel('Share of simulated climates')
hx.set_xlabel('Significant estimates of the social cost of carbon (US\\$ per tonne of CO₂)')
hx.xaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter('{x:,.0f}'))
hx.legend(loc='center right', bbox_to_anchor=(1.0, 0.62), frameon=False, fontsize=7.2, handlelength=1.1)
hx.set_title('a  What significant estimates look like under two true values', loc='left', fontsize=8.5, color=TXT)
for k, col, lab, off in (('S', S2, 'record from 1960', -1), ('L', S1, 'record from 1860', 1)):
    r = sorted((r for r in rl if r['sample'] == k and r['variant'] == 'base'), key=lambda r: r['last_year'])
    w = sorted((r for r in rl if r['sample'] == k and r['variant'] == 'warming'), key=lambda r: r['last_year'])
    x = [q_['last_year'] for q_ in r]
    px.fill_between(
        x,
        [min(q_['power_raw'], q_['power_stud']) for q_ in r],
        [max(q_['power_raw'], q_['power_stud']) for q_ in r],
        color=col,
        alpha=0.18,
        lw=0,
    )
    px.plot(x, [q_['power_stud'] for q_ in r], 'o-', color=col, ms=4.5, lw=1.6, label=lab)
    px.plot(
        [q_['last_year'] for q_ in w],
        [q_['power_stud'] for q_ in w],
        'D',
        color=col,
        mfc='white',
        ms=4.5,
        zorder=5,
        label='the same, with warming',
    )
px.axhline(0.8, color=TXT, lw=1.1, ls=(0, (3, 2)))
px.text(2017, 0.815, '80%: usual standard', fontsize=7, color=TXT)
px.set_ylim(0, 1)
px.set_xlim(2015, 2104)
px.set_xticks([2019, 2035, 2050, 2075, 2100])
px.yaxis.set_major_formatter(pct)
px.grid(axis='y', color=GRID, lw=0.8)
px.set_axisbelow(True)
px.set_xlabel('Last year of the record')
px.set_ylabel('Chance of telling them apart')
px.legend(loc='lower right', frameon=False, fontsize=7)
px.set_title('b  Telling \\$1,207 from \\$185', loc='left', fontsize=8.5, color=TXT)
fig.tight_layout(w_pad=2, h_pad=2)
fig.savefig(O + 'fig4_consequences.png')
plt.close(fig)
# ------------------------------------------------ Fig. 3
exec(
    open(f'{ROOT}/pipeline/05_robustness/global_temperature_identical_processing.py')
    .read()
    .split('res = {}\nact = {}')[0]
    .split('"""', 2)[2]
)  # windows, shock60, lpn, sh0, ly0, S
R = f'{RESULTS}/'
O = f'{FIG}/'
act = {}
for fn in sorted(glob.glob(f'{DERIVED}/cmip6_hist_ssp245/gmst_*.npz')):
    q = np.load(fn)
    if len(q['years']) == 63 and q['years'][0] == 1957:
        act[fn] = q['T'] - q['T'].mean()
F = np.mean(list(act.values()), 0)
yr = np.arange(1957, 2020)
ob = S.gtmp_bkly_aw.reindex(yr).values.astype(float)
ob = ob - ob.mean()
W_ = windows(63)
T0 = np.array([lpn(shock60(w), ly0)[0] for _, w in W_])
T1 = np.array([lpn(shock60(w + F), ly0)[0] for _, w in W_])
obs6 = lpn(sh0, ly0)[0]
fa = lpn(shock60(F), ly0)[0]
fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.0), dpi=200, gridspec_kw={'width_ratios': [1, 1.05, 1]})
ax = axs[0]
for v in act.values():
    ax.plot(yr, v, color=GRID, lw=0.5, zorder=1)
ax.plot(yr, ob, color=TXT, lw=1.3, label='observed', zorder=3)
ax.plot(yr, F, color=S4, lw=2, label=f'forced (mean of {len(act)} models)', zorder=4)
for y0_, nm, yl in ((1963, 'Agung', -0.86), (1982, 'El Chichón', -0.86), (1991, 'Pinatubo', -0.70)):
    ax.annotate(
        nm,
        (y0_ + 0.5, F[y0_ - 1957 + 1] - 0.03),
        (y0_ + (0.5 if nm != 'Pinatubo' else 5), yl),
        fontsize=6.2,
        color=TXT2,
        ha='center',
        arrowprops=dict(arrowstyle='-', color=TXT2, lw=0.6),
    )
ax.set_ylim(-0.9, 1.0)
ax.set_ylabel('Global temperature anomaly (°C)')
ax.legend(frameon=False, fontsize=7, loc='upper left')
ax.set_title('a  Temperature history', loc='left', fontsize=8.5, color=TXT)
ax = axs[1]
bins = np.linspace(-30, 25, 40)
ax.hist(T0, bins=bins, color=S1, alpha=0.55, label='natural variability only')
ax.hist(T1, bins=bins, color=S4, alpha=0.6, label='natural variability + actual forcing')
top = ax.get_ylim()[1] * 1.5
ax.set_ylim(0, top)
ax.axvline(obs6, color=TXT, lw=2)
ax.text(obs6 - 0.7, top * 0.60, 'published\n' + f'{obs6:.1f}'.replace('-', '−'), fontsize=7, ha='right', color=TXT)
ax.plot([T1.mean()] * 2, [0, top * 0.70], color='#a86f00', lw=1.4, ls=(0, (3, 2)))
ax.text(T1.mean() + 0.6, top * 0.71, f'mean {T1.mean():.1f}'.replace('-', '−'), fontsize=7, color='#a86f00')
ax.set_yticks([])
ax.spines['left'].set_visible(False)
ax.set_xlabel('6-year GDP response (log points per °C)')
ax.legend(
    frameon=True, facecolor='white', edgecolor='none', framealpha=1, fontsize=6.8, loc='upper left', borderpad=0.2
).set_zorder(6)
ax.set_title('b  Placebo climates, real world GDP', loc='left', fontsize=8.5, color=TXT)
ax = axs[2]
hs = range(11)
po = np.array([lpn(sh0, ly0, h) for h in hs])
pm = np.array([[lpn(shock60(w + F), ly0, h)[0] for _, w in W_] for h in hs])
fa_ = [lpn(shock60(F), ly0, h)[0] for h in hs]
ax.fill_between(hs, po[:, 0] - 1.96 * po[:, 1], po[:, 0] + 1.96 * po[:, 1], color=S1, alpha=0.15, lw=0)
ax.plot(hs, po[:, 0], color=S1, lw=2, label='published (95% CI)')
ax.plot(hs, fa_, color=S4, lw=2, ls=(0, (4, 2)), label='forced history alone')
ax.plot(hs, pm.mean(1), color='#a86f00', lw=1.4, ls=(0, (1, 1.5)), label='placebo mean with actual forcing')
ax.axhline(0, color=TXT2, lw=0.8)
ax.set_xlabel('Years after the temperature shock')
ax.set_ylabel('GDP response (log points per °C)')
ax.legend(frameon=False, fontsize=6.8, loc='lower left')
ax.set_ylim(-34, 8)
ax.set_title('c  Response by horizon', loc='left', fontsize=8.5, color=TXT)
ax.grid(axis='y', color=GRID, lw=0.8)
ax.set_axisbelow(True)
fig.tight_layout(w_pad=1.6)
fig.savefig(O + 'fig3_forced_history.png')
plt.close(fig)
print('ok', round(T1.mean(), 2), round(fa, 2))
