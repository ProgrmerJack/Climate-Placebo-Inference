"""Main figures: Fig. 1 (the placebo idea, and false-alarm rates of each study's own inference), Fig. 2 (how far the evidence moves the social cost of carbon,
and calibrated ranges), Fig. 3 (what the evidence rests on: the years of the world wars, also in other data, and any five years in all five studies) and Fig. 4
(which tests could tell a high value from a conventional one, with today's records and with longer ones). Extended Data Fig. 5: which effects stand out from
chance. Supplementary Fig. 4: the smallest effects that can be detected; Supplementary Fig. 5: the global-temperature estimates without every possible block of
years; Supplementary Fig. 6: what the historical forcing contributes to the published response to global temperature; Supplementary Fig. 8: sizes of significant
estimates in dollars.
Data: results/*.json and the simulated and observed global temperatures."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import glob, json, numpy as np, pandas as pd, matplotlib
from scipy import stats
from bk_panel import USD2020  # dollars of 2024 per dollar of 2020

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
dt, iy = J('distinguishing_tests.json'), J('influential_years.json')
c15, bk15 = J('plan15_cmbk.json'), J('plan15_bhm_kr.json')
f = lambda d: (d['FPR'], d['CI'][0], d['CI'][1])
rm, yhL = J('pi_remedies.json'), J('pi_yh.json')['mapped']['L']
meb = pd.read_csv(
    R + 'kr_meboot_placebo.csv'
).rej_meboot  # the cyclone study's own bootstrap, one row per placebo climate


def cp(k, n):
    """share k/n with its 95% Clopper-Pearson interval"""
    return (
        k / n,
        stats.beta.ppf(0.025, k, n - k + 1) if k else 0.0,
        stats.beta.ppf(0.975, k + 1, n - k) if k < n else 1.0,
    )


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
box(80, 2.6, 19, 10.4, 'any "significant"\nresult is a\nfalse alarm', S1, bold=True)
arr((64.4, 18.6), (79.7, 22.6), TXT)
arr((64.4, 15.2), (79.7, 8.6), S1)
ax = fig.add_axes([0.34, 0.115, 0.63, 0.545])
fig.text(0.02, 0.675, 'b', fontweight='bold', fontsize=10, color=TXT, va='center')
fig.text(
    0.05,
    0.675,
    'How often each test finds an effect of a climate that never happened',
    fontsize=8,
    color=TXT,
    va='center',
    fontweight='bold',
)
rows = [
    (
        'US hurricanes and mortality\n(172 months; Young & Hsiang)',
        f(y14['FPR_iid_yobs']),
        f(y14['FPR_iid_nullimposed']),
        (yhL['FPR_wcr'], *yhL['FPR_wcr_CI']),
    ),
    (
        'El Niño and growth\n(five years; Callahan & Mankin)',
        f(eb['FPR']['country']),
        f(c14['CM']['nullimposed_FPR']['1']),
        f(rm['CM']['dk_3']),
    ),
    (
        'Cyclones and growth\n(eight years; Krichene et al.)',
        cp(meb.sum(), len(meb)),
        f(k14['FPR_meboot_nullimposed']),
        f(k14['FPR_cr1_yobs']),
    ),
    (
        'Global temperature and world output,\n1960–2019 (six years; Bilal & Känzig)',
        f(p13['BK']['FPR_check_h6']),
        f(c14['BK']['nullimposed_FPR']['1']),
        f(rm['BK']['lag_augmented_EHW']),
    ),
    (
        'Global temperature and country panel,\n1960–2019 (six years; Bilal & Känzig)',
        f(sc['1960_2019']['FPR_by_h']['6']),
        f(sc['1960_2019']['FPR_effect_removed_h6']),
        None,
    ),
    (
        'Global temperature and world output,\n1860–2019 (six years; Bilal & Känzig)',
        f(bl['FPR_by_h']['6']),
        f(bl['FPR_effect_removed']['1.0']),
        f(bl['remedies']['fixed_b_5_over_T']),
    ),
    (
        'Global temperature and country panel,\n1860–2019 (six years; Bilal & Känzig)',
        f(sc['1860_2019']['FPR_by_h']['6']),
        f(sc['1860_2019']['FPR_effect_removed_h6']),
        None,
    ),
    ('Local temperature and growth\n(same year; Burke et al.)', f(bh['FPR']['S2b_temp2']), None, None),
    ('Local temperature and growth\n(five years, at 25 °C; Burke et al.)', f(bh['FPR']['S3_cum25']), None, None),
]
y = np.arange(len(rows))[::-1].astype(float)
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.text(0.056, y.max() + 0.62, 'expected: 5%', color=TXT2, fontsize=7.2)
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
ax.set_xlabel('Simulated climates declared to have a significant effect (95% CI)', fontsize=8)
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
# ------------------------------------------------ Extended Data Fig. 5: (label, p, model-resampling range, power, p adjusted for six tests; None: secondary test, p adjusted for the two statistics)
CMr, BKr, BHr = c14['CM']['robust'], c14['BK']['robust'], b14['robust']
pw1 = lambda k: det[k]['power'][det[k]['multiples'].index(1.0)]
HOLM = J('plan17_dense.json')['holm']['registered_six']
tests = [
    ('Local temperature: same-year effect', bh['p_phys']['S2'], BHr['mboot_p_S2'], None, HOLM['BHM_S2'], None),
    (
        'El Niño: 5-year cumulative, 1965–2019',
        p13['CM']['p_stud_scaled'],
        CMr['mboot_p_stud'],
        pw1('CM'),
        HOLM['CM'],
        c14['CM']['WY']['p_adj'],
    ),
    ('El Niño: years 1–5 only', c15['CM']['persistence_physics_region']['BB_p_stud'], None, None, None, None),
    ('El Niño: 5-year cumulative, 1905–1959', oos['CM']['p_stud'], None, None, None, None),
    (
        'Global temperature: 6 years, 1960–2019',
        p13['BK']['p_stud_h6'],
        BKr['mboot_p_stud'],
        pw1('BK60'),
        HOLM['BK'],
        c14['BK']['WY']['p_adj'],
    ),
    (
        'the same, country panel',
        sc['1960_2019']['p']['6']['stud'],
        sc['1960_2019']['mboot_p_stud'],
        pw1('PANEL60'),
        None,
        sc['1960_2019']['WY'],
    ),
    (
        'Global temperature: 6 years, 1860–2019',
        bl['p']['6']['stud'],
        bl['robust']['mboot_p_stud'],
        pw1('BK160'),
        None,
        bl['WY']['p_adj'],
    ),
    (
        'the same, country panel',
        sc['1860_2019']['p']['6']['stud'],
        sc['1860_2019']['mboot_p_stud'],
        pw1('PANEL160'),
        None,
        sc['1860_2019']['WY'],
    ),
    ('Global temperature: 6 years, 1900–1959', oos['BK']['primary_negative_growth']['p_stud'], None, None, None, None),
    ('Global temperature: 10 years, 1960–2019', p13['BK']['p_stud_h10'], None, None, None, None),
    ('Cyclones and growth: 8 years', p13['KR']['p_stud'], None, pw1('KR'), HOLM['KR'], k14['WY']['p_adj']),
    ('Local temperature: years 1–5 only', bk15['BHM']['persistence_physics_region']['BB_p'], None, None, None, None),
    ('Local temperature: 5-year cumulative', bh['p_phys']['S1'], BHr['mboot_p_S1'], pw1('BHM'), HOLM['BHM_S1'], None),
    ('US hurricanes: 172 months', yhL['p_phys'], None, y14['power_consistent']['1x']['power'], HOLM['YH'], None),
]
fig = plt.figure(figsize=(8.0, 5.2), dpi=200)
ax = fig.add_axes([0.325, 0.10, 0.385, 0.755])
tx = fig.add_axes([0.72, 0.10, 0.275, 0.755], sharey=ax)
tx.axis('off')
y = np.arange(len(tests))[::-1]
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
for yy, (lab, p, rng_, pw, adj, two_) in zip(y, tests):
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
    num = lambda v: '—' if v is None else '1' if v == 1 else f'{v:.3f}' if v < 0.1 else f'{v:.2f}'
    tx.text(0.27, yy, num(two_), va='center', fontsize=7.4, color=TXT)
    tx.text(0.55, yy, num(adj), va='center', fontsize=7.4, color=TXT)
    tx.text(0.82, yy, (f'{100 * pw + 1e-9:.0f}%' if pw is not None else '—'), va='center', fontsize=7.4, color=TXT)
tx.set_xlim(0, 1)
tx.text(0.02, y.max() + 0.75, 'p', fontsize=7.4, color=TXT2, va='bottom')
tx.text(0.27, y.max() + 0.75, 'this\nstudy', fontsize=7, color=TXT2, va='bottom')
tx.text(0.55, y.max() + 0.75, 'six\ntests', fontsize=7, color=TXT2, va='bottom')
tx.text(0.27, y.max() + 1.95, 'adjusted p', fontsize=7, color=TXT2, va='bottom')
tx.text(0.82, y.max() + 0.75, 'power', fontsize=7, color=TXT2, va='bottom')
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
        plt.Line2D([], [], marker='o', color=S1, lw=0, label='p < 0.05 after adjustment for six tests'),
        plt.Line2D([], [], marker='o', color=S2, lw=0, label='p < 0.05 without it'),
        plt.Line2D([], [], marker='o', color=TXT2, lw=0, label='p ≥ 0.05'),
        plt.Line2D([], [], marker='D', color='white', mec=TXT2, mew=1.4, lw=0, label='other test (not among the six)'),
    ],
    loc='lower center',
    bbox_to_anchor=(0.2, 1.0),
    ncol=2,
    frameon=False,
    fontsize=7,
)
fig.savefig(O + 'fig4_evidence.png')
plt.close(fig)
# ------------------------------------------------ Fig. 2: how far the evidence moves the cost of carbon
# colours: black, as published; blue, weighed against simulated climates (pale: every simulated climate shares the historical forcing); orange, without the war years
od, lo5, up = J('world_wars_other_data.json'), J('leave_out_years.json'), J('cost_of_carbon_update.json')
A26 = ('years_2_to_6_raw', 'years_2_to_6_stud')
PB, PO = '#a5caf4', '#fbc3a5'
title = lambda a, x, t: (
    fig.text(a.get_position().x0 + x, a.get_position().y1 + 0.022, t[0], fontsize=10, fontweight='bold', color=TXT),
    fig.text(a.get_position().x0 + x + 0.022, a.get_position().y1 + 0.022, t[2:], fontsize=8.5, color=TXT),
)
fig = plt.figure(figsize=(9.6, 7.6), dpi=200)
sx, ax = fig.add_axes([0.065, 0.625, 0.40, 0.315]), fig.add_axes([0.635, 0.625, 0.35, 0.315])
cc, cs = fig.add_axes([0.245, 0.08, 0.215, 0.36]), fig.add_axes([0.615, 0.08, 0.215, 0.36])
# a: what the study's analysis finds in simulated climates if the conventional value is true
es, pub_scc = ex['S']['by_truth']['185'], ex['S']['published']['scc']
v_, sg_ = np.array(es['estimates_year_6']['scc']), np.array(es['estimates_year_6']['significant'], bool)
bins = np.arange(-1500, 2501, 125)
kinds = (
    (~sg_, '#d2d2d2', 'not significant'),
    (sg_ & (v_ < 0), PB, 'significant gain'),
    (sg_ & (v_ > 0), S1, 'significant damage'),
)
h_, *_ = sx.hist(
    [np.clip(v_[k], bins[0], bins[-1] - 1) for k, _, _ in kinds],
    bins=bins,
    weights=[np.full(k.sum(), 1 / len(v_)) for k, _, _ in kinds],
    stacked=True,
    color=[c for _, c, _ in kinds],
    edgecolor='white',
    lw=0.5,
    label=[f'{t} ({100 * k.mean():.0f}%)' for k, _, t in kinds],
)
top, m_ = h_[-1].max(), es['year_6']['mean_scc']['value']
sx.axvline(185 * USD2020, color=TXT2, lw=1.1, ls=(0, (3, 2)))
sx.axvline(pub_scc, color=TXT, lw=1.6)
sx.text(185 * USD2020 - 40, top * 1.19, 'assumed\ntrue value', fontsize=7.2, color=TXT, ha='right', va='center')
sx.text(pub_scc + 45, top * 1.19, 'published estimate:\n\\$1,207', fontsize=7.2, color=TXT, ha='left', va='center')
sx.plot(m_, top * 0.80, 'v', color=S1, ms=7, mec='white', mew=0.6, zorder=5)
sx.text(
    pub_scc + 45,
    top * 0.80,
    f'mean of the estimates with\nsignificant damage: \\${m_:,.0f}',
    fontsize=7.2,
    color=TXT,
    ha='left',
    va='center',
)
sx.set_ylim(0, top * 1.32)
sx.set_xlim(bins[0], bins[-1])
sx.set_xticks([-1000, 0, 1000, 2000])
sx.yaxis.set_major_formatter(pct)
sx.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f'{x:,.0f}'.replace('-', '−')))
sx.grid(axis='y', color=GRID, lw=0.8)
sx.set_axisbelow(True)
sx.set_ylabel('Share of simulated climates')
sx.set_xlabel('Estimated social cost of carbon (2024 US\\$ per tonne of CO₂)', fontsize=8)
sx.legend(
    loc='upper left', bbox_to_anchor=(-0.01, 0.865), frameon=False, fontsize=7, handlelength=1.0, labelspacing=0.3
)
title(sx, -0.05, 'a What the study would find if \\$185 were true')
# b: calibrated ranges (mean response over years two to six)
a, b, c = sc['1960_2019'], sc['1860_2019'], sc['1860_2019_without_wars']
rows = [
    ('1960–2019', [399, 2015], '1960_2019', a['scc_check']['published'], (TXT, S1, PB)),
    ('1860–2019', b['scc_interval_study_method'], '1860_2019', b['scc_check']['published'], (TXT, S1, PB)),
    (
        '1860–2019,\nno war years',
        c['own_response']['scc_interval_study_method'],
        '1860_2019_without_wars',
        c['own_response']['scc'],
        (TXT, S2, PO),
    ),
]
for y0_, (lab, pub_, k, mid, cols) in zip((2, 1, 0), rows):
    iv = [pub_, sc[k]['calibrated_stud_2_6']['scc'], sc[k + '_with_actual_forcing']['calibrated_stud_2_6']['scc']]
    for dy, (lo, hi), col in zip((0.25, 0.0, -0.25), iv, cols):
        ax.plot([lo, hi], [y0_ + dy] * 2, color=col, lw=5, solid_capstyle='butt')
        ax.plot(mid, y0_ + dy, 'o', ms=4.6, color='white', mec=TXT, mew=1.0, zorder=4)
        ax.text(hi + 80, y0_ + dy, f'{lo:,.0f} to {hi:,.0f}'.replace('-', '−'), va='center', fontsize=6.8, color=TXT2)
ax.axvspan(44 * USD2020, 413 * USD2020, color=GRID, zorder=0, lw=0)
ax.axvline(185 * USD2020, color=TXT2, lw=1.1, ls=(0, (3, 2)))
ax.text(560, 3.62, 'conventional: \\$220 (\\$185 in 2020 dollars)', fontsize=6.8, color=TXT, va='center')
ax.axvline(0, color=TXT2, lw=0.8, zorder=1)
ax.set_yticks([2, 1, 0])
ax.set_yticklabels([r[0] for r in rows], color=TXT, fontsize=7.6)
ax.set_ylim(-0.5, 3.8)
ax.set_xlim(-1000, 6900)
ax.set_xticks([0, 2000, 4000])
ax.set_xlabel('Social cost of carbon (2024 US\\$ per tonne of CO₂)', fontsize=8)
ax.grid(axis='x', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.xaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter('{x:,.0f}'))
for col, lab in ((TXT, "study's method, 95%"), (S1, 'calibrated, 95%'), (PB, 'with historical forcing')):
    ax.plot([], [], color=col, lw=5, label=lab)
ax.legend(
    loc='upper right', bbox_to_anchor=(1.03, 0.945), frameon=False, fontsize=6.8, handlelength=1.2, labelspacing=0.3
)
title(ax, -0.115, 'b What the records say on their own')
# c: two published estimates, updated
lines_ = (
    ('starting point', None, TXT2),
    ("study's interval as published, 1960–2019", None, TXT),
    ('against simulated climates, 1960–2019', ('S', 'SF'), S1),
    ('against simulated climates, 1860–2019', ('L', 'LF'), S1),
    ('the same, no war years', ('LW', 'LWF'), S2),
)
for q_, n_, sh_, lab, xm, xt in (
    (cc, 'conventional', 'gamma', 'Conventional estimate', 740, (0, 200, 400, 600)),
    (cs, 'broad', 'published', 'Synthesis of the literature', 1700, (0, 500, 1000, 1500)),
):
    start = up['starting_points'][n_][sh_]
    q_.text(0.0, 1.03, lab, fontsize=7.8, color=TXT, fontweight='bold', va='bottom', transform=q_.transAxes)
    q_.text(1.04, 1.03, 'mean', fontsize=7.4, color=TXT2, va='bottom', transform=q_.transAxes)
    q_.text(1.31, 1.03, 'rise', fontsize=7.4, color=TXT2, va='bottom', transform=q_.transAxes)
    for k_, (t, ps, col) in enumerate(lines_):
        y_ = -k_
        qs = (
            [start]
            if not k_
            else (
                [up['at_face_value']['S'][n_][sh_]]
                if k_ == 1
                else [up[p]['updated'][a_][n_][sh_] for p in ps for a_ in A26]
            )
        )
        m_ = [q['mean'] for q in qs]
        q_.plot(
            [min(q['5_95%'][0] for q in qs), max(q['5_95%'][1] for q in qs)], [y_] * 2, color=col, lw=1.4, alpha=0.75
        )
        if len(m_) == 1:
            q_.plot(m_, [y_], 'o', color=col, ms=6)
        else:
            q_.barh(y_, max(m_) - min(m_), left=min(m_), height=0.46, color=col, zorder=3)
        d_ = [round(m) - round(start['mean']) for m in (min(m_), max(m_))]
        sg = lambda v: f'{v:+,.0f}'.replace('-', '−')
        q_.text(
            1.04,
            y_,
            f'{m_[0]:,.0f}' if len(m_) == 1 else f'{min(m_):,.0f}–{max(m_):,.0f}',
            fontsize=7.6,
            color=TXT,
            va='center',
            transform=q_.get_yaxis_transform(),
        )
        q_.text(
            1.31,
            y_,
            '' if not k_ else sg(d_[0]) if len(m_) == 1 else f'{sg(d_[0])} to {sg(d_[1])}',
            fontsize=7.6,
            color=TXT,
            va='center',
            transform=q_.get_yaxis_transform(),
        )
    q_.set_ylim(-4.6, 0.6)
    q_.set_xlim(0, xm)
    q_.set_xticks(xt)
    q_.xaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter('{x:,.0f}'))
    q_.set_yticks([-k_ for k_ in range(5)])
    q_.set_yticklabels([t for t, _, _ in lines_] if q_ is cc else [], fontsize=7.6, color=TXT)
    q_.grid(axis='x', color=GRID, lw=0.8)
    q_.set_axisbelow(True)
    q_.tick_params(axis='y', length=0)
    q_.set_xlabel('Social cost of carbon\n(2020 US\\$ per tonne of CO₂)', fontsize=8)
cs.axvline(1207 / USD2020, color=TXT, lw=1.1, ls=(0, (3, 2)), zorder=1)
cs.text(1207 / USD2020 + 25, 0.35, "study's value\n(\\$1,207 in 2024)", fontsize=6.8, color=TXT, ha='left', va='center')
title(cc, -0.23, 'c How far the evidence moves two published estimates')
for t_ in fig.texts[-2:]:
    t_.set_y(t_.get_position()[1] + 0.028)
fig.savefig(O + 'fig2_cost_of_carbon.png')
plt.close(fig)
# ------------------------------------------------ Fig. 4: better tests and longer records
RL = {(q['sample'], q['last_year'], q['variant']): q for q in rl}
MS = ('power_raw_2_6', 'power_stud_2_6')
tests_ = [t for t in dt['S']['power_two_sided'] if not t.startswith('true profile')]
OWN = ('year 6', 'year 6, over s.e.', 'mean of years 2-6', 'mean of years 2-6, over s.e.')
fig = plt.figure(figsize=(9.6, 3.5), dpi=200)
tx_, px = fig.add_axes([0.085, 0.165, 0.36, 0.70]), fig.add_axes([0.545, 0.165, 0.44, 0.70])
# a: all tests, data to 2019 (average without and with the historical forcing)
for x0, (k, col) in enumerate((('S', S4), ('L', S3), ('LW', S2))):
    w_ = sorted((np.mean([dt[p_]['power_two_sided'][t] for p_ in (k, k + 'F')]), t) for t in tests_)
    last, side = -1.0, 0
    for v, t in w_:  # points that would overlap are set side by side
        side = side + 1 if v - last < 0.022 else 0
        last = v if not side else last
        dx_ = 0.075 * ((side + 1) // 2) * (-1) ** side
        tx_.plot(
            x0 + dx_, v, 'o', ms=6, color=col if t in OWN else 'white', mec=col, mew=1.4, zorder=4 if t in OWN else 3
        )
tx_.set_xticks([0, 1, 2])
tx_.set_xticklabels(['since 1960', 'since 1860', 'since 1860,\nno war years'], color=TXT, fontsize=7.8)
tx_.set_xlim(-0.55, 2.6)
tx_.plot([], [], 'o', color=TXT2, mec=TXT2, ms=6, label="study's own measures")
tx_.plot([], [], 'o', color='white', mec=TXT2, mew=1.4, ms=6, label='other tests')
tx_.legend(loc='upper left', bbox_to_anchor=(-0.01, 0.76), frameon=False, fontsize=7.2, handletextpad=0.2)
tx_.set_ylabel('How often \\$185 is rejected\nif \\$1,207 is true')
title(tx_, -0.07, f'a {len(tests_)} tests with data to 2019')
# b: longer records, the study's own measure and the best of all tests for each record
for k, col, lab in (('L', S3, 'record from 1860'), ('S', S4, 'record from 1960')):
    x = sorted(y_ for s_, y_, v_ in RL if s_ == k and v_ == 'base')
    more = ('nowars', 'nowars_warming', 'allyears') if k == 'L' else ()
    val = {y_: [RL[k, y_, v_][m_] for v_ in ('base', 'warming', *more) if (k, y_, v_) in RL for m_ in MS] for y_ in x}
    mid = [np.mean([RL[k, y_, v_][m_] for v_ in ('base', 'warming') for m_ in MS]) for y_ in x]
    px.fill_between(x, [min(val[y_]) for y_ in x], [max(val[y_]) for y_ in x], color=col, alpha=0.18, lw=0)
    px.plot(x, mid, marker='o', color=col, ms=5, lw=2, mec='white', mew=0.6)
    xb = [2019, *sorted(y_ for s_, y_, v_ in RL if s_ == k and v_ == 'tests')]
    top_ = lambda d: max(d[t] for t in tests_)
    best = [np.mean([top_(dt[p_]['power_two_sided']) for p_ in (k, k + 'F')])]
    best += [np.mean([top_(RL[k, y_, v_]['power_by_test']) for v_ in ('tests', 'tests_warming')]) for y_ in xb[1:]]
    px.plot(xb, best, marker='o', color=col, ms=5, lw=1.3, ls=(0, (4, 2)), mfc='white', mec=col, mew=1.3, zorder=3)
    px.text(*((2040, 0.745) if k == 'L' else (2064, 0.235)), lab, fontsize=7.8, color=TXT, ha='center', va='center')
px.plot([], [], marker='o', color=TXT2, ms=5, lw=2, mec='white', mew=0.6, label="study's main measure")
px.plot(
    [],
    [],
    marker='o',
    color=TXT2,
    ms=5,
    lw=1.3,
    ls=(0, (4, 2)),
    mfc='white',
    mec=TXT2,
    mew=1.3,
    label=f'best of all {len(tests_)} tests',
)
px.legend(
    loc='upper left',
    bbox_to_anchor=(0.0, 1.01),
    frameon=False,
    fontsize=7.2,
    ncol=2,
    handletextpad=0.5,
    handlelength=2.6,
)
px.set_xlim(2016, 2103)
px.set_xticks([2019, 2035, 2050, 2075, 2100])
px.set_xlabel('Last year of the record')
title(px, -0.05, 'b Longer records')
for q_ in (tx_, px):
    q_.set_ylim(0, 1)
    q_.yaxis.set_major_formatter(pct)
    q_.axhline(0.8, color=TXT, lw=1.1, ls=(0, (1, 2)))
    q_.grid(axis='y', color=GRID, lw=0.8)
    q_.set_axisbelow(True)
tx_.text(2.58, 0.815, '80%: usual standard', fontsize=7.2, color=TXT, va='bottom', ha='right')
fig.savefig(O + 'fig4_longer_records.png')
plt.close(fig)
# ------------------------------------------------ Fig. 3: what the evidence rests on
fig = plt.figure(figsize=(9.6, 9.0), dpi=200)
cx, dx = fig.add_axes([0.06, 0.65, 0.25, 0.302]), fig.add_axes([0.06, 0.065, 0.25, 0.302])
axw, axr = fig.add_axes([0.465, 0.462, 0.235, 0.49]), fig.add_axes([0.735, 0.462, 0.25, 0.49])
axl = fig.add_axes([0.555, 0.065, 0.28, 0.285])
# a, c: the response with and without single episodes
for q_, k, less, lab, ttl in (
    (
        cx,
        '1860_2019',
        'without both wars',
        'without the war years',
        'a Since 1860, the loss halves without the war years',
    ),
    (dx, '1960_2019', 'without 1977-1981', 'without 1977–1981', 'c Since 1960, five years carry much of the loss'),
):
    r_ = iy[k]['response_by_year']
    lo, hi = (np.array(v) for v in r_[less]['control_95%'])
    q_.fill_between(range(11), lo, hi, color=GRID, lw=0, label=f'95% of simulated climates, {lab}')
    for v in r_['all years']['control_95%']:
        q_.plot(
            range(11),
            v,
            color=TXT2,
            lw=0.8,
            ls=(0, (2, 2)),
            label='the same, all years' if v is r_['all years']['control_95%'][0] else None,
        )
    q_.plot(range(11), r_['all years']['loss'], color=TXT, lw=1.8, label='all years')
    q_.plot(range(11), r_[less]['loss'], color=S2, lw=2, label=lab)
    q_.axhline(0, color=TXT2, lw=0.8)
    q_.set_ylim(-21, 40)
    q_.set_xlim(0, 10)
    q_.set_xticks(range(0, 11, 2))
    q_.set_xlabel('Years after the warm shock')
    q_.set_ylabel('Loss of GDP (log points per °C)')
    q_.legend(loc='upper left', frameon=False, fontsize=7, handlelength=1.6, borderaxespad=0.2)
    title(q_, -0.045, ttl)
# b: the war years in other data
OUT = {
    'study': "Study's output",
    'maddison': 'Maddison output',
    'maddison_study_countries': "Maddison, study's countries",
}
TMP = {
    'NOAA': 'NOAA 5.1 (study)',
    'NOAA_v6.1': 'NOAA 6.1',
    'GISTEMP': 'GISTEMP',
    'HadCRUT5': 'HadCRUT 5.0',
    'HadCRUT5.2': 'HadCRUT 5.2',
    'Berkeley': 'Berkeley Earth',
    'CRUTEM5': 'CRUTEM5, land only',
}
y_, ticks, labs = 0.0, [], []
for u, name in OUT.items():
    axw.text(
        0.2,
        y_ + 0.95,
        f"{name} ({od[u]['NOAA']['countries']} countries)",
        fontsize=7.2,
        color=TXT,
        fontweight='bold',
        va='center',
    )
    for t, lab in TMP.items():
        a_, b_ = od[u][t]['all years'], od[u][t]['without both wars']
        x0, x1 = a_['mean_loss_years_2_to_6'], b_['mean_loss_years_2_to_6']
        axw.annotate(
            '',
            (x1, y_),
            (x0, y_),
            arrowprops=dict(arrowstyle='-|>', color=TXT2, lw=0.9, shrinkA=4, shrinkB=4, mutation_scale=7),
        )
        for x_, q, col in ((x0, a_, TXT), (x1, b_, S2)):
            sig = max(q['p_no_effect']['control'][k] for k in A26) <= 0.05
            axw.plot(x_, y_, 'o', ms=5.6, color=col if sig else 'white', mec=col, mew=1.4, zorder=4)
        for q, col, dy_ in ((a_, TXT, 0.0), (b_, S2, 0.0)):
            for w_, al in (('with_actual_forcing', 0.35), ('control', 1.0)):
                r_ = sorted(max(q['times_as_probable_if_1207'][w_][k], 0.05) for k in A26)
                r_[1] = max(r_[1], 1.01 * r_[0])  # a line without length would not be drawn
                axr.plot(
                    r_,
                    [y_ + dy_] * 2,
                    color=col,
                    lw=4.5 if al == 1 else 2,
                    alpha=al,
                    solid_capstyle='round',
                    zorder=3 if al == 1 else 2,
                )
        ticks.append(y_)
        labs.append(lab)
        y_ -= 1
    y_ -= 1.15
for q in (axw, axr):
    q.set_ylim(y_ + 1.5, 1.7)
    q.set_yticks(ticks)
    q.set_yticklabels([])
axw.set_yticklabels(labs, fontsize=7.2, color=TXT)
for t_ in axw.get_yticklabels():
    t_.set_color('#8a8a8a' if t_.get_text() in ('NOAA 6.1', 'HadCRUT 5.2', 'CRUTEM5, land only') else TXT)
axw.set_xlim(0, 1.08 * max(od[u][t]['all years']['mean_loss_years_2_to_6'] for u in OUT for t in TMP))
axw.set_xticks([0, 5, 10, 15])
axw.set_xlabel('Mean loss, years two to six\n(log points per °C)', fontsize=8)
axr.set_xscale('log')
axr.set_xlim(0.05, 20)
axr.set_xticks([0.1, 1, 10])
axr.set_xticklabels(['0.1', '1', '10'])
axr.minorticks_off()
axr.axvline(1, color=TXT, lw=1, ls=(0, (3, 2)), zorder=1)
axr.text(0.88, 1.05, 'favours US\\$185', fontsize=7.2, color=TXT, ha='right', va='center')
axr.text(1.14, 1.05, 'favours US\\$1,207', fontsize=7.2, color=TXT, ha='left', va='center')
axr.set_xlabel('How many times as probable if US\\$1,207\nis true rather than US\\$185', fontsize=8)
for m_, c_, f_, lab in (
    ('s', TXT, TXT, 'all years'),
    ('s', S2, S2, 'without the war years'),
    ('o', TXT2, TXT2, 'stands out from chance'),
    ('o', TXT2, 'white', 'does not'),
):
    axw.plot([], [], m_, color=f_, mec=c_, mew=1.4, ms=5.2, label=lab, ls='none')
axw.legend(
    loc='lower left',
    bbox_to_anchor=(-0.42, 0.992),
    ncol=4,
    frameon=False,
    fontsize=7.2,
    handletextpad=0.1,
    borderaxespad=0.1,
    columnspacing=1.0,
)
fig.text(0.365, 0.984, 'b', fontsize=10, fontweight='bold', color=TXT, va='center')
fig.text(
    0.387,
    0.984,
    'Other data on output and global temperature show the same, 1860–2019',
    fontsize=8.5,
    color=TXT,
    va='center',
)
# d: all five studies without any five years
ROWS = [
    ('Global temperature and\ncountry panel, 1960–2019', 'temperature_60', S1),
    ('The same, 1860–2019', 'temperature_160', S1),
    ('Global temperature and\nworld output, 1960–2019', 'world_60', S1),
    ('The same, 1860–2019', 'world_160', S1),
    ('El Niño and growth', 'elnino', S1),
    ('Cyclones and growth', 'cyclones', S3),
    ('Hurricanes and mortality', 'hurricanes', S3),
    ('Local temperature and\ngrowth, same year', 'local', S3),
]
yy = np.arange(len(ROWS))[::-1]
axl.plot([0.5, 0.5], [-0.6, len(ROWS) - 0.55], color=TXT, lw=1, ls=(0, (3, 2)), zorder=1)
for k_, (lab, k, col) in zip(yy, ROWS):
    q = lo5[k]
    v = q['share_of_estimate_lost']
    axl.barh(k_, v, color=col, height=0.55, zorder=2)
    axl.text(0.80, k_, f'{v:.0%}', fontsize=7.4, color=TXT, va='center')
    axl.text(0.93, k_, f"{q['years'][0]}–{q['years'][1]}", fontsize=7.4, color=TXT, va='center')
axl.set_yticks(yy)
axl.set_yticklabels([r_[0] for r_ in ROWS], fontsize=7.2, color=TXT)
axl.set_xlim(0, 0.76)
axl.set_ylim(-0.6, len(ROWS) + 0.1)
axl.set_xticks([0, 0.25, 0.5, 0.75])
axl.text(0.80, len(ROWS) - 0.35, 'share', fontsize=7.2, color=TXT2)
axl.text(0.93, len(ROWS) - 0.35, 'years', fontsize=7.2, color=TXT2)
axl.xaxis.set_major_formatter(pct)
axl.set_xlabel('Share of the estimate that is lost', fontsize=8)
axl.plot([], [], 's', color=S1, ms=6, label='one climate series for all')
axl.plot([], [], 's', color=S3, ms=6, label='local climate')
axl.legend(
    loc='upper left',
    bbox_to_anchor=(-0.04, 1.03),
    ncol=2,
    frameon=False,
    fontsize=7,
    handletextpad=0.2,
    borderaxespad=0.1,
    columnspacing=0.9,
)
fig.text(0.365, 0.378, 'd', fontsize=10, fontweight='bold', color=TXT, va='center')
fig.text(
    0.387, 0.378, 'Largest fall when five years are left out, all five studies', fontsize=8.5, color=TXT, va='center'
)
for q in (axw, axr, axl):
    q.grid(axis='x', color=GRID, lw=0.8)
    q.set_axisbelow(True)
    q.tick_params(axis='y', length=0)
fig.savefig(O + 'fig3_what_the_evidence_rests_on.png')
plt.close(fig)
# ------------------------------------------------ Supplementary Fig. 8: sizes of significant estimates in dollars
fig, hx = plt.subplots(figsize=(6.0, 3.6), dpi=200)
YS = {T: ex['S']['by_truth'][T] for T in ('185', '1207')}
# a: significant estimates in dollars under the two true values, each as a share of its significant estimates
bins, top = np.arange(0, 6001, 400), 0
scc_ = {T: np.array(q['full_conversion_year_6']['estimates']) for T, q in YS.items()}
for T, col, al in (('1207', S1, 0.55), ('185', S2, 0.75)):
    v = np.clip(scc_[T], bins[0], bins[-1] - 1e-6)
    h, *_ = hx.hist(v, bins=bins, weights=np.full(len(v), 1 / len(v)), color=col, alpha=al, edgecolor='white', lw=0.5)
    top = max(top, h.max())
for k, (T, col) in enumerate((('1207', S1), ('185', S2))):
    y_, m_ = top * (1.31 - 0.09 * k), np.median(scc_[T])
    hx.plot(m_, top * 1.09, 'v', color=col, ms=11 - 4.5 * k, mec='white', mew=0.6, zorder=5 + k)
    hx.plot(1950, y_, 's', color=col, ms=6)
    hx.text(2100, y_, f"if \\${int(T):,} is true: median \\${m_:,.0f}", fontsize=7.4, color=TXT, va='center')
hx.axvline(ex['S']['published']['scc'], color=TXT, lw=1.2)
hx.text(ex['S']['published']['scc'] - 90, top * 1.31, 'published', fontsize=7.2, ha='right', va='center', color=TXT)
hx.set_ylim(0, top * 1.38)
hx.set_xlim(bins[0], bins[-1])
hx.yaxis.set_major_formatter(pct)
hx.xaxis.set_major_formatter(matplotlib.ticker.StrMethodFormatter('{x:,.0f}'))
hx.set_ylabel('Share of significant estimates')
hx.set_xlabel('Social cost of carbon (2024 US\\$ per tonne of CO₂)')
fig.tight_layout()
fig.savefig(O + 'sfig8_dollars.png')
plt.close(fig)
# ------------------------------------------------ Supplementary Fig. 5
fig, axs = plt.subplots(1, 2, figsize=(9.0, 3.2), dpi=200, gridspec_kw={'width_ratios': [1.7, 1]})
for q_, k, less, spec, ttl in (
    (axs[0], '1860_2019', 'without both wars', set(iy['war_years']), 'a  1860–2019, blocks of seven years'),
    (axs[1], '1960_2019', 'without 1977-1981', {1977, 1981}, 'b  1960–2019, blocks of five years'),
):
    d_, n_ = iy[k]['without_block_from'], iy[k]['block_length']
    x = np.array([int(y_) for y_ in d_])
    v = np.array(list(d_.values()))
    w_ = np.array([bool(spec & set(range(y_, y_ + n_))) for y_ in x])
    q_.plot(x[~w_] + n_ // 2, v[~w_], 'o', color=TXT2, ms=3.2, mew=0, label='other blocks')
    q_.plot(
        x[w_] + n_ // 2,
        v[w_],
        'o',
        color=S2,
        ms=4,
        mew=0,
        label='with war years' if k[1] == '8' else 'with 1977 or 1981',
    )
    p_ = iy[k]['country_panel']
    q_.axhline(p_['all years']['mean_loss_years_2_to_6'], color=TXT, lw=1.2, label='all years')
    q_.axhline(
        p_[less]['mean_loss_years_2_to_6'],
        color=S2,
        lw=1.4,
        ls=(0, (4, 2)),
        label='without both wars' if k[1] == '8' else 'without 1977–1981',
    )
    q_.set_ylim(0, 24 if k[1] == '8' else 17)
    q_.set_xlabel('Middle year of the block left out')
    q_.set_ylabel('Mean loss, years two to six\n(log points per °C)')
    q_.grid(axis='y', color=GRID, lw=0.8)
    q_.set_axisbelow(True)
    q_.legend(loc='upper left', ncol=2, frameon=False, fontsize=6.8, handlelength=1.8, columnspacing=1.0)
    q_.set_title(ttl, loc='left', fontsize=8.5, color=TXT)
fig.tight_layout(w_pad=1.6)
fig.savefig(O + 'sfig5_episodes.png')
plt.close(fig)
# ------------------------------------------------ Supplementary Fig. 4
fig, bx = plt.subplots(figsize=(5.6, 3.6), dpi=200)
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
bx.set_xlim(0, max(m8) * 1.5)
bx.plot([], [], 'o', color=S1, ms=6, label='power ≥ 80% at published size')
bx.plot([], [], 'o', color=TXT2, ms=6, label='power < 80%')
bx.legend(loc='upper right', bbox_to_anchor=(1.0, 0.99), frameon=False, fontsize=6.8, handletextpad=0.2)
bx.set_xlabel('Smallest effect detected in 80% of cases\n(multiple of the published effect)')
bx.grid(axis='x', color=GRID, lw=0.8)
bx.set_axisbelow(True)
fig.tight_layout()
fig.savefig(O + 'sfig4_detectable.png')
plt.close(fig)
# ------------------------------------------------ Supplementary Fig. 6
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
ax.hist(T1, bins=bins, color=S4, alpha=0.6, label='natural variability + historical forcing')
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
ax.plot(hs, pm.mean(1), color='#a86f00', lw=1.4, ls=(0, (1, 1.5)), label='placebo mean with historical forcing')
ax.axhline(0, color=TXT2, lw=0.8)
ax.set_xlabel('Years after the temperature shock')
ax.set_ylabel('GDP response (log points per °C)')
ax.legend(frameon=False, fontsize=6.8, loc='lower left')
ax.set_ylim(-34, 8)
ax.set_title('c  Response by horizon', loc='left', fontsize=8.5, color=TXT)
ax.grid(axis='y', color=GRID, lw=0.8)
ax.set_axisbelow(True)
fig.tight_layout(w_pad=1.6)
fig.savefig(O + 'sfig6_forced_history.png')
plt.close(fig)
print('ok', round(T1.mean(), 2), round(fa, 2))
