"""Fig. 2 and working versions of other figures (static PNG, light mode, deviceScaleFactor-equivalent dpi 200). Palette: validated categorical slots
(#257de0, #f47230, #00b894, #f2a600 only in the direct-labelled line chart); text #191919 / #666666; surface white.
Data: results/*.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np, matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt

R = f'{RESULTS}/'
O = f'{FIG}/'
S1, S2, S3, S4, TXT, TXT2, GRID = '#257de0', '#f47230', '#00b894', '#f2a600', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update(
    {
        'font.size': 9,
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
bc = json.load(open(R + 'plan12_BC.json'))
bh = json.load(open(R + 'plan12_bhm.json'))
neg = json.load(open(R + 'pi_negctl.json'))
# ---------------- Fig 1: FPR of the papers' inference and the best tested remedy (5 designs)
cases = [
    'Local temperature panel\n(Burke, Hsiang & Miguel)',
    'Global temperature shocks\n(Bilal & Känzig)',
    'Cyclones and growth\n(Krichene et al.)',
    'El Niño and growth\n(Callahan & Mankin)',
    'US hurricanes and mortality\n(Young & Hsiang)',
]
f2 = bh['FPR']['S2_joint_lag0']
t2 = json.load(open(R + 'plan12_fix.json'))['BHM_twoway']['S2_cgm']  # corrected two-way
pub = [
    (f2['FPR'], *f2['CI']),
    (bc['B_BK']['6']['FPR'], *bc['B_BK']['6']['CI']),
    (0.503, 0.42, 0.59),
    (0.527, 0.479, 0.574),
    (0.681, 0.588, 0.764),
]
best = [
    (t2['FPR'], *t2['CI']),
    (0.121, 0.094, 0.152),
    (0.086, 0.047, 0.143),
    (0.251, 0.212, 0.294),
    (0.224, 0.152, 0.311),
]
best_lab = [
    'two-way clustered',
    'fixed-b NW (b = 5/T)',
    'two-way clustered*',
    'Driscoll–Kraay',
    'wild cluster bootstrap',
]
fig, ax = plt.subplots(figsize=(6.8, 3.9), dpi=200)
y = np.arange(len(cases))[::-1]
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.text(0.052, y.max() + 0.55, 'nominal 5%', color=TXT2, fontsize=8, va='bottom')
for yy, (p, l, h), (b, bl, bh_), lab in zip(y, pub, best, best_lab):
    ax.plot([l, h], [yy + 0.14] * 2, color=S1, lw=2, solid_capstyle='round')
    ax.plot(p, yy + 0.14, 'o', ms=7, color=S1, mec='white', mew=1)
    ax.plot([bl, bh_], [yy - 0.14] * 2, color=S2, lw=2, solid_capstyle='round')
    ax.plot(b, yy - 0.14, 'o', ms=7, color=S2, mec='white', mew=1)
    ax.text(h + 0.015, yy + 0.14, f'{p:.0%}', va='center', fontsize=8, color=TXT)
    ax.text(bh_ + 0.015, yy - 0.14, f'{b:.0%} ({lab})', va='center', fontsize=7.5, color=TXT2)
ax.set_yticks(y)
ax.set_yticklabels(cases, color=TXT)
ax.set_xlim(0, 1.0)
ax.set_ylim(-0.6, y.max() + 1.3)
ax.xaxis.set_major_formatter(pct)
ax.grid(axis='x', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.set_xlabel('Placebo climate histories with a "significant" effect (share, 95% CI)')
ax.plot([], [], 'o', color=S1, label="paper's own inference")
ax.plot([], [], 'o', color=S2, label='best tested remedy')
ax.legend(loc='upper right', frameon=False, fontsize=8, bbox_to_anchor=(1.0, 1.02))
fig.tight_layout()
fig.savefig(O + 'fig1_fpr_v2.png')
plt.close(fig)
# ---------------- Fig 2: FPR by horizon / lag length
bl = json.load(open(R + 'bk_1860_2019.json'))
fig, axs = plt.subplots(1, 4, figsize=(11.6, 2.8), dpi=200, sharey=False)
pan = [
    (
        'El Niño (CR1 by country)',
        'cumulative lags 0..k (years)',
        list(range(6)),
        [bc['B_CM'][str(k)] for k in range(6)],
        1.0,
    ),
    (
        'Global temperature, 1960–2019',
        'local-projection horizon h (years)',
        list(range(11)),
        [bc['B_BK'][str(h)] for h in range(11)],
        0.30,
    ),
    (
        'Global temperature, 1860–2019',
        'local-projection horizon h (years)',
        list(range(11)),
        [bl['FPR_by_h'][str(h)] for h in range(11)],
        0.30,
    ),
    (
        'Local temperature (CR1 by country)',
        'number of temperature lags J',
        [0, 1, 3, 5],
        [bh['B_BHM'][f'J{j}'] for j in (0, 1, 3, 5)],
        0.30,
    ),
]
for ax, (ttl, xl, xs, d, ymax) in zip(axs, pan):
    f = np.array([v['FPR'] for v in d])
    lo = np.array([v['CI'][0] for v in d])
    hi = np.array([v['CI'][1] for v in d])
    ax.fill_between(xs, lo, hi, color=S1, alpha=0.18, lw=0)
    ax.plot(xs, f, color=S1, lw=2, marker='o', ms=6, mec='white', mew=1.5)
    ax.axhline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
    ax.set_title(ttl, fontsize=8.5, color=TXT, loc='left')
    ax.set_xlabel(xl, fontsize=8)
    ax.set_ylim(0, ymax)
    ax.yaxis.set_major_formatter(pct)
    ax.set_xticks(xs)
    ax.grid(axis='y', color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.text(xs[-1], f[-1] + (0.04 if ymax == 1 else 0.012), f'{f[-1]:.0%}', ha='center', fontsize=7.5, color=TXT)
    ax.text(xs[0], f[0] + (0.04 if ymax == 1 else 0.012), f'{f[0]:.0%}', ha='center', fontsize=7.5, color=TXT)
axs[0].set_ylabel('False-positive rate (95% CI)')
fig.text(
    0.01,
    0.01,
    'Dashed line: nominal 5%. Each point: share of physically simulated placebo climates (CMIP6 pre-industrial control runs) in which the study-style test rejects at 5%.',
    fontsize=7,
    color=TXT2,
)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(O + 'fig2_horizon.png')
plt.close(fig)
# ---------------- Fig 3: published vs physics-calibrated 95% intervals (multiples of published estimate): raw (primary) and studentized (post hoc)
fx = json.load(open(R + 'plan12_fix.json'))
rows = [
    (
        'El Niño and growth\n(5-year cumulative)',
        bc['C_CM']['published'],
        bc['C_CM']['calibrated'],
        fx['C_stud_CM']['calibrated'],
    ),
    (
        'Global temperature shocks\n(6-year GDP response)',
        sorted(bc['C_BK']['published_in_irf_units']),
        bc['C_BK']['calibrated'],
        fx['C_stud_BK']['calibrated'],
    ),
    (
        'Local temperature panel\n(5-lag cumulative, 25 °C)',
        bh['C_BHM_S3']['published'],
        bh['C_BHM_S3']['calibrated'],
        fx['C_stud_BHM_S3']['calibrated'],
    ),
]
fig, ax = plt.subplots(figsize=(6.8, 3.6), dpi=200)
y = np.arange(len(rows))[::-1]
ax.axvline(0, color=TXT2, lw=1)
ax.axvline(1, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.text(-0.05, y.max() + 0.62, 'no effect', fontsize=7.5, color=TXT2, ha='right')
ax.text(1.05, y.max() + 0.62, 'published estimate', fontsize=7.5, color=TXT2, ha='left')
for yy, (lab, p, c, cs) in zip(y, rows):
    for dy, (lo, hi), col in ((0.22, p, S1), (0.0, (c['lo'], c['hi']), S2), (-0.22, (cs['lo'], cs['hi']), S3)):
        ax.plot([lo, hi], [yy + dy] * 2, color=col, lw=4, solid_capstyle='round')
        ax.text(hi + 0.08, yy + dy, f'{lo:.2f} to {hi:.2f}', va='center', fontsize=7, color=TXT2)
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], color=TXT)
ax.set_xlim(-2.0, 4.6)
ax.set_ylim(-0.6, y.max() + 0.9)
ax.set_xlabel('Effect size, in multiples of the published estimate')
ax.grid(axis='x', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.plot([], [], color=S1, lw=4, label='published 95% interval')
ax.plot([], [], color=S2, lw=4, label='calibrated (raw estimate)')
ax.plot([], [], color=S3, lw=4, label='calibrated (studentized)')
ax.legend(loc='upper center', bbox_to_anchor=(0.4, -0.2), ncol=3, frameon=False, fontsize=7)
fig.tight_layout()
fig.savefig(O + 'fig3_calibrated.png')
plt.close(fig)
# ---------------- Fig 4: power of the physics-based test
m = [0, 1, 2, 4, 8]
cm = [neg['CM']['power_by_multiple'][f'{x}x'] for x in m]
bk = [neg['BK']['power_by_multiple'][f'{x}x'] for x in m]
bhm_m = [1, 2, 4]
bhm = [bh['power_S1'][f'{x}x'] for x in (1, 2, 4)]
yhm = [1, 2, 4, 8, 16]
yh = [0.0776, 0.0603, 0.0948, 0.0690, 0.0603]
fig, ax = plt.subplots(figsize=(5.4, 3.1), dpi=200)
ax.axhline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
series = (
    (m, cm, S1, 'El Niño (5-yr cumulative)'),
    (m, bk, S2, 'Global temperature shocks (6-yr)'),
    (bhm_m, bhm, S3, 'Local temperature panel (5 lags)'),
    (yhm, yh, S4, 'US hurricanes (172 months)'),
)
ly = {
    'El Niño (5-yr cumulative)': 0.93,
    'Global temperature shocks (6-yr)': 1.03,
    'Local temperature panel (5 lags)': 0.79,
    'US hurricanes (172 months)': 0.10,
}
for xs, ys, c, lab in series:
    ax.plot(xs, ys, color=c, lw=2, marker='o', ms=6, mec='white', mew=1.5, label=lab)
ax.set_xscale('symlog', linthresh=1)
ax.set_xticks([0, 1, 2, 4, 8, 16])
ax.set_xticklabels(['0', '1', '2', '4', '8', '16'])
ax.set_xlim(-0.1, 20)
ax.set_ylim(0, 1.08)
ax.legend(loc='upper left', frameon=False, fontsize=7.5)
ax.grid(axis='y', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.set_xlabel('Planted effect (multiple of the published estimate)')
ax.set_ylabel('Rejection rate, simulation-based test')
ax.yaxis.set_major_formatter(pct)
fig.text(
    0.01,
    0.01,
    'Global temperature: seed 0 (41–54% at 1× over five seeds). Cyclones and growth: 24% at 1× (not shown).',
    fontsize=6.3,
    color=TXT2,
)
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(O + 'fig4_power.png')
plt.close(fig)
print('ok')
# ---------------- Fig nulls (v2): placebo distributions with the observed (reproduced) estimate
z = np.load(R + 'fig_data.npz')
panels = [
    ('cm', 'El Niño: 5-year cumulative effect\nat Peru teleconnection', 100, 'pp of growth per unit E-index'),
    ('bk', 'Global temperature shock:\nGDP response at 6 years', 1, 'log points per unit shock'),
    ('kr', 'Cyclones: cumulative growth effect,\nlags 0–8 (OLS reproduction)', 100, 'pp per unit exposure share'),
    ('yh', 'Hurricanes: cumulative mortality,\n172 months', 1, 'deaths per 100,000 per m/s'),
]
fig, axs = plt.subplots(1, 4, figsize=(9.6, 2.8), dpi=200)
for ax, (k, title, sc, xl) in zip(axs, panels):
    v = z[k] * sc
    o = float(z[k + '_obs']) * sc
    p = (1 + np.sum(np.abs(v) >= abs(o))) / (len(v) + 1)
    ax.hist(v, bins=28, color=S1, edgecolor='white', linewidth=0.6)
    ax.axvline(o, color=TXT, lw=2)
    ax.set_title(title + f'  (n = {len(v)})', fontsize=8.2, color=TXT, loc='left')
    ax.text(
        0.03 if o > np.median(v) else 0.97,
        0.93,
        f'observed\nestimate\np = {p:.3f}',
        transform=ax.transAxes,
        fontsize=7.5,
        ha='left' if o > np.median(v) else 'right',
        va='top',
        color=TXT,
    )
    ax.set_xlabel(xl, fontsize=7.5)
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)
fig.text(
    0.01,
    0.005,
    'Histograms: estimates from placebo climates (CMIP6 pre-industrial control runs; STORM synthetic cyclones). p: raw-estimate simulation-based test. Hurricane panel: this test has no power (Extended Data).',
    fontsize=6.8,
    color=TXT2,
)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(O + 'fig_nulls_v2.png')
plt.close(fig)
print('nulls ok')
