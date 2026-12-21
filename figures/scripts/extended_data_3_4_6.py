"""Extended Data figures: ED3 (calibration and validation), ED4 (null ladder cross-calibration),
ED6 (power, consistent construction). ED1, ED2, ED5, ED7 come from extended_data_1_2_5_7.py."""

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
from matplotlib.patches import Patch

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
c15, bk15, p16 = J('plan15_cmbk.json'), J('plan15_bhm_kr.json'), J('plan16.json')
c14, b14, k14, y14, neg, p13, bh, ph3 = (
    J('plan14_cmbk.json'),
    J('plan14_bhm.json'),
    J('plan14_kr.json'),
    J('plan14_yh.json'),
    J('pi_negctl.json'),
    J('plan13.json'),
    J('plan12_bhm.json'),
    J('posthoc_v3.json'),
)


def dot(ax, yy, v, lo, hi, col, lab=None):
    ax.plot([lo, hi], [yy, yy], color=col, lw=2, solid_capstyle='round')
    ax.plot(v, yy, 'o', color=col, ms=6, mec='white', mew=1)
    if lab:
        ax.text(hi + 0.004, yy, lab, va='center', fontsize=6.8, color=TXT)


# ---------------- ED Fig 3
fig, axs = plt.subplots(1, 3, figsize=(11.2, 3.4), dpi=200, gridspec_kw={'width_ratios': [1.1, 1.25, 0.95]})
ax = axs[0]
rows = [
    ('El Niño, raw', neg['CM']['negctl']['rate'], *neg['CM']['negctl']['CI']),
    ('El Niño, studentized', p13['CM']['negctl_stud']['FPR'], *p13['CM']['negctl_stud']['CI']),
    ('Global temp., raw', neg['BK']['negctl']['rate'], *neg['BK']['negctl']['CI']),
    ('Global temp., studentized', p13['BK']['negctl_stud_h6']['FPR'], *p13['BK']['negctl_stud_h6']['CI']),
    ('Local panel, 5-lag F', bh['negctl']['S1']['FPR'], *bh['negctl']['S1']['CI']),
    ('Local panel, contemp. F', bh['negctl']['S2']['FPR'], *bh['negctl']['S2']['CI']),
]
y = np.arange(len(rows))[::-1]
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
for yy, (lab, v, lo, hi) in zip(y, rows):
    dot(ax, yy, v, lo, hi, TXT2, f'{v:.1%}')
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], color=TXT, fontsize=7.4)
ax.set_xlim(0, 0.16)
ax.xaxis.set_major_formatter(pct)
ax.set_title(
    'a  Internal calibration (leave-model-out;\n    near 5% by construction)', loc='left', fontsize=8, color=TXT
)
ax.set_xlabel('Rejection rate at 5%')
ax = axs[1]
yy = 7
ticks = []
for des, V, SF in (
    ('El Niño', c15['CM']['validation'], p16['CM_stepfree']),
    ('Global temp.', c15['BK']['validation'], p16['BK_stepfree']),
):
    for var, vl in (
        ('original', 'as simulated'),
        ('internal', 'forced part removed'),
        ('incperm', 'forced at random positions'),
    ):
        for st, col, dy in (('p_raw', S1, 0.15), ('p_stud', S3, -0.15)):
            if var == 'incperm':
                d = SF['incperm'][st.split('_')[1]]
                ax.plot(d['seed_range'], [yy + dy] * 2, color=col, lw=0.8, alpha=0.5)
                dot(ax, yy + dy, d['mean'], *d['joint_CI_avg'], col)
            else:
                d = V[var][st]
                ax.plot([d['min'], d['max']], [yy + dy] * 2, color=col, lw=0.8, alpha=0.5)
                dot(ax, yy + dy, d['mean'], *d['joint_CI'], col)
        ticks.append((yy, f'{des}: {vl}'))
        yy -= 1
    yy -= 0.5
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.set_yticks([t[0] for t in ticks])
ax.set_yticklabels([t[1] for t in ticks], fontsize=7.0, color=TXT)
ax.set_xlim(0, 0.24)
ax.xaxis.set_major_formatter(pct)
ax.set_xlabel('Share with p ≤ 0.05 (mean over start years)')
ax.legend(
    handles=[
        plt.Line2D([], [], marker='o', color=S1, lw=2, label='raw'),
        plt.Line2D([], [], marker='o', color=S3, lw=2, label='studentized'),
    ],
    frameon=False,
    fontsize=7,
    loc='upper right',
)
ax.set_title(
    'b  Forced historical simulations as pseudo-observed\n    climates (all start years, 1870s–1880s)',
    loc='left',
    fontsize=8,
    color=TXT,
)
ax = axs[2]
re = [
    ('El Niño, HadISST\n1871–1959 (30)', p13['CM']['real_exposure_negctl']),
    ('Global temp., Berkeley\nEarth 1850–1949 (38)', p13['BK']['real_exposure_negctl']),
    ('Global temp., NOAA\n1850–1949 (38; post hoc)', ph3['BK_NOAA_negctl_posthoc']),
]
y = np.arange(len(re))[::-1]
for yy, (lab, d) in zip(y, re):
    ax.barh(yy + 0.17, d['share_p_raw_le05'], height=0.3, color=S1)
    ax.barh(yy - 0.17, d['share_p_stud_le05'], height=0.3, color=S3)
    ax.text(
        max(d['share_p_raw_le05'], 0) + 0.004,
        yy + 0.17,
        f"{d['share_p_raw_le05']:.1%}",
        va='center',
        fontsize=6.8,
        color=TXT2,
        zorder=5,
        bbox=dict(fc='white', ec='none', pad=0.6),
    )
    ax.text(
        max(d['share_p_stud_le05'], 0) + 0.004,
        yy - 0.17,
        f"{d['share_p_stud_le05']:.1%}",
        va='center',
        fontsize=6.8,
        color=TXT2,
        zorder=5,
        bbox=dict(fc='white', ec='none', pad=0.6),
    )
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in re], fontsize=7.2, color=TXT)
ax.set_xlim(0, 0.2)
ax.xaxis.set_major_formatter(pct)
ax.set_xlabel('Share with p ≤ 0.05')
ax.legend(
    handles=[Patch(color=S1, label='raw'), Patch(color=S3, label='studentized')],
    frameon=False,
    fontsize=7,
    loc='lower right',
)
ax.set_title('c  Observed pre-outcome\n    climates (descriptive)', loc='left', fontsize=8, color=TXT)
fig.tight_layout()
fig.savefig(O + 'ed3_validation_v3.png')
plt.close(fig)
# ---------------- ED Fig 4: null ladder, cross-calibration
fig, axs = plt.subplots(1, 3, figsize=(10.4, 2.8), dpi=200, sharex=True)
panels = [
    ('a  El Niño', c14['CM']['ladder'], ('raw', 'stud'), True),
    ('b  Global temperature (6 years)', c14['BK']['ladder'], ('raw', 'stud'), True),
    ('c  Local panel', b14['ladder'], ('S1', 'S2'), False),
]
gl = {'G1': 'white noise', 'G2': 'AR(1)', 'G3': 'block bootstrap'}
for ax, (ttl, L, sts, hasH) in zip(axs, panels):
    y = 0
    ticks = []
    for g in ('G1', 'G2', 'G3'):
        for st, col in zip(sts, (S1, S3)):
            d = L[g]['picontrol_vs_null'][st] if hasH else L[g][f'picontrol_vs_null_{st}']
            dot(ax, y, d['FPR'], *d['CI'], col)
            if hasH:
                h = L[g]['historical_vs_null'][st]
                ax.plot(h['FPR'], y, 'D', color=col, ms=4.5, mec=TXT, mew=0.6)
            y -= 1
        ticks.append((y + 1.5, gl[g]))
        y -= 0.5
    ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
    ax.set_yticks([t[0] for t in ticks])
    ax.set_yticklabels([t[1] for t in ticks], fontsize=7.4, color=TXT)
    ax.xaxis.set_major_formatter(pct)
    ax.set_xlim(0, 0.26)
    ax.set_title(ttl, loc='left', fontsize=8, color=TXT)
    ax.grid(axis='x', color=GRID, lw=0.8)
    ax.set_axisbelow(True)
axs[1].set_xlabel('Share of simulated climates rejected at 5% by a statistical null built from the observed record')
axs[0].legend(
    handles=[
        plt.Line2D([], [], marker='o', color=S1, lw=0, label='raw statistic'),
        plt.Line2D([], [], marker='o', color=S3, lw=0, label='studentized'),
        plt.Line2D([], [], marker='D', color='white', mec=TXT, lw=0, label='forced historical windows'),
    ],
    frameon=False,
    fontsize=6.6,
    loc='lower right',
)
axs[2].legend(
    handles=[
        plt.Line2D([], [], marker='o', color=S1, lw=0, label='5-lag F'),
        plt.Line2D([], [], marker='o', color=S3, lw=0, label='contemporaneous F'),
    ],
    frameon=False,
    fontsize=6.6,
    loc='lower right',
)
fig.tight_layout()
fig.savefig(O + 'ed4_ladder.png')
plt.close(fig)
# ---------------- ED Fig 6: power, consistent construction vs planted effect added to the observed outcome
fig, ax = plt.subplots(figsize=(6.6, 3.0), dpi=200)
mp = lambda d, ks, m: np.mean([d[k][m]['power'] for k in ks])
des = [
    (
        'El Niño\n(5-year, stud.)',
        c15['CM']['power_stud_consistent']['1x']['power'],
        c15['CM']['power_stud_consistent']['2x']['power'],
        0.50,
    ),
    (
        'Global temperature\n(6-year, stud.)',
        mp(c15['BK']['power_stud_consistent'], ('seed41', 'seed140'), '1x'),
        mp(c15['BK']['power_stud_consistent'], ('seed41', 'seed140'), '2x'),
        0.47,
    ),
    (
        'Cyclones and\ngrowth (stud.)',
        bk15['KR']['power_stud_consistent']['1x']['power'],
        bk15['KR']['power_stud_consistent']['2x']['power'],
        0.24,
    ),
    (
        'Local panel\n(cumulative F)',
        mp(bk15['BHM']['power_S1_lowo'], ('seed12', 'seed140'), '1x'),
        mp(bk15['BHM']['power_S1_lowo'], ('seed12', 'seed140'), '2x'),
        0.10,
    ),
    (
        'US hurricanes\n(172 months, raw)',
        y14['power_consistent']['1x']['power'],
        y14['power_consistent']['2x']['power'],
        0.078,
    ),
]
x = np.arange(len(des))
w = 0.26
ax.bar(x - w, [d[3] for d in des], w * 0.92, color=GRID, label='1×, first construction (raw)')
ax.bar(x, [d[1] for d in des], w * 0.92, color=S1, label='1×, consistent construction')
ax.bar(x + w, [d[2] for d in des], w * 0.92, color=S2, label='2×, consistent construction')
for i, d in enumerate(des):
    for dx, v in ((-w, d[3]), (0, d[1]), (w, d[2])):
        ax.text(i + dx, v + 0.015, f'{v:.2f}', ha='center', fontsize=6.4, color=TXT)
ax.axhline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.axhline(0.5, color=TXT2, lw=0.8, ls=(0, (1, 2)))
ax.set_xticks(x)
ax.set_xticklabels([d[0] for d in des], fontsize=7.4, color=TXT)
ax.set_ylim(0, 1.08)
ax.yaxis.set_major_formatter(pct)
ax.set_ylabel('Power of the simulation-based test')
ax.legend(frameon=False, fontsize=7, loc='upper right')
ax.grid(axis='y', color=GRID, lw=0.8)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(O + 'ed6_power_v3.png')
plt.close(fig)
print('ok')
