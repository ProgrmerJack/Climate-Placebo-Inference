"""Extended Data Fig. 3: rejection rates of the El Nino and global-temperature studies' inference with placebo climates from other sources.
Data: results/*.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np, matplotlib
from scipy import stats

matplotlib.use('Agg')
import matplotlib.pyplot as plt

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
c14 = J('plan14_cmbk.json')
f = lambda d: (d['FPR'], d['CI'][0], d['CI'][1])
pre = {
    k: J('plan13.json')[k]['real_exposure_negctl'] for k in ('CM', 'BK')
}  # observed climates before the outcome period


def cp(rate, n):
    """rate with its 95% Clopper-Pearson interval"""
    k = round(rate * n)
    return (
        k / n,
        stats.beta.ppf(0.025, k, n - k + 1) if k else 0.0,
        stats.beta.ppf(0.975, k + 1, n - k) if k < n else 1.0,
    )


fig, ax = plt.subplots(figsize=(7.2, 4.0), dpi=200)
L, Lb, Lc = c14['CM']['ladder'], c14['BK']['ladder'], J('bk_1860_2019.json')
src = [
    (
        'Simulated, unforced (CMIP6 control)',
        f(L['G4_picontrol']['FPR_study']),
        f(Lb['G4_picontrol']['FPR_study']),
        f(Lc['FPR_by_h']['6']),
    ),
    (
        'Simulated, forced historical 1880–1940s',
        f(c14['CM']['historical']['FPR_study']),
        f(c14['BK']['historical']['FPR_study']),
        None,
    ),
    ('Statistical: white noise', f(L['G1']['FPR_study']), f(Lb['G1']['FPR_study']), f(Lc['ladder']['white']['FPR'])),
    (
        'Statistical: AR(1) fitted to observed',
        f(L['G2']['FPR_study']),
        f(Lb['G2']['FPR_study']),
        f(Lc['ladder']['ar1']['FPR']),
    ),
    (
        'Statistical: block bootstrap of observed',
        f(L['G3']['FPR_study']),
        f(Lb['G3']['FPR_study']),
        f(Lc['ladder']['block5']['FPR']),
    ),
    (
        'Observed before the outcome period',
        cp(pre['CM']['FPR_cr1'], pre['CM']['n_windows']),
        cp(pre['BK']['FPR_nw'], pre['BK']['n_windows']),
        None,
    ),
]
y = np.arange(len(src))[::-1]
ax.axvline(0.05, color=TXT2, lw=1, ls=(0, (3, 3)))
for yy, (lab, *abc) in zip(y, src):
    for dy, q, col in zip((0.22, 0, -0.22), abc, (S1, S2, S3)):
        if q is None:
            continue
        v, lo, hi = q
        ax.plot([lo, hi], [yy + dy] * 2, color=col, lw=2, solid_capstyle='round')
        ax.plot(v, yy + dy, 'o', ms=6, color=col, mec='white', mew=1)
ax.set_yticks(y)
ax.set_yticklabels([s[0] for s in src], color=TXT, fontsize=7.6)
ax.set_xlim(0, 0.8)
ax.xaxis.set_major_formatter(pct)
ax.grid(axis='x', color=GRID, lw=0.8)
ax.set_axisbelow(True)
ax.set_xlabel("Rejection rate of the study's inference (95% CI)")
ax.plot([], [], 'o', color=S1, label='El Niño and growth')
ax.plot([], [], 'o', color=S2, label='Global temperature, 1960–2019')
ax.plot([], [], 'o', color=S3, label='Global temperature, 1860–2019')
ax.legend(loc='lower center', bbox_to_anchor=(0.4, -0.32), frameon=False, fontsize=7, ncol=3)
fig.tight_layout()
fig.savefig(O + 'ed3_placebo_sources.png')
plt.close(fig)
print('ok')
