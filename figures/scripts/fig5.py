"""Extended Data Fig. 8: (a) published vs simulation-calibrated 95% intervals; (b) projected El Niño losses
(Callahan & Mankin, SSP2-4.5, 2% discounting) under published and calibrated coefficient uncertainty.
Static PNG, light mode; validated categorical slots #257de0, #f47230, #00b894 (+ text greys). Data: results/*.json."""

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
S1, S2, S3, TXT, TXT2, GRID = '#257de0', '#f47230', '#00b894', '#191919', '#666666', '#e6e6e6'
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
bc = json.load(open(R + 'plan12_BC.json'))
bh = json.load(open(R + 'plan12_bhm.json'))
fx = json.load(open(R + 'plan12_fix.json'))
bl = json.load(open(R + 'bk_1860_2019.json'))['calibrated']
pj = json.load(open(R + 'plan17_projection.json'))['ssp245_partial']
fig, (ax, bx) = plt.subplots(2, 1, figsize=(7.2, 7.6), dpi=200, gridspec_kw={'height_ratios': [1.2, 0.95]})
# ---- (a)
rows = [
    (
        'El Niño and growth\n(5-year cumulative)',
        bc['C_CM']['published'],
        bc['C_CM']['calibrated'],
        fx['C_stud_CM']['calibrated'],
    ),
    (
        'Global temperature, 1960–2019\n(6-year GDP response)',
        sorted(bc['C_BK']['published_in_irf_units']),
        bc['C_BK']['calibrated'],
        fx['C_stud_BK']['calibrated'],
    ),
    ('Global temperature, 1860–2019\n(6-year GDP response)', bl['published'], bl['raw'], bl['stud']),
    (
        'Local temperature panel\n(5-lag cumulative, 25 °C)',
        bh['C_BHM_S3']['published'],
        bh['C_BHM_S3']['calibrated'],
        fx['C_stud_BHM_S3']['calibrated'],
    ),
]
y = np.arange(len(rows))[::-1]
ax.axvline(0, color=TXT2, lw=1)
ax.axvline(1, color=TXT2, lw=1, ls=(0, (3, 3)))
ax.text(-0.05, y.max() + 0.62, 'no effect', fontsize=7.5, color=TXT2, ha='right')
ax.text(1.05, y.max() + 0.62, 'published estimate', fontsize=7.5, color=TXT2, ha='left')
for yy, (lab, p, c, cs) in zip(y, rows):
    for dy, (lo, hi), col in ((0.22, p, S1), (0.0, (c['lo'], c['hi']), S2), (-0.22, (cs['lo'], cs['hi']), S3)):
        ax.plot([lo, hi], [yy + dy] * 2, color=col, lw=4, solid_capstyle='round')
        ax.text(
            hi + 0.08,
            yy + dy,
            f'{lo + 0.0:.2f} to {hi:.2f}'.replace('-0.00', '0.00').replace('-', '\u2212'),
            va='center',
            fontsize=7,
            color=TXT2,
        )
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
ax.set_title('a', loc='left', fontweight='bold', color=TXT)
# ---- (b) losses = minus GDP change, US$ trillion
r = '0.02'
items = [
    ('Published (bootstrap × simulations)', 'P0', S1),
    ('Published response shape,\npublished precision', 'P1', S1),
    ('Simulation-calibrated (raw)', 'P2', S2),
    ('Simulation-calibrated (studentized)', 'P2s', S3),
]
yb = np.arange(len(items))[::-1]
bx.axvline(0, color=TXT2, lw=1)
for yy, (lab, k, col) in zip(yb, items):
    q = pj[k][r]
    lo95, hi95, lo90, hi90, med = -q['q975'], -q['q025'], -q['q95'], -q['q05'], -q['median']
    bx.plot([lo95, hi95], [yy, yy], color=col, lw=1.6, solid_capstyle='round')
    bx.plot([lo90, hi90], [yy, yy], color=col, lw=5, solid_capstyle='round', alpha=0.9)
    bx.plot([med], [yy], 'o', ms=6, color='white', mec=col, mew=1.6, zorder=3)
    bx.text(hi95 + 12, yy, f'{lo95:.0f} to {hi95:.0f}'.replace('-', '\u2212'), va='center', fontsize=7, color=TXT2)
bx.text(4, yb.max() + 0.55, 'net gain ← → net loss', fontsize=7.5, color=TXT2, ha='center')
bx.set_yticks(yb)
bx.set_yticklabels([i[0] for i in items], color=TXT)
bx.set_ylim(-0.6, yb.max() + 0.8)
bx.set_xlim(-140, 640)
bx.set_xlabel('El Niño-driven loss, 2020–2099 (US$ trillion; SSP2-4.5, 2% discounting)')
bx.grid(axis='x', color=GRID, lw=0.8)
bx.set_axisbelow(True)
bx.plot([], [], color=TXT2, lw=5, label='90% range')
bx.plot([], [], color=TXT2, lw=1.6, label='95% range')
bx.plot([], [], 'o', ms=6, color='white', mec=TXT2, mew=1.6, label='median')
bx.legend(loc='upper center', bbox_to_anchor=(0.4, -0.2), ncol=3, frameon=False, fontsize=7)
bx.set_title('b', loc='left', fontweight='bold', color=TXT)
fig.tight_layout()
fig.savefig(O + 'ed8_calibrated_projection.png')
plt.close(fig)
print('ok')
