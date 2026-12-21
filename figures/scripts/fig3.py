"""Fig. 3 (static PNG, light mode, deviceScaleFactor-equivalent dpi 200). Palette: validated categorical slots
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
    ax.set_ylabel('placebo windows (count)', fontsize=7) if k == 'cm' else None
    ax.tick_params(axis='y', labelsize=6.5)
fig.text(
    0.01,
    0.005,
    'Histograms: estimates from placebo climates (CMIP6 pre-industrial control runs; STORM synthetic cyclones). p: raw-estimate simulation-based test. Hurricane panel: power 7–10% (Extended Data Fig. 7).',
    fontsize=6.8,
    color=TXT2,
)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig(O + 'fig_nulls_v3.png')
plt.close(fig)
print('nulls ok')
