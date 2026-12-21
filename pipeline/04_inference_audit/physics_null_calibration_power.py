"""Size of the physics null (each window as pseudo-observed, p vs all OTHER models' windows)
and power by effect multiple (0, 1, 2, 4, 8x; leave-one-window-out vs all windows) for CM (L = S_peru) and BK (h6).
Output results/pi_negctl.json."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT')
    or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import json, numpy as np, pandas as pd
from scipy import stats

OUT = f'{RESULTS}'


def ci(k, n):
    return [
        float(stats.beta.ppf(0.025, k, n - k + 1)) if k > 0 else 0.0,
        float(stats.beta.ppf(0.975, k + 1, n - k)) if k < n else 1.0,
    ]


def negctl(T, models):
    models = np.array(models)
    rej = []
    by = {}
    for j in range(len(T)):
        oth = T[models != models[j]]
        p = (1 + np.sum(np.abs(oth) >= abs(T[j]))) / (len(oth) + 1)
        rej.append(p <= 0.05)
    rej = np.array(rej)
    for m in sorted(set(models)):
        by[m] = float(rej[models == m].mean())
    k = int(rej.sum())
    return {
        'rate': k / len(rej),
        'CI': ci(k, len(rej)),
        'n': len(rej),
        'size_valid': bool(k / len(rej) <= 0.075 and ci(k, len(rej))[1] <= 0.10),
        'by_model_max': float(max(by.values())),
        'by_model_min': float(min(by.values())),
    }


res = {}
# ---------- CM
src = open(f'{ROOT}/pipeline/03_case_studies/callahan_mankin.py').read().split("res = {'gate'")[0]
exec(src)
mods = [m for m, _, _ in wins]
A = []
for m, e, c in wins:
    X = design(e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd)
    A.append(X @ np.linalg.solve(X.T @ X, cL))
A = np.array(A)
T0 = A @ yd
res['CM'] = {'negctl': negctl(T0, mods)}
Lo = cL @ np.linalg.lstsq(design(E0, C0), yd, rcond=None)[0]
X0 = design(E0, C0)
b0 = np.linalg.lstsq(X0, yd, rcond=None)[0]
pub = np.where([nm.startswith('e') for nm in names], b0, 0.0)
pub *= Lo / (pub @ cL)
rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 41])))
idx = rng.choice(len(wins), 100, replace=False)
pw = {}
for mult in (0, 1, 2, 4, 8):
    rej = []
    for j in idx:
        m, e, c = wins[j]
        ypl = yd + design(e / e.std(ddof=1) * obsE_sd, c / c.std(ddof=1) * obsC_sd) @ (pub * mult)
        T = A @ ypl
        rej.append((1 + np.sum(np.abs(np.delete(T, j)) >= abs(T[j]))) / len(T) <= 0.05)
    pw[f'{mult}x'] = float(np.mean(rej))
res['CM']['power_by_multiple'] = pw
print('CM', res['CM'], flush=True)
# ---------- BK
src = open(f'{ROOT}/pipeline/03_case_studies/bilal_kanzig.py').read().split("res = {'gate'")[0]
exec(src)
mods = [m for m, _ in wins]
sh = [s / s.std(ddof=1) * obs_sd for _, s in wins]
T0 = np.array([lp(s, ly0, hs=(6,))[0, 0] for s in sh])
res['BK'] = {'negctl': negctl(T0, mods)}
irf = pd.read_csv(f'{RAW}/bilal_kanzig/gshock_tsS.tab', sep='\t').blnrgdppc_world_pwt.values
rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([20261215, 41])))
idx = rng.choice(len(wins), 100, replace=False)
pw = {}
for mult in (0, 1, 2, 4, 8):
    rej = []
    for j in idx:
        tr = sh[j]
        lyp = ly0 + np.array([sum(mult * irf[min(t - tau, 10)] * tr[tau] for tau in range(t + 1)) for t in range(60)])
        T = np.array([lp(s, lyp, hs=(6,))[0, 0] for s in sh])
        rej.append((1 + np.sum(np.abs(np.delete(T, j)) >= abs(T[j]))) / len(T) <= 0.05)
    pw[f'{mult}x'] = float(np.mean(rej))
    print('BK power', mult, pw[f'{mult}x'], flush=True)
res['BK']['power_by_multiple'] = pw
print('BK', res['BK'], flush=True)
json.dump(res, open(f'{OUT}/pi_negctl.json', 'w'), indent=1)
