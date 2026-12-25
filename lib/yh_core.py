"""Core estimator for the Young & Hsiang (Nature 2024) design.

Model (their scripts/01-prep-lags.do, 02/05 .do; Eq. 8):
  y_{s,t} = sum_{l=-72..240} b_l w_{s,t-l} + state x calendar-month FE + month-of-sample FE
            + state-specific polynomial in time of order K + state x calendar-month linear trends
            + state-specific quadratic in temperature + e
OLS. Same column span as their raw-power polynomial; Legendre basis for numerical stability.
Storm regressors are built from a storm series W[state, month] on the full 1930-2015 grid, so that
placebo storm histories (shifts / permutations) can be swapped in while controls stay fixed.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT') or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import numpy as np, pandas as pd
from numpy.polynomial import legendre

DATA = f'{RAW}/young_hsiang/DATA_hurricane_mortality_temp_month_state_19302015.dta'
LEADS, LAGS = 72, 240


def load():
    d = pd.read_stata(DATA)
    d = d[d.state_abbrev != ''].copy()
    d['stfips'] = d.stfips.astype(int)
    d = d.sort_values(['stfips', 'year', 'month']).reset_index(drop=True)
    d['mi'] = ((d.year - 1930) * 12 + d.month - 1).astype(int)  # month index on 1930-01 .. 2015-12 grid
    states = np.sort(d.stfips.unique())
    NM = 86 * 12
    W = np.zeros((len(states), NM))
    for k, s in enumerate(states):
        ds = d[d.stfips == s]
        W[k, ds.mi.values] = ds.maxs.fillna(0).values
    return d, states, W


def sample_rows(d, leads=LEADS, lags=LAGS):
    """Rows usable by their regression: outcome and temperature present, all leads/lags inside the grid."""
    NM = 86 * 12
    ok = d.tdths_ttpop.notna() & d.tavg.notna() & (d.mi - lags >= 0) & (d.mi + leads <= NM - 1)
    return d[ok].reset_index(drop=True)


def storm_X(ds, states, W, leads=LEADS, lags=LAGS):
    """Columns l = -leads..lags: W[state, mi - l]."""
    si = np.searchsorted(states, ds.stfips.values)
    mi = ds.mi.values
    ls = np.arange(-leads, lags + 1)
    return W[si[:, None], mi[:, None] - ls[None, :]]


def controls(ds, order=8, sm_trend=True, temp=True):
    n = len(ds)
    t = ds.mi.values.astype(float)
    tz = 2 * (t - t.min()) / (t.max() - t.min()) - 1
    st = pd.Categorical(ds.stfips)
    S = st.codes
    ns = len(st.categories)
    cols = []
    sm = pd.Categorical(ds.stfips.astype(str) + '_' + ds.month.astype(int).astype(str)).codes
    D_sm = np.zeros((n, sm.max() + 1))
    D_sm[np.arange(n), sm] = 1
    cols.append(D_sm)
    ms = pd.Categorical(ds.mi).codes
    D_ms = np.zeros((n, ms.max() + 1))
    D_ms[np.arange(n), ms] = 1
    cols.append(D_ms[:, 1:])
    for k in range(1, order + 1):
        c = np.zeros(k + 1)
        c[k] = 1
        P = legendre.legval(tz, c)
        M = np.zeros((n, ns))
        M[np.arange(n), S] = P
        cols.append(M)
    if sm_trend:
        cols.append(D_sm * tz[:, None])
    if temp:
        T = ds.tavg.values
        M1 = np.zeros((n, ns))
        M1[np.arange(n), S] = T
        M2 = np.zeros((n, ns))
        M2[np.arange(n), S] = T**2
        cols += [M1, M2]
    return np.hstack(cols)


class Fit:
    """Residualizes on the controls once; then each storm matrix costs one projection and one solve."""

    def __init__(self, ds, y, Z):
        Q, R = np.linalg.qr(Z, mode='reduced')
        keep = np.abs(np.diag(R)) > 1e-9 * np.abs(np.diag(R)).max()
        if not keep.all():  # drop numerically collinear controls
            Q, _ = np.linalg.qr(Z[:, keep], mode='reduced')
        self.Q = Q
        self.pz = Q.shape[1]
        self.y = y - Q @ (Q.T @ y)
        self.n = len(y)
        self.groups = ds.stfips.values
        self.time = ds.mi.values

    def resid_X(self, X):
        return X - self.Q @ (self.Q.T @ X)

    def solve(self, Xr):
        XtX = Xr.T @ Xr
        b = np.linalg.solve(XtX, Xr.T @ self.y)
        return b, XtX

    def iid_cov(self, Xr, b, XtX):
        e = self.y - Xr @ b
        dof = self.n - self.pz - Xr.shape[1]
        s2 = e @ e / dof
        return s2 * np.linalg.inv(XtX), dof, e


def omega_vec(h, leads=LEADS, k=None):
    """Linear combination selecting sum of lag coefficients 0..h (columns ordered l=-leads..lags)."""
    k = k if k is not None else leads + LAGS + 1
    c = np.zeros(k)
    c[leads : leads + h + 1] = 1
    return c


def cluster_var(c, Xr, e, XtX_inv, groups):
    a = Xr @ (XtX_inv @ c)  # influence weights for c'b
    s = pd.Series(a * e).groupby(groups).sum().values
    G = len(s)
    n, p = Xr.shape
    return (G / (G - 1)) * (s @ s)


def dk_var(c, Xr, e, XtX_inv, time, L):
    a = Xr @ (XtX_inv @ c)
    s = pd.Series(a * e).groupby(time).sum().sort_index().values
    v = s @ s
    for j in range(1, L + 1):
        v += 2 * (1 - j / (L + 1)) * (s[j:] @ s[:-j])
    return v
