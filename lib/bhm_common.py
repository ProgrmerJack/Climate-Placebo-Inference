"""BHM (2015) lag models. Spec from MakeExtendedDataFigure2.do:
reg growthWDI L(0/J).(temp temp2 prec prec2) i.year _yi_* _y2_* i.iso_id, cl(iso_id)
Implementation: FWL. Fixed controls Z = year dummies + country dummies + _yi_*/_y2_* + L(0/J) precip terms (observed, fixed across placebos).
Temperature regressors are residualized on Z per placebo; outcome residualized once. CR1 (Stata factor) by country."""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT') or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import numpy as np, pandas as pd
from scipy import stats

I = f'{RAW}/burke_hsiang_miguel/'
D = pd.read_csv(I + 'GrowthClimateDataset.csv').sort_values(['iso', 'year']).reset_index(drop=True)
TR = [c for c in D.columns if c.startswith('_yi_') or c.startswith('_y2_')]
ISOS = sorted(set(D.dropna(subset=['growthWDI', 'UDel_temp_popweight']).iso))


def lagged(df, col, J):
    g = df.groupby('iso')[col]
    return [g.shift(l) for l in range(J + 1)]


class Spec:
    """Holds the estimation sample and residual-maker for lag order J."""

    def __init__(self, J):
        self.J = J
        d = D.copy()
        T = lagged(d, 'UDel_temp_popweight', J)
        P = lagged(d, 'UDel_precip_popweight', J)
        P2 = lagged(d, 'UDel_precip_popweight_2', J)
        # consecutive-year requirement as Stata L. operator (xtset iso_id year): shift by row is valid only if years are consecutive
        ok = d.growthWDI.notna()
        for l in range(J + 1):
            yr = d.groupby('iso').year.shift(l)
            ok &= (d.year - yr == l) & T[l].notna() & P[l].notna() & P2[l].notna()
        ok &= d[TR].notna().all(1)
        self.idx = np.where(ok.values)[0]
        s = d.iloc[self.idx]
        self.iso = s.iso.values
        self.year = s.year.values
        self.y = s.growthWDI.values
        yd = pd.get_dummies(s.year.astype(str), drop_first=True).values.astype(float)
        cd = pd.get_dummies(s.iso, drop_first=False).values.astype(float)
        Z = np.column_stack(
            [cd, yd, s[TR].values.astype(float)] + [p.values[self.idx] for p in P] + [p.values[self.idx] for p in P2]
        )
        Z = Z[:, np.abs(Z).sum(0) > 0]
        Q, R = np.linalg.qr(Z)
        keep = np.abs(np.diag(R)) > 1e-8 * np.abs(np.diag(R)).max()
        self.Q = np.linalg.qr(Z[:, keep])[0]
        self.kZ = int(keep.sum())
        self.res = lambda M: M - self.Q @ (self.Q.T @ M)
        self.yr = self.res(self.y[:, None])[:, 0]
        self.gc = pd.Categorical(self.iso).codes
        self.G = self.gc.max() + 1
        self.N = len(self.y)
        self.K = self.kZ + 2 * (J + 1)
        self.fac = self.G / (self.G - 1) * (self.N - 1) / (self.N - self.K)
        # row positions of each lag in the full panel, for placebo temperature lookup
        self.lagrows = [self.idx - l for l in range(J + 1)]

    def X(self, tempfull):
        """tempfull: array aligned with D rows (temperature per country-year). Returns residualized [T_l, T_l^2] columns."""
        cols = []
        for l in range(self.J + 1):
            t = tempfull[self.lagrows[l]]
            cols += [t, t**2]
        return self.res(np.column_stack(cols))

    def fit(self, tempfull, y=None):
        X = self.X(tempfull)
        yr = self.yr if y is None else self.res(y[:, None])[:, 0]
        XtXi = np.linalg.inv(X.T @ X)
        b = XtXi @ (X.T @ yr)
        e = yr - X @ b
        S = np.zeros((self.G, X.shape[1]))
        np.add.at(S, self.gc, X * e[:, None])
        V = self.fac * XtXi @ (S.T @ S) @ XtXi
        return b, V, X, e

    # linear combinations
    def c_cum(self, Tstar):  # cumulative marginal effect at T*
        c = np.zeros(2 * (self.J + 1))
        c[0::2] = 1
        c[1::2] = 2 * Tstar
        return c

    def R_joint(self):  # sum of linear and sum of quadratic coefficients
        R = np.zeros((2, 2 * (self.J + 1)))
        R[0, 0::2] = 1
        R[1, 1::2] = 1
        return R

    def Ftest(self, b, V, R):
        r = R @ b
        W = r @ np.linalg.solve(R @ V @ R.T, r)
        q = R.shape[0]
        F = W / q
        return F, stats.f.sf(F, q, self.G - 1)

    def ttest(self, b, V, c):
        est = c @ b
        se = np.sqrt(c @ V @ c)
        t = est / se
        return est, se, t, 2 * stats.t.sf(abs(t), self.G - 1)
