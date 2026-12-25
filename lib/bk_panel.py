"""Bilal & Kanzig's country-panel local projections on a global temperature shock (port of s03S/s03L_lp_panel_globalshock.do, xtscc with fixed
effects and Driscoll-Kraay lag 4), written so that many placebo shocks can be evaluated: the shock is common to all countries, so all
other regressors are partialled out once and the rest works on year-by-year sums."""

import numpy as np, pandas as pd

WARS = (*range(1914, 1919), *range(1939, 1946))  # years of the two world wars
# The study reports the social cost of carbon in 2024 dollars, the conventional estimates (US$185, 5-95% range 44-413; Rennert et al. 2022) and the synthesis of
# the literature (Moore et al. 2024) are in 2020 dollars. Wherever a script or a result key says 185 (44, 413), it means dollars of 2020 and uses 185 * USD2020
# in the study's growth model. US GDP deflator 2024 / 2020: 119.03 / 100 (World Bank, NY.GDP.DEFL.ZS).
USD2020 = 1.19


def output_effect(s, irf, lags):
    """output path that follows the global temperature shocks s if output responds as published (irf, years 0-10, last value kept). Successive shocks are
    correlated, and the study's regressions control for the last shocks, so their coefficients give the response to the part of a shock that these do not
    predict, the later shocks it brings included. The response is therefore applied to that part (residual of s on its own last values, as many as the
    regression holds fixed); applied to the whole of each shock, the persistence would count twice."""
    s = np.nan_to_num(np.asarray(s, float))
    n = len(s)
    X = np.column_stack([np.ones(n)] + [np.r_[np.zeros(k), s[: n - k]] for k in range(1, lags + 1)])
    u = s - X @ np.linalg.lstsq(X, s, rcond=None)[0]
    return np.convolve(u, np.asarray(irf, float)[np.minimum(np.arange(n), 10)])[:n]


class Panel:
    def __init__(self, path, sample, irf):
        """sample 'S': PWT 1960-2019, two lags; 'L': Barro-Ursua 1860-2019, four lags. irf: published response, horizons 0-10, used to remove the effect."""
        S = sample == 'S'
        self.P = 2 if S else 4
        self.y0, self.y1 = (1960, 2019) if S else (1860, 2019)
        self.years = np.arange(self.y0, self.y1 + 1)
        self.nT = len(self.years)
        self.irf = np.asarray(irf, float)
        self.skip = ()  # years left out as years of the shock
        d = pd.read_stata(path, convert_categoricals=False)
        d['year'] = d.year.astype(int)
        v, w = ('lnrgdppc_pwt', 'lnrgdppc_world_pwt') if S else ('lnrgdppc_bud', 'lnrgdppc_world_bud')
        extra = (
            {'dpoil': ('lnpoil_wti', 1), 'bond': ('treasury1y', 0)}
            if S
            else {'dcom': ('lnpcom', 1), 'bond': ('treasury10y', 0)}
        )
        first = (
            self.y0 if S else self.y0 - 1
        )  # the 1960 sample is cut before differences are formed, the 1860 sample after the world and price series
        full = pd.Index(range(self.y0 - 1, self.y1 + 1), name='year')
        g = {c: x.set_index('year') for c, x in d.groupby('country_code_en')}
        self.c = sorted(g)
        mat = lambda k, lo: np.array(
            [g[c][k].reindex(full).where(full >= lo).values.astype(float) for c in self.c]
        ).T  # year x country, with one year before the sample
        dif = lambda M: np.vstack([np.full(M.shape[1], np.nan), np.diff(M, axis=0)])
        self.Y0 = mat(v, first)
        self.W = mat(w, first)
        self.other = [(dif(mat(k, first)) if df else mat(k, self.y0))[1:] for k, df in extra.values()]
        self.rec = mat('recessiondates', self.y0)[1:]
        sr = np.array([g[c].subregion_en.iloc[0] for c in self.c])
        self.sub = pd.get_dummies(pd.Series(sr)).values.astype(float)
        sc = ('gtmp_bkly_aw' if S else 'gtmp_noaa_aw') + '_dtfe2s'
        self.shock = d.groupby('year')[sc].first().reindex(self.years).values.astype(float)

    def lag(self, M, k):
        o = np.full_like(M, np.nan)
        if k >= 0:
            o[k:] = M[: len(M) - k]
        else:
            o[:k] = M[-k:]
        return o

    def effect(self, s):
        return output_effect(s, self.irf, self.P)  # output data are 100 x log

    def prepare(self, h, m=0.0):
        """partial out everything except the shock for horizon h, with m times the published effect removed from country and world output"""
        P = self.P
        e = m * self.effect(self.shock) if m else np.zeros(self.nT)
        Yf = self.Y0.copy()
        Yf[1:] -= e[:, None]
        Y = Yf[1:]
        W = self.W.copy()
        W[1:] -= e[:, None]
        dY = np.diff(Yf, axis=0)
        dW = np.diff(W, axis=0)
        dep = self.lag(Y, -h) - self.lag(Y, 1)
        tr = np.arange(1, self.nT + 1.0)[:, None]
        Z = (
            [self.lag(dY, k) for k in range(1, P + 1)]
            + [self.lag(self.rec, k) for k in range(P + 1)]
            + [self.lag(x, k) for x in [dW] + self.other for k in range(1, P + 1)]
            + [tr * self.sub[:, j][None, :] for j in range(self.sub.shape[1])]
        )
        ok = np.isfinite(dep) & np.all([np.isfinite(z) for z in Z], 0)
        ok[:P] = False
        ok[np.isin(self.y0 + np.arange(self.nT), self.skip)] = False
        t, c = np.where(ok)
        D = np.zeros((len(t), self.nT))
        D[np.arange(len(t)), t] = 1
        X = np.column_stack([z[ok] for z in Z])
        A = np.column_stack([dep[ok], D, X])
        n = np.bincount(c, minlength=len(self.c))
        mean = np.array([np.bincount(c, weights=a, minlength=len(self.c)) for a in A.T]).T / np.maximum(n, 1)[:, None]
        A = A - mean[c]
        X = A[:, 1 + self.nT :]
        Q, _ = np.linalg.qr(X[:, np.abs(X).sum(0) > 1e-9])
        B = A[:, : 1 + self.nT]
        B = B - Q @ (Q.T @ B)  # country demeaning, then all other regressors
        ys = np.unique(t)
        order = np.argsort(t, kind='stable')
        B = B[order]
        cut = np.searchsorted(t[order], ys)
        G = np.array([b.T @ b for b in np.split(B, cut[1:])])  # one (1+T)x(1+T) cross-product per year
        return {'G': G, 'B': B, 'cut': cut, 'n': len(t), 'T': len(ys), 'k': X.shape[1], 'countries': int((n > 0).sum())}

    def fit(self, pre, s):
        """coefficient on the contemporaneous shock and its Driscoll-Kraay standard error (lag 4)"""
        s = np.asarray(s, float)
        L = np.column_stack([np.r_[np.zeros(k), s[: self.nT - k]] for k in range(self.P + 1)])
        G = pre['G']
        XX = np.einsum('ai,tab,bj->tij', L, G[:, 1:, 1:], L, optimize=True)
        Xy = np.einsum('ai,ta->ti', L, G[:, 1:, 0])
        XXi = np.linalg.inv(XX.sum(0))
        b = XXi @ Xy.sum(0)
        u = Xy - XX @ b
        S = u.T @ u
        for j in range(1, 5):
            g = u[j:].T @ u[:-j]
            S += (1 - j / 5) * (g + g.T)
        q = pre['T'] / (pre['T'] - 1) * (pre['n'] - 1) / (pre['n'] - pre['k'] - self.P - 2)
        V = XXi @ S @ XXi * q
        return float(b[0]), float(np.sqrt(V[0, 0]))

    def fit_many(self, pre, S):
        """fit() for many shock series at once (rows of S); returns an array (series, 2)"""
        S = np.atleast_2d(np.asarray(S, float))
        q, nT, w = self.P + 1, self.nT, len(np.atleast_2d(S))
        L = np.zeros((nT, q, w))
        for k in range(q):
            L[k:, k] = S[:, : nT - k].T
        X = (pre['B'][:, 1:] @ L.reshape(nT, -1)).reshape(-1, q, w)
        sm = lambda a: np.add.reduceat(a, pre['cut'], axis=0)
        Xy = np.stack([sm(X[:, i] * pre['B'][:, [0]]) for i in range(q)], 2)
        XX = np.zeros((len(pre['cut']), w, q, q))
        for i in range(q):
            for j in range(i, q):
                XX[:, :, i, j] = XX[:, :, j, i] = sm(X[:, i] * X[:, j])
        XXi = np.linalg.inv(XX.sum(0))
        b = np.einsum('wij,wj->wi', XXi, Xy.sum(0))
        u = Xy - np.einsum('twij,wj->twi', XX, b)
        V = np.einsum('twi,twj->wij', u, u)
        for j in range(1, 5):
            g = np.einsum('twi,twj->wij', u[j:], u[:-j])
            V += (1 - j / 5) * (g + g.transpose(0, 2, 1))
        c = pre['T'] / (pre['T'] - 1) * (pre['n'] - 1) / (pre['n'] - pre['k'] - self.P - 2)
        v = np.einsum('wi,wij,wj->w', XXi[:, 0], V, XXi[:, 0]) * c
        return np.column_stack([b[:, 0], np.sqrt(v)])
