"""Krichene et al. 2023 (Nat Commun 14, 7294): data loading and main growth regression, ported to numpy/pandas
from tc_cost (Zenodo 8056520): util/data.py (load_tce_dat_annual_shares, load_hist_gdppc, load_bhm_data,
load_hist_temp), bootstrap/bootstrap.py (get_*_df + iso_numeric inner merge), bootstrap/fit.py
(add_aff_years_to_ds, fitdf_from_ds, compose_formula with glb=True, use_ols=True, use_temp=True).
Main specification: `run_pipeline ols temp`, period 1981-2015, timehorizon L = 8.
"""

import os as _os, sys as _sys  # repository paths (see paths.py)

_sys.path.insert(
    0,
    _os.environ.get('CPI_ROOT') or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..')),
)
from paths import *  # noqa: F401,F403  ROOT, DATA, RAW, DERIVED, PICTRL, RESULTS, FIG, LIB, PIPE
import os, glob
import numpy as np, pandas as pd

KR = f'{RAW}/krichene'
CODE = KR
INPUT = None  # resolved by find_input()

L_COUNTRIES = [
    "AUS",
    "BGD",
    "BHS",
    "BLZ",
    "BRB",
    "CAN",
    "CHN",
    "CUB",
    "DOM",
    "FJI",
    "GTM",
    "HKG",
    "HND",
    "HTI",
    "IND",
    "JAM",
    "JPN",
    "KHM",
    "KOR",
    "LAO",
    "LCA",
    "LKA",
    "MDG",
    "MEX",
    "MMR",
    "MOZ",
    "MUS",
    "NCL",
    "NIC",
    "PHL",
    "PNG",
    "PRI",
    "SLB",
    "THA",
    "TON",
    "TWN",
    "USA",
    "VCT",
    "VNM",
    "VUT",
    "WSM",
]
PERIOD = (1981, 2015)
TC_PERIOD = (1950, 2015)
MAX_TH = 15


def find(name):
    hits = glob.glob(f'{KR}/**/{name}', recursive=True)
    if not hits:
        raise FileNotFoundError(name)
    return hits[0]


def iso_numeric():
    return pd.read_csv(f'{CODE}/data/input/iso_numeric.csv')


def load_aff_shares():
    """year x ISO matrix of annual share of population exposed to >= 34 kn winds (TCE-DAT), 1950-2015."""
    df = pd.read_csv(find('TCE-DAT_historic-exposure_1950-2015.csv')).rename(
        columns={'34kn_pop': 'affected', 'ISO3': 'ISO'}
    )
    df = df.loc[df['affected'] > 0, ['year', 'ISO', 'affected']]
    A = df.groupby(['year', 'ISO']).affected.sum().unstack('ISO')
    A = A.reindex(np.arange(A.index.min(), A.index.max() + 1)).fillna(0)
    pop = pd.read_csv(find('TotalPopulation.csv')).groupby(['year', 'ISO']).last()['pop'].unstack('ISO')
    pop = pop.reindex(index=A.index, columns=A.columns)
    A = A.drop(columns=['IMN'], errors='ignore')
    pop = pop[A.columns]
    assert not (pop == 0).any().any()
    return A / pop


def load_gdppc_ch():
    df = pd.read_csv(find('IHME_GLOBAL_GDP_ESTIMATES_1950_2015.csv'), encoding='latin1')
    df = df.rename(
        columns={" IHME GDP estimate (2005 international dollars) ": 'gdppc', ' Year ': 'year', ' ISO3 ': 'ISO'}
    )[['ISO', 'year', 'gdppc']]
    df['ISO'] = df['ISO'].str.replace(' ', '', regex=False)
    df['gdppc'] = (
        df['gdppc'].astype(str).str.replace(' ', '', regex=False).str.replace(',', '', regex=False).astype(float)
    )
    W = df.set_index(['ISO', 'year']).gdppc.unstack('year')
    W = W.reindex(columns=np.arange(W.columns.min(), W.columns.max() + 1))
    G = np.log(W).diff(axis=1)
    return G.stack().rename('gdppc_ch').reset_index()


def load_bhm_isos():
    df = pd.read_stata(find('GrowthClimateDataset.dta'))
    df = df[[c for c in df.columns if not c.startswith('_')]]
    df = df.rename(
        columns={
            'iso': 'ISO',
            'growthWDI': 'gdppc_ch',
            'UDel_temp_popweight': 'temp',
            'UDel_precip_popweight': 'precip',
            'UDel_precip_popweight_2': 'precip2',
        }
    )
    df = df[['ISO', 'year', 'gdppc_ch', 'temp', 'precip', 'precip2', 'time', 'time2']].dropna(how='any')
    iso = df['ISO'].astype(str).str.replace('ZAR', 'COD').str.replace('ROM', 'ROU')
    return np.unique(iso.values)


def load_temp():
    df = pd.read_csv(find('mean_temperature_gswp3-w5e5.csv')).rename(columns={'iso': 'ISO', 'tasMean_pop': 'temp'})[
        ['year', 'ISO', 'temp']
    ]
    df = df[df['ISO'] != 'KNA'].reset_index(drop=True)
    m = df['ISO'] == 'WSM'
    df.loc[m, 'temp'] = df.loc[m, 'temp'].interpolate(method='linear')
    df['temp'] -= 273.15
    df = df.dropna(subset=['temp'])
    add = []
    for c1, c2 in [('BRB', 'TTO'), ('LCA', 'TTO'), ('TON', 'WSM'), ('HKG', 'VNM')]:
        if not (df['ISO'] == c1).any():
            r = df[df['ISO'] == c2].copy()
            r['ISO'] = c1
            add.append(r)
    df = pd.concat([df] + add)
    keep = np.union1d(L_COUNTRIES, load_bhm_isos())
    return df[df['ISO'].isin(keep)].reset_index(drop=True)


class Panel:
    """Regression sample of the main model (OLS, temp controls, three-way FE), with exposure kept separate so that
    surrogate exposure histories can be inserted. Exposure matrix P: years 1950-2015 x 41 countries."""

    def __init__(self, timehorizon=8):
        self.L = timehorizon
        num = iso_numeric()
        S = load_aff_shares()
        self.P_years = np.arange(TC_PERIOD[0], TC_PERIOD[1] + 1)
        S = S.reindex(self.P_years)
        # bootstrap.py: aff restricted to period[0] - MAX_TIMEHORIZON .. period[1], ISO inner-merged with iso_numeric,
        # then .sel(ISO=L_COUNTRIES)
        assert all(c in S.columns for c in L_COUNTRIES) and all(c in set(num.ISO) for c in L_COUNTRIES)
        self.P = S[L_COUNTRIES].values.copy()  # 66 x 41
        g = load_gdppc_ch()
        g = g[(g.year >= PERIOD[0]) & (g.year <= PERIOD[1])].merge(num, on='ISO', how='inner')
        t = load_temp()
        t = t[(t.year >= PERIOD[0]) & (t.year <= PERIOD[1])].merge(num, on='ISO', how='inner')
        df = g[['year', 'ISO', 'gdppc_ch']].merge(t[['year', 'ISO', 'temp']], on=['year', 'ISO'], how='outer')
        df = df.dropna(subset=['temp'])
        df['temp2'] = df['temp'] ** 2
        df = df.dropna(subset=['gdppc_ch']).sort_values(['ISO', 'year']).reset_index(drop=True)  # patsy NA drop
        self.df = df
        self.n = len(df)
        self.y = df.gdppc_ch.values.astype(float)
        cidx = {c: k for k, c in enumerate(L_COUNTRIES)}
        self.ci = np.array([cidx.get(c, -1) for c in df.ISO])  # -1: non-TC country (aff = 0)
        self.yi = df.year.values - TC_PERIOD[0]  # row index into P for lag 0
        tt = (df.year.values - df.year.values.min() + 1).astype(float)  # "start counting at year 1"
        iso = pd.Categorical(df.ISO)
        yr = pd.Categorical(df.year)
        Di = np.eye(len(iso.categories))[iso.codes]
        Dy = np.eye(len(yr.categories))[yr.codes]
        Z = np.column_stack(
            [np.ones(self.n), Dy, Di, Di * tt[:, None], Di * (tt**2)[:, None], df.temp.values, df.temp2.values]
        )
        U, s, _ = np.linalg.svd(Z, full_matrices=False)
        self.Q = U[:, s > s[0] * 1e-10]  # orthonormal basis of control space
        self.ncountries = len(iso.categories)
        self.ntc = int((self.ci >= 0).sum() // 1)

    def X(self, P=None, L=None):
        """n x (L+1) design of lagged exposure: column l = P[year - l, country] (0 for non-TC countries)."""
        P = self.P if P is None else P
        L = self.L if L is None else L
        out = np.zeros((self.n, L + 1))
        m = self.ci >= 0
        for l in range(L + 1):
            out[m, l] = P[self.yi[m] - l, self.ci[m]]
        return out

    def resid(self, M):
        return M - self.Q @ (self.Q.T @ M)

    def fit(self, P=None, y=None, L=None):
        Xr = self.resid(self.X(P, L))
        yy = self.y if y is None else y
        return np.linalg.lstsq(Xr, yy, rcond=None)[0]

    def influence(self, P, C):
        """A (n x k) with T = A' y: Xr (Xr'Xr)^-1 C. Exact for any y because A lies in the residual space."""
        Xr = self.resid(self.X(P))
        return Xr @ np.linalg.solve(Xr.T @ Xr, C)
