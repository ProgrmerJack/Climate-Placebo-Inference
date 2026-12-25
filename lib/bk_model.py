"""Python port of the growth model with which Bilal & Kanzig turn the output response to a temperature shock into the social cost of carbon and the
welfare loss (2_model/*.m of their replication package). Function and variable names follow the original."""

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import minimize, least_squares

RHO, ALPHA, DELTA, Z0 = 0.02, 0.33, 0.08, 1.0
NT, DT, NK = 300, 1.0, 1000
TIMES = np.arange(NT, dtype=float)
WORLD_CONS, GT100, CO2SIZE = (
    0.8 * 198.7e12,
    100e9 * 3.667,
    0.1,
)  # 2024 world consumption, 100 GtC in tCO2, pulse size for global shocks


def steady(Z=Z0):
    s = {'R': RHO + DELTA}
    s['K'] = (ALPHA * Z / s['R']) ** (1 / (1 - ALPHA))
    s['Y'] = Z * s['K'] ** ALPHA
    s['E'] = s['Y'] - DELTA * s['K']
    s['Z'] = Z
    return s


SS = steady()


def pulse():
    """temperature response to 100 GtC, fitted as in SCCparameters.m"""
    y = np.array([0.18, 0.215, 0.2, 0.18, 0.165])
    t = np.array([5.0, 10, 20, 40, 200])
    g = lambda x, t: x[0] * (np.exp(-x[1] * t) - np.exp(-x[2] * t)) + x[3] * (1 - np.exp(-x[4] * t))
    best = min(
        (
            least_squares(
                lambda x: 1e2 * (g(x, t) - y) / np.sqrt(t),
                x0,
                bounds=([0] * 5, [1, 10, 10, 1, 10]),
                xtol=1e-14,
                ftol=1e-14,
                gtol=1e-14,
                max_nfev=20000,
            )
            for x0 in ([0.1, 0.1, 0.1, 0.1, 0.165], [0.1, 0.05, 0.3, 0.16, 0.2], [0.05, 0.02, 0.5, 0.16, 0.3])
        ),
        key=lambda r: r.cost,
    )
    return g(best.x, TIMES), best


def capital_response():
    """cK: response of log capital to a path of log productivity in the linearized model"""
    L = np.array([[RHO, -1.0], [-(1 - ALPHA) * SS['E'] * SS['R'] / SS['K'], 0.0]])
    w, M0 = map(np.real, np.linalg.eig(L))
    best = None
    for o in ([0, 1], [1, 0]):
        D1 = w[o][0]
        M = np.linalg.inv(M0[:, o])
        eK = -M[0, 0] / M[0, 1]
        kap = -(L[0, 0] - eK)
        if D1 > 0:
            best = (D1, M, kap)
    D1, M, kap = best
    Ss = np.array([SS['Y'], SS['E'] * SS['R']])
    t, s = np.meshgrid(TIMES, TIMES, indexing='ij')
    J = np.exp(-D1 * s) * (np.exp((D1 + kap) * np.minimum(s, t)) - 1) / (D1 + kap)
    eS0 = -M[0] / M[0, 1]
    cK = np.exp(-kap * TIMES)[:, None] / SS['K'] * (Ss[0] * np.exp(kap * s) * (s <= t) - (eS0 @ Ss) * J)
    cK[0] = 0
    return cK


CK = capital_response()


def output_matrix(temperature):
    """matrix that turns a damage function into the response of log output, given the temperature response in years 0-10 (continued by an exponential as in the original)"""
    T0 = np.asarray(temperature, float)
    T2 = T0[1:][T0[1:] > 0]
    b = np.mean(np.log(T2)) / np.mean(np.arange(1, len(T0)))
    T = np.r_[T0, np.exp(b * TIMES[len(T0) :])]
    L = np.zeros((NT, NT))
    i, j = np.tril_indices(NT, -1)
    L[i, j] = T[i - j]
    L[np.arange(NT), np.arange(NT)] = 1
    return L + ALPHA * CK @ L


def damage(gdp, temperature, max_year=10):
    """damage function zeta(t) = A exp(-B t)(1 - exp(-C t)) matched to the output response (per cent) given the temperature response, horizons 0-10"""
    y = np.asarray(gdp, float) / 100
    H = output_matrix(temperature)[: max_year + 1]
    shape = lambda q: np.exp(-q[0] * TIMES) * (1 - np.exp(-q[1] * TIMES))
    amp = lambda r: np.clip((r @ y) / max(r @ r, 1e-300), -10, 10)  # bounds on A as in the original

    def obj(q):
        r = H @ shape(q)
        A = amp(r)
        return np.sum((y - A * r) ** 2)  # A enters linearly

    r = min(
        (
            minimize(
                obj,
                x0,
                method='Nelder-Mead',
                bounds=[(0, 5), (0, 5)],
                options={'xatol': 1e-10, 'fatol': 1e-18, 'maxiter': 8000},
            )
            for x0 in ([0.5, 0.01], [0.44, 0.45], [0.2, 0.5], [1, 1])
        ),
        key=lambda r: r.fun,
    )
    A = amp(H @ shape(r.x))
    return A * shape(r.x), (A, *r.x)


def _policy(V, disp, dK):
    dV = np.diff(V) / dK[:-1]
    f = np.r_[dV, 1 / disp[-1]]
    b = np.r_[1 / disp[0], dV]
    Ef, Eb = 1 / f, 1 / b
    sf, sb = disp - Ef, disp - Eb
    If, Ib = sf > 0, sb < 0
    I0 = 1 - If.astype(float) - Ib
    return Ef * If + Eb * Ib + disp * I0, sf, sb


def _step(V, E, sf, sb, dK, lead):
    Sb, Sf = -np.minimum(sb, 0) / dK, np.maximum(sf, 0) / dK
    B = np.zeros((3, NK))
    B[1] = lead + RHO + Sf + Sb
    B[0, 1:] = -Sf[:-1]
    B[2, :-1] = -Sb[1:]
    return solve_banded((1, 1), B, np.log(E) + V * lead)


def household_ss(Z, K, dK, V=None):
    Y = Z * K**ALPHA
    disp = np.maximum(Y - DELTA * K, 1e-4)
    V = np.log(Y) / RHO if V is None else V
    for _ in range(2000):
        E, sf, sb = _policy(V, disp, dK)
        Vn = _step(V, E, sf, sb, dK, 1.0)
        e = np.abs(Vn - V).max()
        V = Vn
        if e <= 1e-8:
            break
    return V, E, disp - E


def interp0(F, grid):
    i = min(max(int(np.argmin(F**2)), 1), len(F) - 2)
    if F[i + 1] > F[i - 1]:
        i -= F[i] > 0
    elif F[i + 1] < F[i - 1]:
        i -= F[i] < 0
    else:
        return 0.5 * grid[i + 1] + 0.5 * grid[i + 2], i + 1, 0.5
    f = -F[i] / (F[i + 1] - F[i])
    return (1 - f) * grid[i] + f * grid[i + 1], i, f


def counterfactual(zeta, TD, scc=False):
    """welfare in the first year (consumption equivalent) for a temperature path; with scc=True the social cost of carbon (temperature path of a pulse)"""
    z = np.array([TD[:t] @ zeta[:t][::-1] if t else 0.0 for t in range(NT)])
    Z = np.exp(z)
    st = steady(Z[-1])
    kmax = 1e-4 + 1.2 * max(st['K'], SS['K'])
    K = np.linspace(1e-4, kmax, NK)
    dK = np.diff(K)
    dK = np.r_[dK, dK[-1]]
    V, E, sav = household_ss(Z[-1], K, dK)
    Vt = V
    for t in range(NT - 2, -1, -1):
        disp = np.maximum(Z[t] * K**ALPHA - DELTA * K, 1e-4)
        E, sf, sb = _policy(Vt, disp, dK)
        Vt = _step(Vt, E, sf, sb, dK, 1 / DT)
    _, i, f = interp0(SS['K'] - K, K)
    v0 = (1 - f) * Vt[i] + f * Vt[i + 1]
    if not scc:
        return float(np.exp(RHO * (v0 - np.log(SS['E']) / RHO)) - 1), Z
    k, _, _ = interp0(household_ss(Z0, *_grid0())[0] - v0, _grid0()[0])
    return float((SS['K'] - k) / SS['E'] * WORLD_CONS / (CO2SIZE * GT100))


def _grid0():
    K = np.linspace(1e-4, 1e-4 + 1.2 * SS['K'], NK)
    d = np.diff(K)
    return K, np.r_[d, d[-1]]


def warming(T2100=2.0):
    a = 1.1 * T2100
    phi = -np.log(1 - T2100 / a) / (2100 - 2024)
    return a * (1 - np.exp(-phi * TIMES))
