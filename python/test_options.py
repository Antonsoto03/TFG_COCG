import numpy as np
import pytest
import scipy.linalg as sl
import scipy.sparse.linalg as sla

from options import (Market, _derivatives, differences, geometric_put, grid, margrabe, price_and_greeks, relative_bound,
                     setup)
from shifted import exp_action
from timestepping import adi, crank_nicolson, lanczos_exp, mcs_step, mcs_theta

TWO = Market(0.03, [0.2, 0.3], [[1, 0.5], [0.5, 1]])
THREE = Market(0.03, [0.2, 0.3, 0.25], [[1, .5, .2], [.5, 1, -.3], [.2, -.3, 1]])
exchange = lambda S: np.maximum(S[0] - S[1], 0)
basket = lambda S: np.maximum(sum(S) / 3 - 100, 0)


def price(mk, S, payoff, T, n, width):
    ax = grid([s / width for s in S], [s * width for s in S], n)
    H, b, gauge = setup(mk, ax, payoff)
    w = exp_action(H, b, T, lower=mk.c).w[0]
    return (w * gauge).reshape([n] * len(S))[(n // 2,) * len(S)]


def test_exchange_option_converges_to_margrabe():
    mk = TWO
    e = [price(mk, [100, 100], exchange, 1.0, n, 5.0) - margrabe(100, 100, 1.0, mk)
         for n in (79, 159)]
    assert 3.7 < e[0] / e[1] < 4.3 and abs(e[1]) < 0.002


def test_three_asset_geometric_put():
    mk = THREE
    p = price(mk, [100] * 3, lambda S: np.maximum(100 - np.cbrt(S[0] * S[1] * S[2]), 0), 1.0, 39, 4.0)
    assert abs(p - geometric_put([100] * 3, 100, 1.0, mk)) < 0.1


def test_time_stepping_is_second_order_and_agrees():
    ax = grid([62.5] * 3, [160] * 3, 11)
    H, b, _ = setup(THREE, ax, basket)
    ref, nb = sla.expm_multiply(-H, b), np.linalg.norm(b)
    for f in (lambda m: adi(THREE, ax)(b, 1.0, m), lambda m: crank_nicolson(H, b, 1.0, m)[0]):
        e = [np.linalg.norm(f(m) - ref) / nb for m in (40, 80)]
        assert e[1] < 1e-4 and 3.3 < e[0] / e[1] < 5
    assert np.linalg.norm(lanczos_exp(H, b, 1.0, 45) - ref) < 1e-9 * nb


@pytest.mark.parametrize('d', [2, 3])
def test_adi_parameter_is_stable_for_random_correlations(d):
    """|amplification| <= 1 on random Fourier modes of the finite-difference operator."""
    g, worst = np.random.default_rng(0), 0
    for _ in range(300):
        B = g.standard_normal((d, 1 + d)) * [1] + 3 * g.standard_normal((d, 1 + d)) * (np.arange(1 + d) == 0)
        a = B @ B.T
        a /= np.sqrt(np.outer(np.diag(a), np.diag(a)))
        xi, k = g.uniform(0, np.pi, (d, 2000)), 10 ** g.uniform(-2, 5, 2000)
        z = [-2 * k * np.sin(x / 2) ** 2 for x in xi]
        z0 = -k * sum(a[i, j] * np.sin(xi[i]) * np.sin(xi[j]) for i in range(d) for j in range(i + 1, d))
        th = mcs_theta(d)
        R = mcs_step(np.ones(2000), 1.0, th, lambda w: z0 * w, [lambda w, q=q: q * w for q in z],
                     [lambda w, q=q: w / (1 - th * q) for q in z])
        worst = max(worst, abs(R).max())
    assert worst <= 1 + 1e-9


def test_greeks_are_the_derivatives_of_the_discrete_price():
    ax = grid([62.5] * 3, [160] * 3, 11)
    G = price_and_greeks(THREE, ax, basket, 0.5, tol=1e-11)

    def P(r=0.0, s=(0, 0, 0), c=(0, 0, 0), T=0.5):
        C = THREE.corr + np.array([[0, c[0], c[1]], [c[0], 0, c[2]], [c[1], c[2], 0]])
        return price_and_greeks(Market(THREE.r + r, THREE.sigma + s, C), ax, basket, T, tol=1e-11)['price']

    e, I = 1e-4, np.eye(3)
    fd = lambda f: (f(e) - f(-e)) / (2 * e)
    ref = {'r': fd(lambda q: P(r=q)), 'theta': fd(lambda q: P(T=0.5 + q))}
    ref.update({f'sigma{k + 1}': fd(lambda q: P(s=q * I[k])) for k in range(3)})
    ref.update({f'rho{ij}': fd(lambda q: P(c=q * I[k])) for k, ij in enumerate(('12', '13', '23'))})
    for name, value in ref.items():
        assert abs(G[name] - value) < 1e-5 * max(1, abs(value)), name


def test_greeks_converge_to_margrabe_with_order_two():
    S, e, I = np.array([100.0, 100.0]), 1e-4, np.eye(2)
    fd = lambda f: (f(e) - f(-e)) / (2 * e)

    def exact(S=S, T=1.0, s=(0, 0), c=0):
        return margrabe(*S, T, Market(TWO.r, TWO.sigma + s, [[1, .5 + c], [.5 + c, 1]]))

    ref = {'delta': [fd(lambda q: exact(S + 100 * q * I[k])) / 100 for k in (0, 1)],
           'gamma': [(exact(S + .05 * I[k]) - 2 * exact() + exact(S - .05 * I[k])) / .05 ** 2 for k in (0, 1)],
           'theta': fd(lambda q: exact(T=1 + q)), 'rho12': fd(lambda q: exact(c=q)), 'r': 0,
           'sigma1': fd(lambda q: exact(s=q * I[0])), 'sigma2': fd(lambda q: exact(s=q * I[1]))}
    coarse, fine = (price_and_greeks(TWO, grid(S / 5, S * 5, n), exchange, 1.0) for n in (79, 159))
    for name, value in ref.items():
        ratio = np.max(abs(coarse[name] - np.array(value))) / np.max(abs(fine[name] - np.array(value)))
        assert 3.5 < ratio < 5.5, name


# ---------------------------------------------------------------- error bounds of the sensitivities

def random_market(g, d, r=0.03):
    C = np.cov(g.standard_normal((d, 3 * d)))
    return Market(r, g.uniform(0.1, 0.5, d), C / np.sqrt(np.outer(np.diag(C), np.diag(C))))


def form(a, D):
    """Dense matrix of -(1/2) sum a_ij d_ij."""
    return -sum(a[i, j] * (0.5 if i == j else 1.0) * M for (i, j), M in D.items()).toarray()


def exact_outputs(mk, ax, payoff, T):
    """Outputs of price_and_greeks from a dense eigendecomposition (Daletskii-Krein formula for the derivatives)."""
    n = [g.size for g in ax]
    mid = tuple(m // 2 for m in n)
    s, D = np.ravel_multi_index(mid, n), differences(ax)
    H, b, gauge = setup(mk, ax, payoff)
    lam, Q = np.linalg.eigh(H.toarray())
    f = np.exp(-T * lam)
    w, v = Q @ (f * (Q.T @ b)), Q @ (f * Q[s])
    x = T * np.subtract.outer(lam, lam) / 2
    divided = -T * np.exp(-T * np.add.outer(lam, lam) / 2 + abs(x)) * np.where(
        abs(x) < 1e-8, 1.0, -np.expm1(-2 * abs(x)) / np.maximum(2 * abs(x), 1e-300))
    M = Q @ (np.outer(Q[s], Q.T @ b) * divided) @ Q.T
    off = [(q - g.mean()).ravel() for q, g in zip(np.meshgrid(*ax, indexing='ij'), ax)]
    u, spot = (gauge * w).reshape(n), np.exp([g[k] for g, k in zip(ax, mid)])
    out = {'price': u[mid], 'theta': -gauge[s] * (H @ w)[s], 'delta': [], 'gamma': []}
    for i, g in enumerate(ax):
        h, line = g[1] - g[0], u[tuple(slice(None) if k == i else m for k, m in enumerate(mid))]
        lo, up = line[mid[i] - 1], line[mid[i] + 1]
        ux = (up - lo) / (2 * h)
        out['delta'].append(ux / spot[i])
        out['gamma'].append(((up - 2 * u[mid] + lo) / h ** 2 - ux) / spot[i] ** 2)
    for name, (da, dtheta, dc) in _derivatives(mk).items():
        dH, o = form(da, D) + dc * np.eye(b.size), sum(t * q for t, q in zip(dtheta, off))
        out[name] = gauge[s] * ((M * dH).sum() - v @ (o * b) + o[s] * w[s])
    return out


@pytest.mark.parametrize('d, n', [(2, 5), (2, 14), (3, 6)])
def test_relative_bound_does_not_depend_on_the_grid(d, n):
    """The spectrum of (G, E) lies in [-gamma, gamma], also for unequal spacings and strong correlations."""
    g = np.random.default_rng(d + n)
    for _ in range(4):
        mk = random_market(g, d)
        D = differences(grid(np.full(d, 50.0), g.uniform(80, 900, d), n))
        E = form(mk.a, D)
        for name, (da, _, _) in _derivatives(mk).items():
            ratio = abs(sl.eigh(form(da, D), E, eigvals_only=True)).max()
            assert ratio <= relative_bound(da, mk.a) * (1 + 1e-9), name


@pytest.mark.parametrize('d, n, seed', [(2, 15, 0), (2, 15, 1), (2, 21, 2), (3, 7, 3), (3, 7, 4)])
def test_error_bounds_hold_for_every_output(d, n, seed):
    """Loose tolerances test the Krylov part; N = 5 and 8 nodes, with a tight tolerance, the quadrature part."""
    g = np.random.default_rng(seed)
    mk, T = random_market(g, d), g.uniform(0.2, 2)
    ax = grid(np.full(d, 100 / g.uniform(1.5, 5)), 100 * g.uniform(1.5, 5, d), n)
    payoff = exchange if d == 2 else basket
    ref = exact_outputs(mk, ax, payoff, T)
    for kw in (dict(tol=1e-1), dict(tol=1e-3), dict(tol=1e-6), dict(tol=1e-9), dict(tol=1e-11, N=5), dict(tol=1e-11, N=8)):
        out = price_and_greeks(mk, ax, payoff, T, **kw)
        assert set(ref) == set(out['error'])
        for name, value in ref.items():
            assert np.all(abs(out[name] - np.array(value)) <= out['error'][name]), (name, kw)
    assert all(np.max(price_and_greeks(mk, ax, payoff, T, tol=1e-10)['error'][k]) < 1e-3 for k in ref)
