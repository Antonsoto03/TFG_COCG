import numpy as np
import pytest
import scipy.sparse.linalg as sla

from options import Market, geometric_put, grid, margrabe, price_and_greeks, setup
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
