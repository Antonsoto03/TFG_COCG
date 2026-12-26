import numpy as np
import pytest
import scipy.linalg as la

from csym import cocg
from options import Market, grid, operator
from shifted import exp_action, parabola, quadrature_bound, resolvent, shifted_cocg

never = lambda res: False


def spd(n=40, seed=0):
    g = np.random.default_rng(seed)
    Q, _ = np.linalg.qr(g.standard_normal((n, n)))
    H = Q @ np.diag(np.linspace(0.5, 60, n)) @ Q.T
    return (H + H.T) / 2, g.standard_normal(n)


@pytest.mark.parametrize('m', [1, 2, 5, 12])
def test_each_shift_reproduces_cocg_on_that_system(m):
    H, b = spd()
    z = np.array([3 + 1j, -10 + 7j, -40 + 20j, 100 + 0j])
    out = shifted_cocg(H, b, z, never, maxiter=m)
    for j, s in enumerate(z):
        A = H + s * np.eye(b.size)
        ref = cocg(A, b, tol=0, maxiter=m)
        assert np.linalg.norm(out.x[j] - ref.x) < 1e-9 * np.linalg.norm(ref.x)
        assert np.isclose(out.residuals[m, j], np.linalg.norm(b - A @ out.x[j]), rtol=1e-6)


def test_complex_symmetric_seed():
    g = np.random.default_rng(3)
    B = g.standard_normal((30, 30)) + 1j * g.standard_normal((30, 30))
    A, b = (B + B.T) / 2 + 12 * np.eye(30), g.standard_normal(30) + 1j * g.standard_normal(30)
    z = np.array([0, 2 - 1j, 5j])
    out = shifted_cocg(A, b, z, lambda r: r.max() < 1e-10)
    assert out.status == 'converged'
    for x, s in zip(out.x, z):
        assert np.linalg.norm(A @ x + s * x - b) < 1e-9


def test_residual_factor_is_a_product_over_ritz_values():
    """pi_k(s) = prod (theta_i + s) / theta_i, theta_i the Ritz values of H: it cannot vanish for non-real s."""
    H, b = spd()
    k, z = 6, np.array([-10 + 7j, -40 + 0.1j])
    V = la.orth(np.array([np.linalg.matrix_power(H / 60, i) @ b for i in range(k)]).T, rcond=1e-14)
    theta = np.linalg.eigvalsh(V.T @ H @ V)
    out = shifted_cocg(H, b, np.append(z, 0), never, maxiter=k)
    factor = out.residuals[k, 2] / out.residuals[k, :2]
    assert np.allclose(factor, [np.prod(abs(theta + s) / theta) for s in z], rtol=1e-6)


@pytest.mark.parametrize('ratio,N', [(1, 12), (4, 24), (12, 40)])
def test_quadrature_is_uniform_on_the_half_line(ratio, N):
    t = np.linspace(1, ratio, 5) * 0.3
    z, c = parabola(t, N)
    a = np.concatenate([[0], np.logspace(-3, 6, 200)])
    err = (c @ (1 / (z[:, None] + a))).real - np.exp(-np.outer(t, a))
    assert abs(err).max() < 1e-9


def test_exp_action_and_its_bound():
    H, b = spd()
    t = [0.05, 0.1, 0.2]
    exact = np.array([la.expm(-s * H) @ b for s in t])
    for tol in (1e-3, 1e-6):
        out = exp_action(H, b, t, N=20, tol=tol, lower=0.5)
        err = np.linalg.norm(out.w - exact, axis=1)
        assert out.status == 'converged'
        assert np.all(err <= out.bound + 1e-11) and np.all(out.bound <= tol * np.linalg.norm(b))


@pytest.mark.parametrize('k', [3, 10, 20])
def test_exp_action_is_the_lanczos_exponential(k):
    H, b = spd()
    V = [b / np.linalg.norm(b)]
    for _ in range(k - 1):
        w = H @ V[-1]
        for _ in range(2):
            w = w - np.array(V).T @ (np.array(V) @ w)
        V.append(w / np.linalg.norm(w))
    V = np.array(V).T
    lanczos = V @ la.expm(-0.1 * V.T @ H @ V) @ (V.T @ b)
    w = exp_action(H, b, 0.1, tol=0, N=14, maxiter=k).w[0]
    assert np.linalg.norm(w - lanczos) < 1e-10 * np.linalg.norm(b)


@pytest.mark.parametrize('rho', [-0.7, 0.0, 0.6])
def test_operator_is_symmetric_and_bounded_below(rho):
    mk = Market(0.03, [0.2, 0.35], [[1, rho], [rho, 1]])
    H = operator(mk, grid([50, 40], [200, 220], 14)).toarray()
    assert np.array_equal(H, H.T)
    assert np.linalg.eigvalsh(H)[0] >= mk.c > 0


@pytest.mark.parametrize('lower', [0.0, 0.05, 3.0])
def test_resolvent_constants_are_the_suprema(lower):
    z = np.array([3 + 4j, -9 + 10j, -20 + 2j, 0.3 + 0.1j])
    m = np.concatenate([[0], np.logspace(-6, 6, 200001)])[:, None]          # spectrum of E = H - lower I
    eta, kappa = resolvent(z, lower)
    R = 1 / abs(z + lower + m)
    assert np.allclose(R.max(axis=0), eta, rtol=1e-6) and np.allclose((np.sqrt(m) * R).max(axis=0), kappa, rtol=1e-6)


@pytest.mark.parametrize('t', [0.1, 1.0, 5.0])
@pytest.mark.parametrize('lower', [0.0, 0.05, 1.0])
@pytest.mark.parametrize('N', [4, 6, 10, 14])
def test_quadrature_bound_holds_and_is_sharp_to_a_factor_ten(t, lower, N):
    """Scalar case, F(z) = 1/(z+a), m/(z+a)^2 and 1/(z+a)^2 with a = lower + m, whose integrals are known."""
    z, c = parabola(t, N)
    m = np.concatenate([[0], np.logspace(-5, 5, 5000) / t])
    a = lower + m
    one, two = ((c[0] / (z + a[:, None]) ** k).sum(axis=1).real for k in (1, 2))
    error = np.array([abs(one - np.exp(-a * t)).max(), (m * abs(two - t * np.exp(-a * t))).max(),
                      abs(two - t * np.exp(-a * t)).max()])
    bound = quadrature_bound(t, N, lower)
    assert np.all(error <= bound) and np.all(bound <= 10 * error)
