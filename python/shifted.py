"""Shifted COCG and its use for w' = -H w, w(0) = b, with H real symmetric positive definite.

The solution is written as a contour integral,

    w(t) = (1 / 2 pi i) int e^{zt} (zI + H)^{-1} b dz  ~  Re sum_j c_j(t) x_j,   (z_j I + H) x_j = b,

and all the complex symmetric systems share the Krylov spaces K_k(H, b).  One product with H per iteration
serves every node z_j and every time t.  Shifted COCG: Takayama et al., Phys. Rev. B 73 (2006), 165108.
Contour: Weideman & Trefethen, Math. Comp. 76 (2007), 1341-1356.
"""
from dataclasses import dataclass

import numpy as np
from scipy.linalg.blas import zaxpy, zscal

from csym import _small


@dataclass
class ShiftedResult:
    x: np.ndarray               # x[j] solves (A + shifts[j] I) x[j] = b
    status: str                 # 'converged' | 'maxiter' | 'breakdown-rho' | 'breakdown-pivot'
    iterations: int             # number of products with A
    residuals: np.ndarray       # updated residual norms ||r_k^(j)||_2, one row per k


def shifted_cocg(A, b, shifts, stop, maxiter=None, eps_bd=1e-14):
    """COCG for (A + s_j I) x_j = b, x_0 = 0, with A = A^T as the seed system.

    stop : callable; receives the vector of residual norms ||r_k^(j)||_2 and returns True to finish.
    The residuals are collinear: r_k^(j) = r_k / pi_k^(j), with pi_k^(j) given by a scalar recurrence.
    If A and b are real, the seed recurrence and all products with A stay real.
    """
    s = np.asarray(shifts, complex)
    r = np.array(b, dtype=np.result_type(A.dtype, np.asarray(b).dtype, float))
    maxiter = 10 * r.size if maxiter is None else maxiter
    x = np.zeros((s.size, r.size), complex)
    P = np.tile(r.astype(complex), (s.size, 1))
    p = r.copy()
    pi_old, pi = np.ones_like(s), np.ones_like(s)
    alpha_old, beta_old = 1.0, 0.0
    rho = r @ r
    hist = [np.full(s.size, np.linalg.norm(r))]

    def done(status, k):
        return ShiftedResult(x, status, k, np.array(hist))

    if stop(hist[0]):
        return done('converged', 0)
    for k in range(maxiter):
        if _small(rho, r, r, eps_bd):
            return done('breakdown-rho', k)
        q = A @ p
        pivot = p @ q
        if _small(pivot, p, q, eps_bd):
            return done('breakdown-pivot', k)
        alpha = rho / pivot
        pi_new = (1 + alpha * s) * pi + (alpha * beta_old / alpha_old) * (pi - pi_old)
        r -= alpha * q
        rho_new = r @ r
        beta = rho_new / rho
        ratio, rc = pi / pi_new, r.astype(complex)
        for j in range(s.size):                     # in place: x_j += a P_j,  P_j = b P_j + r / pi_j
            zaxpy(P[j], x[j], a=alpha * ratio[j])
            zscal(beta * ratio[j] ** 2, P[j])
            zaxpy(rc, P[j], a=1 / pi_new[j])
        p = r + beta * p
        pi_old, pi, alpha_old, beta_old, rho = pi, pi_new, alpha, beta, rho_new
        hist.append(np.linalg.norm(r) / abs(pi))
        if stop(hist[-1]):
            return done('converged', k + 1)
    return done('maxiter', maxiter)


def parabola(times, N):
    """Upper-half nodes z_j and weights c[m, j]:  e^{-t_m a} ~ Re sum_j c[m, j] / (z_j + a),  a >= 0.

    Quadrature error of order exp(-2 pi N / sqrt(8 L + 1)) for all t in [t_min, t_max], L = t_max / t_min.
    """
    t = np.atleast_1d(np.asarray(times, float))
    root = np.sqrt(8 * t.max() / t.min() + 1)
    h, mu = root / N, np.pi * N / (4 * root * t.max())
    w = 1j * (np.arange(N) + 0.5) * h + 1
    z = mu * w ** 2
    return z, (2 * h * mu / np.pi) * w * np.exp(np.outer(t, z))


def resolvent(z, lower=0.0):
    """Bounds for (zI + H)^{-1}, H = E + lower I, E >= 0:  ||(zI + H)^{-1} r||_2 <= eta ||r||_2  and
    ||(zI + H)^{-1} r||_E <= kappa ||r||_2, where ||v||_E^2 = v^H E v.  Not valid for z + lower in (-inf, 0]."""
    s = z + lower
    eta = 1 / np.where(s.real >= 0, abs(s), abs(s.imag))
    return eta, 1 / np.sqrt(2 * (abs(s) + s.real))                          # max over m >= 0 of sqrt(m) / |s + m|


def quadrature_bound(t, N, lower=0.0):
    """Bounds for the quadrature error of (1 / 2 pi i) int e^{zt} F(z) dz with the nodes parabola(t, N).

    Returns q[0], q[1], q[2], valid when ||F|| <= eta, kappa^2, eta^2 (see `resolvent`), respectively.  Standard
    argument: the midpoint rule on the whole line, for an integrand analytic in the strip between two shifted
    contours, has error <= sum of M / (exp(2 pi d / h) - 1) over both sides, M = integral of its modulus on the
    line at distance d.  The discarded nodes are added.  The scalar integrals M are evaluated numerically.
    """
    h, mu = 3 / N, np.pi * N / (12 * t)

    def modulus(u):
        w = 1j * u + 1
        z = mu * w ** 2
        eta, kappa = resolvent(z, lower)
        return mu / np.pi * abs(w) * np.exp(z.real * t) * np.array([eta, kappa ** 2, eta ** 2])

    far = np.sqrt(1 + 800 / (mu * t))                                       # beyond this e^{zt} underflows
    u = np.linspace(-far, far, 6001)
    tail = 2 * h * modulus((np.arange(N, max(N, int(far / h)) + 1) + 0.5) * h).sum(axis=1)

    def side(d):                                                            # d > 0 moves towards the spectrum
        return modulus(u + 1j * d).sum(axis=1) * (u[1] - u[0]) / np.expm1(2 * np.pi * abs(d) / h)

    inner = [side(d) for d in np.linspace(0.3, 0.98, 35) if mu * (1 - d) ** 2 + lower > 0]
    outer = [side(-d) for d in np.linspace(0.3, 4, 75)]
    return np.min(inner, axis=0) + np.min(outer, axis=0) + tail


@dataclass
class ExpResult:
    w: np.ndarray               # w[m] ~ exp(-t_m H) b
    iterations: int
    bound: np.ndarray           # Krylov error bound for each t_m (quadrature error not included)
    history: np.ndarray         # the same bound at every iteration, shape (iterations + 1, len(times))
    status: str
    x: np.ndarray               # the node solutions x_j and the weights c[m, j]:  w[m] = Re sum_j c[m, j] x_j
    weights: np.ndarray
    z: np.ndarray               # nodes z_j and final residual norms ||b - (z_j I + H) x_j||_2 (updated, not recomputed)
    residuals: np.ndarray

    @property
    def nodes(self):
        return len(self.x)


def exp_action(H, b, times, tol=1e-8, lower=0.0, N=None, maxiter=None):
    """exp(-t H) b for every t in `times`; H real symmetric, H >= lower I >= 0.

    Stops when  sum_j |c_j(t)| ||r_k^(j)|| / dist(-z_j, [lower, inf))  <= tol ||b||  for all t.  In exact
    arithmetic this quantity bounds the 2-norm error with respect to the quadrature rule.  By default N is
    chosen so that the quadrature error is about tol / 100.

    The Galerkin iterates satisfy x_j = ||b|| V_k (T_k + z_j I)^{-1} e_1, so the result is, up to the quadrature
    error, the Lanczos approximation ||b|| V_k exp(-t T_k) e_1, obtained without storing the basis V_k.
    """
    if N is None:
        ratio = np.max(times) / np.min(times)
        N = int(np.ceil(np.sqrt(8 * ratio + 1) * np.log(100 / tol) / (2 * np.pi)))
    z, c = parabola(times, N)
    weights = abs(c) * resolvent(z, lower)[0]
    nb = np.linalg.norm(b)
    out = shifted_cocg(H, b, z, lambda res: (weights @ res).max() <= tol * nb, maxiter)
    history = out.residuals @ weights.T
    return ExpResult((c @ out.x).real, out.iterations, history[-1], history, out.status, out.x, c, z,
                     out.residuals[-1])
