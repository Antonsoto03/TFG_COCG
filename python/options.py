"""Black-Scholes in d correlated assets as w' = -H w with H real symmetric positive definite.

With x_i = log S_i, a_ij = rho_ij sigma_i sigma_j and m_i = r - a_ii / 2, the price satisfies
u_tau = (1/2) sum a_ij u_ij + sum m_i u_i - r u.  Writing u = e^{theta . x} w with theta = -a^{-1} m removes the
first-order terms:  w_tau = (1/2) sum a_ij w_ij - c w,  c = r + m . a^{-1} m / 2.
"""
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh
from scipy.special import ndtr

from shifted import exp_action, quadrature_bound, resolvent


@dataclass
class Market:
    r: float
    sigma: np.ndarray
    corr: np.ndarray

    def __post_init__(self):
        self.sigma, self.corr = np.asarray(self.sigma, float), np.asarray(self.corr, float)
        self.a = self.corr * np.outer(self.sigma, self.sigma)
        self.m = self.r - np.diag(self.a) / 2
        self.theta = -np.linalg.solve(self.a, self.m)
        self.c = self.r - self.m @ self.theta / 2


def grid(low, high, n):
    """n interior nodes per axis in log-price; the boundary nodes (Dirichlet) are left out."""
    return [np.linspace(np.log(l), np.log(u), n + 2)[1:-1] for l, u in zip(low, high)]


def differences(axes):
    """Matrices D[i, j], i <= j, of the central differences for d_ij with zero Dirichlet data (all symmetric)."""
    d, n = len(axes), [g.size for g in axes]
    h = [g[1] - g[0] for g in axes]

    def kron(parts):
        M = sp.identity(1, format='csr')
        for k in range(d):
            M = sp.kron(M, parts.get(k, sp.identity(n[k])), format='csr')
        return M

    D2 = [sp.diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(m, m)) / e ** 2 for m, e in zip(n, h)]
    D1 = [sp.diags([-1.0, 1.0], [-1, 1], shape=(m, m)) / (2 * e) for m, e in zip(n, h)]
    return {(i, j): kron({i: D2[i]} if i == j else {i: D1[i], j: D1[j]}) for i in range(d) for j in range(i, d)}


def operator(market, axes):
    """Second-order finite differences for H = -(1/2) sum a_ij d_ij + c.  H is symmetric and H >= c I."""
    H = market.c * sp.identity(int(np.prod([g.size for g in axes])), format='csr')
    for (i, j), D in differences(axes).items():
        if market.a[i, j]:
            H = H - market.a[i, j] * (0.5 if i == j else 1.0) * D
    return H.tocsr()


def setup(market, axes, payoff):
    """H, initial vector b = e^{-theta.(x - x_mid)} payoff(S), and the factor that maps w back to prices."""
    X = np.meshgrid(*axes, indexing='ij')
    gauge = np.exp(sum(t * (x - g.mean()) for t, x, g in zip(market.theta, X, axes))).ravel()
    return operator(market, axes), payoff([np.exp(x) for x in X]).ravel() / gauge, gauge


def margrabe(S1, S2, T, market):
    """Closed-form price of the option to exchange asset 2 for asset 1, payoff max(S1 - S2, 0)."""
    v = np.sqrt((market.a[0, 0] + market.a[1, 1] - 2 * market.a[0, 1]) * T)
    d1 = np.log(S1 / S2) / v + v / 2
    return S1 * ndtr(d1) - S2 * ndtr(d1 - v)


def geometric_put(S, K, T, market):
    """Closed-form price of the put on the geometric mean of the assets."""
    d = len(S)
    g, v = np.log(S).mean() + market.m.mean() * T, np.sqrt(market.a.sum() * T) / d
    q = (np.log(K) - g) / v
    return np.exp(-market.r * T) * (K * ndtr(q) - np.exp(g + v * v / 2) * ndtr(q - v))


# ---------------------------------------------------------------- sensitivities

def _derivatives(market):
    """d(a), d(theta), d(c) with respect to r, each sigma_k and each correlation rho_ij."""
    d, s = market.sigma.size, market.sigma
    da = {'r': np.zeros((d, d))}
    for k in range(d):
        e = np.eye(d)[k]
        da[f'sigma{k + 1}'] = market.corr * (np.outer(e, s) + np.outer(s, e))
    for i in range(d):
        for j in range(i + 1, d):
            E = np.zeros((d, d))
            E[i, j] = E[j, i] = s[i] * s[j]
            da[f'rho{i + 1}{j + 1}'] = E
    out = {}
    for name, D in da.items():
        dr = float(name == 'r')
        dm = dr - np.diag(D) / 2
        dtheta = -np.linalg.solve(market.a, dm + D @ market.theta)
        out[name] = D, dtheta, dr - (dm @ market.theta + market.m @ dtheta) / 2
    return out


def relative_bound(da, a):
    """gamma = max |eigenvalue of a^{-1} da|, so that  |u^T G v| <= gamma ||u||_E ||v||_E  on every grid.

    E and G are the matrices of -(1/2) sum a_ij d_ij and -(1/2) sum da_ij d_ij, and ||v||_E^2 = v^H E v.  Reason:
    the matrix of a positive semidefinite `a` is positive semidefinite, and gamma a +- da are such matrices.
    """
    return abs(eigh(da, a, eigvals_only=True)).max()


def price_and_greeks(market, axes, payoff, T, tol=1e-8, N=None):
    """Price at the central node and its sensitivities, from two shifted COCG runs.

    With P = g_s e_s^T w and w = Re sum_j c_j (z_j I + H)^{-1} b, the symmetry of z_j I + H gives
        e_s^T dw = -Re sum_j c_j y_j^T dH x_j + v^T db,   (z_j I + H) y_j = e_s,   v = Re sum_j c_j y_j,
    without conjugation.  The second run, for the y_j, serves every parameter of the model.  Delta, gamma and
    theta come from the first run alone.  The parameter sensitivities are the exact derivatives of the discrete
    price, up to solver errors.

    out['error'] bounds the distance of every output to its exact semidiscrete value (Krylov error of both runs
    plus contour quadrature).  It needs market.c >= 0 and leaves out rounding errors and the error of the spatial
    grid, which is usually the largest one.
    """
    n = [g.size for g in axes]
    mid = [m // 2 for m in n]
    s = np.ravel_multi_index(mid, n)
    H, b, gauge = setup(market, axes, payoff)
    e = np.zeros(b.size)
    e[s] = 1
    X = exp_action(H, b, T, tol=tol, lower=market.c, N=N)
    Y = exp_action(H, e, T, tol=tol, lower=market.c, N=N)
    c, w, v = X.weights[0], X.w[0], Y.w[0]
    u = (gauge * w).reshape(n)
    spot = np.exp([g[k] for g, k in zip(axes, mid)])
    out = {'price': u[tuple(mid)], 'theta': -gauge[s] * (H[s] @ w).item(), 'iterations': (X.iterations, Y.iterations)}

    nb, (eta, kappa), q = np.linalg.norm(b), resolvent(X.z, market.c), quadrature_bound(T, X.nodes, market.c)
    ac, rx, ry = abs(c), X.residuals, Y.residuals
    y2 = np.linalg.norm(Y.x, axis=1)
    werr = X.bound[0] + q[0] * nb                                           # ||w - w_exact||_2
    at_mid = min(X.bound[0], ac @ ((y2 + eta * ry) * rx)) + q[0] * nb       # |w_s - exact|, from e_s = (z_j I + H) y_j
    err = {'price': gauge[s] * at_mid, 'theta': gauge[s] * np.sqrt(H[s].multiply(H[s]).sum()) * werr,
           'delta': [], 'gamma': []}
    G = gauge.reshape(n)
    delta, gamma = [], []
    for i, g in enumerate(axes):
        h = g[1] - g[0]
        left, right = (tuple(k + side * (i == l) for l, k in enumerate(mid)) for side in (-1, 1))
        lo, up = u[left], u[right]
        ux, uxx = (up - lo) / (2 * h), (up - 2 * u[tuple(mid)] + lo) / h ** 2
        delta.append(ux / spot[i])
        gamma.append((uxx - ux) / spot[i] ** 2)
        err['delta'].append(np.hypot(G[left], G[right]) / (2 * h * spot[i]) * werr)
        coef = [G[right] * (1 / h ** 2 - 1 / (2 * h)), 2 * gauge[s] / h ** 2, G[left] * (1 / h ** 2 + 1 / (2 * h))]
        err['gamma'].append(np.linalg.norm(coef) / spot[i] ** 2 * werr)
    out['delta'], out['gamma'] = np.array(delta), np.array(gamma)
    err['delta'], err['gamma'] = np.array(err['delta']), np.array(err['gamma'])

    xs = X.x.view(float).reshape(len(c), -1, 2)                             # real and imaginary parts, so that
    cy = c[:, None] * Y.x                                                   # D is only applied to real vectors

    def pairing(D):                                                         # Re sum_j c_j y_j^T D x_j
        return sum(q.real @ (D @ x[:, 0]) - q.imag @ (D @ x[:, 1]) for q, x in zip(cy, xs))

    pair = {ij: (0.5 if ij[0] == ij[1] else 1.0) * pairing(D) for ij, D in differences(axes).items()}
    mass = sum((q @ x).real for q, x in zip(cy, X.x))
    offs = [(g - g.mean()).reshape([-1 if k == i else 1 for k in range(len(n))]) for i, g in enumerate(axes)]
    first = [np.sum((v * b).reshape(n) * o) for o in offs]                     # v^T (x_i - mid_i) b
    at_s = np.array([(g - g.mean())[k] for g, k in zip(axes, mid)])

    def energy(norm2, at_rhs, res):                                      # ||x_j||_E, from x^H (z_j I + H) x = x^H (b - r)
        return np.sqrt(np.maximum(at_rhs.real - (X.z.real + market.c) * norm2 ** 2 + norm2 * res, 0))

    x2 = np.linalg.norm(X.x, axis=1)
    xE, yE = energy(x2, X.x.conj() @ b, rx), energy(y2, Y.x[:, s].conj(), ry)
    krylov_E = ac @ (kappa * (ry * xE + yE * rx) + kappa ** 2 * rx * ry)
    krylov_2 = ac @ (eta * (ry * x2 + y2 * rx) + eta ** 2 * rx * ry)
    for name, (da, dtheta, dc) in _derivatives(market).items():
        db = np.linalg.norm(b.reshape(n) * sum(t * o for t, o in zip(dtheta, offs)))
        err[name] = gauge[s] * (relative_bound(da, market.a) * (krylov_E + q[1] * nb) + abs(dc) * (krylov_2 + q[2] * nb)
                                + db * (Y.bound[0] + q[0]) + abs(dtheta @ at_s) * at_mid)
        dw = sum(da[ij] * q for ij, q in pair.items()) - dc * mass - dtheta @ first
        out[name] = gauge[s] * (dw + (dtheta @ at_s) * w[s])
    out['error'] = err
    return out
