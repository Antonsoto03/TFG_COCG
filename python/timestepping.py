"""Standard alternatives to the contour method for w' = -H w: Crank-Nicolson, an ADI scheme and Lanczos.

They act on the same matrix H as shifted COCG, so that only the treatment of time differs.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.linalg import eigh_tridiagonal
from scipy.linalg.lapack import dgttrf, dgttrs

from options import differences

DAMPED = 2                      # number of initial steps replaced by two implicit half steps each


def crank_nicolson(H, b, T, steps):
    """Crank-Nicolson with Rannacher start-up; CG for the linear systems.  Returns w(T) and the products with H."""
    dt, products = T / steps, 0
    A = (sp.identity(b.size) + dt / 2 * H).tocsr()
    rtol = min(1e-3, 0.1 * (dt / T) ** 3)       # keeps the CG error well below the O(dt^2) time error

    def count(_):
        nonlocal products
        products += 1

    w = b.copy()
    for k in range(steps):
        if k < DAMPED:                          # two implicit Euler steps of size dt / 2: same matrix
            for _ in range(2):
                w, _ = sla.cg(A, w, x0=w, rtol=rtol, callback=count)
        else:
            w, _ = sla.cg(A, 2 * w - A @ w, x0=w, rtol=rtol, callback=count)
    return w, products


def mcs_theta(d):
    return 1 / 3 if d <= 2 else 6 / 13


def mcs_step(w, dt, theta, F0, F, solve):
    """One Modified Craig-Sneyd step (in 't Hout & Welfert 2009).  F0: mixed terms; F[i], solve[i]: direction i."""
    f0, f = F0(w), [Fi(w) for Fi in F]
    total = f0 + sum(f)

    def sweep(y):
        for fi, s in zip(f, solve):
            y = s(y - theta * dt * fi)
        return y

    y0 = w + dt * total
    y = sweep(y0)
    g0 = F0(y)
    return sweep(y0 + theta * dt * (g0 - f0) + (0.5 - theta) * dt * (g0 + sum(Fi(y) for Fi in F) - total))


def adi(market, axes):
    """Modified Craig-Sneyd for the operator of `market`; returns run(b, T, steps) -> w(T).

    The first steps are replaced by Douglas half steps with theta = 1, which damps the non-smooth payoff.
    """
    n, d = [g.size for g in axes], len(axes)
    N, theta, a, D = int(np.prod(n)), mcs_theta(d), market.a, differences(axes)
    mixed = sum((a[i, j] * D[i, j] for i in range(d) for j in range(i + 1, d)), sp.csr_matrix((N, N)))
    lines = [a[i, i] / 2 * D[i, i] - market.c / d * sp.identity(N, format='csr') for i in range(d)]
    F0, F = (lambda w: mixed @ w), [lambda w, L=L: L @ w for L in lines]

    def solver(i, gamma):               # (I - gamma F_i)^{-1}: independent tridiagonal systems along axis i
        h = axes[i][1] - axes[i][0]
        off = np.full(n[i] - 1, -gamma * a[i, i] / 2 / h ** 2)
        lu = dgttrf(off, np.full(n[i], 1 + gamma * (a[i, i] / h ** 2 + market.c / d)), off)[:5]

        def solve(w):
            y = np.moveaxis(w.reshape(n), i, -1)
            x = dgttrs(*lu, y.reshape(-1, n[i]).T)[0]
            return np.moveaxis(x.T.reshape(y.shape), -1, i).ravel()
        return solve

    def run(b, T, steps):
        dt, w = T / steps, b.copy()
        full, half = [solver(i, theta * dt) for i in range(d)], [solver(i, dt / 2) for i in range(d)]
        for k in range(steps):
            if k >= DAMPED:
                w = mcs_step(w, dt, theta, F0, F, full)
                continue
            for _ in range(2):
                f = [Fi(w) for Fi in F]
                y = w + dt / 2 * (F0(w) + sum(f))
                for fi, s in zip(f, half):
                    y = s(y - dt / 2 * fi)
                w = y
        return w
    return run


def lanczos_exp(H, b, T, k):
    """||b|| V_k exp(-T T_k) e_1; stores the k basis vectors, no reorthogonalisation."""
    V, al, be = np.zeros((k, b.size)), np.zeros(k), np.zeros(k)
    nb = np.linalg.norm(b)
    V[0] = b / nb
    for j in range(k):
        w = H @ V[j]
        al[j] = V[j] @ w
        w -= al[j] * V[j]
        if j:
            w -= be[j - 1] * V[j - 1]
        if j < k - 1:
            be[j] = np.linalg.norm(w)
            V[j + 1] = w / be[j]
    lam, Q = eigh_tridiagonal(al, be[:k - 1])
    return nb * (Q @ (np.exp(-T * lam) * Q[0])) @ V
