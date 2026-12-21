"""Krylov solvers for complex symmetric systems A x = b, A = A^T (not Hermitian).

Everything is written in terms of the bilinear form [x, y] = x^T y (no conjugation).
In NumPy, ``x @ y`` for 1-D arrays is exactly that form; ``np.vdot`` conjugates.
"""
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp


@dataclass
class Result:
    x: np.ndarray
    status: str                 # 'converged' | 'maxiter' | 'breakdown-rho' | 'breakdown-pivot'
    iterations: int
    updated: np.ndarray         # ||r_k|| / ||b||, r_k from the recurrence
    true: np.ndarray = field(default=None)  # ||b - A x_k|| / ||b||, if requested


def _small(value, u, v, eps):
    """Scale-invariant test for [u, v] = value being numerically zero."""
    return abs(value) <= eps * np.linalg.norm(u) * np.linalg.norm(v)


def cocg(A, b, x0=None, tol=1e-8, maxiter=None, M=None, smooth=False,
         record_true=False, eps_bd=1e-14):
    """(Preconditioned) COCG.  One product with A per iteration.

    M : callable r -> M^{-1} r with M complex symmetric, or None.
    smooth : return the QMR-smoothed iterates (Zhou & Walker 1994) instead.
    """
    b = np.asarray(b, complex)
    n = b.size
    maxiter = 10 * n if maxiter is None else maxiter
    M = (lambda v: v) if M is None else M
    x = np.zeros(n, complex) if x0 is None else np.array(x0, complex)
    r = b - A @ x
    nb = np.linalg.norm(b) or 1.0
    s, t, tau2 = x.copy(), r.copy(), np.linalg.norm(r) ** 2     # smoothed iterate/residual

    def current():
        return (s, t) if smooth else (x, r)

    upd, true = [np.linalg.norm(r) / nb], [np.linalg.norm(r) / nb]

    def done(status, k):
        return Result(current()[0], status, k, np.array(upd), np.array(true) if record_true else None)

    if upd[0] <= tol:
        return done('converged', 0)
    z = M(r)
    p = z.copy()
    rho = r @ z
    for k in range(maxiter):
        if _small(rho, r, z, eps_bd):
            return done('breakdown-rho', k)
        q = A @ p
        pivot = p @ q
        if _small(pivot, p, q, eps_bd):
            return done('breakdown-pivot', k)
        alpha = rho / pivot
        x += alpha * p
        r -= alpha * q
        if smooth:
            nr2 = np.linalg.norm(r) ** 2
            if nr2 == 0:
                s, t = x.copy(), r.copy()
            else:
                tau2 = 1 / (1 / tau2 + 1 / nr2)
                eta = tau2 / nr2
                s += eta * (x - s)
                t += eta * (r - t)
        y, res = current()
        upd.append(np.linalg.norm(res) / nb)
        if record_true:
            true.append(np.linalg.norm(b - A @ y) / nb)
        if upd[-1] <= tol:
            return done('converged', k + 1)
        z = M(r)
        rho_new = r @ z
        p = z + (rho_new / rho) * p     # beta_0 is NOT zero in this ordering
        rho = rho_new
    return done('maxiter', maxiter)


def cocr(A, b, x0=None, tol=1e-8, maxiter=None, record_true=False, eps_bd=1e-14):
    """COCR (Sogabe & Zhang 2007).  One product with A per iteration."""
    b = np.asarray(b, complex)
    n = b.size
    maxiter = 10 * n if maxiter is None else maxiter
    x = np.zeros(n, complex) if x0 is None else np.array(x0, complex)
    r = b - A @ x
    nb = np.linalg.norm(b) or 1.0
    upd, true = [np.linalg.norm(r) / nb], [np.linalg.norm(r) / nb]

    def done(status, k):
        return Result(x, status, k, np.array(upd), np.array(true) if record_true else None)

    if upd[0] <= tol:
        return done('converged', 0)
    p, Ar = r.copy(), A @ r
    Ap, rho = Ar.copy(), r @ Ar
    for k in range(maxiter):
        if _small(rho, r, Ar, eps_bd):
            return done('breakdown-rho', k)
        pivot = Ap @ Ap
        if _small(pivot, Ap, Ap, eps_bd):
            return done('breakdown-pivot', k)
        alpha = rho / pivot
        x += alpha * p
        r -= alpha * Ap
        upd.append(np.linalg.norm(r) / nb)
        if record_true:
            true.append(np.linalg.norm(b - A @ x) / nb)
        if upd[-1] <= tol:
            return done('converged', k + 1)
        Ar = A @ r
        rho_new = r @ Ar
        beta = rho_new / rho
        p = r + beta * p
        Ap = Ar + beta * Ap
        rho = rho_new
    return done('maxiter', maxiter)


def cocg_thesis(A, b, tol=1e-8, maxiter=10000):
    """The original cocg.m of the thesis (beta_0 forced to 0), kept for comparison only."""
    x = np.zeros(b.size, complex)
    r = np.array(b, complex)
    p, rho, nb = r.copy(), r @ r, np.linalg.norm(b)
    for k in range(maxiter):
        q = A @ p
        alpha = rho / (p @ q)
        x += alpha * p
        r -= alpha * q
        if np.linalg.norm(r) <= tol * nb:
            return x, k + 1
        rho_new = r @ r
        p = r + (0 if k == 0 else rho_new / rho) * p
        rho = rho_new
    return x, maxiter


# ---------------------------------------------------------------- matrices

def read_mtx(path):
    """Read a coordinate/complex .mtx file literally.

    Returns (A, header_symmetry, both_triangles).  A holds the stored entries only, i.e. the
    header's 'symmetric' is NOT applied.  Files whose header says 'symmetric' although both
    triangles are stored (the YOUNG*C set) get silently altered by standard readers.
    """
    with open(path) as f:
        head = f.readline().lower().split()
        if head[2:4] != ['coordinate', 'complex']:
            raise ValueError('only coordinate complex files are supported')
        line = f.readline()
        while line.startswith('%') or not line.strip():
            line = f.readline()
        m, n, nnz = map(int, line.split())
        a = np.loadtxt(f, ndmin=2)
    if len(a) != nnz:
        raise ValueError('number of entries does not match the header')
    i, j = a[:, 0].astype(int) - 1, a[:, 1].astype(int) - 1
    A = sp.csr_matrix((a[:, 2] + 1j * a[:, 3], (i, j)), shape=(m, n))
    return A, head[4], bool((i < j).any() and (i > j).any())


def header_reading(A):
    """What MATLAB's mmread / SciPy build for a 'symmetric' header: A + A^T - diag(A)."""
    return (A + A.T - sp.diags(A.diagonal())).tocsr()


def asymmetry(A):
    """max |a_ij - a_ji| / max |a_ij|."""
    return abs(A - A.T).max() / abs(A).max()


def diagonal_symmetrizer(A, rtol=1e-10):
    """Find w with diag(w) A symmetric (w_i a_ij = w_j a_ji), or None if there is none."""
    A = sp.csr_matrix(A)
    A.eliminate_zeros()
    T = A.T.tocsr()
    if (abs(A).sign() != abs(T).sign()).nnz:
        return None
    n = A.shape[0]
    w = np.zeros(n, complex)
    for seed in range(n):
        if w[seed]:
            continue
        w[seed], stack = 1, [seed]
        while stack:
            i = stack.pop()
            for k in range(A.indptr[i], A.indptr[i + 1]):
                j = A.indices[k]
                if j != i and not w[j]:
                    w[j] = w[i] * A.data[k] / A[j, i]
                    stack.append(j)
    S = sp.diags(w) @ A
    return w if abs(S - S.T).max() <= rtol * abs(S).max() else None


def symmetrize(A):
    """Return (S, d) with S = D A D^{-1} complex symmetric, D = diag(d); None if impossible."""
    w = diagonal_symmetrizer(A)
    if w is None:
        return None
    d = np.sqrt(w)
    S = (sp.diags(d) @ A @ sp.diags(1 / d)).tocsr()
    return (S + S.T) / 2, d      # averaging only removes rounding noise


def helmholtz(N, k, eps=0.0, layer=0.0, width=0.2):
    """5-point -Laplace u - k^2 (1 + i c(x)) u on the unit square, Dirichlet, N x N interior nodes.

    c = eps + layer * (d/width)^2 inside a boundary strip (d = depth into the strip), c = eps
    elsewhere.  layer = 0 gives constant damping: A = (real symmetric) + (complex) I.
    """
    h = 1 / (N + 1)
    T = sp.diags([-np.ones(N - 1), 2 * np.ones(N), -np.ones(N - 1)], [-1, 0, 1]) / h ** 2
    L = sp.kron(sp.eye(N), T) + sp.kron(T, sp.eye(N))
    g = np.arange(1, N + 1) * h
    depth = np.maximum(0, width - np.minimum(g, 1 - g)) / width
    X, Y = np.meshgrid(depth, depth)
    c = eps + layer * np.maximum(X, Y).ravel() ** 2
    return (L - sp.diags(k ** 2 * (1 + 1j * c))).tocsr()
