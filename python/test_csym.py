from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as sla

from csym import (asymmetry, cocg, cocg_thesis, cocr, header_reading, helmholtz, read_mtx, symmetrize)

ROOT = Path(__file__).resolve().parent.parent


def problem(n=30, seed=0):
    g = np.random.default_rng(seed)
    B = g.standard_normal((n, n)) + 1j * g.standard_normal((n, n))
    return (B + B.T) / 2 + 8 * np.eye(n), g.standard_normal(n) + 1j * g.standard_normal(n)


def krylov(A, v, m):
    """Orthonormal basis of K_m(A, v): Arnoldi with reorthogonalisation."""
    V = [v / np.linalg.norm(v)]
    for _ in range(m - 1):
        w = A @ V[-1]
        for _ in range(2):
            for u in V:
                w = w - np.vdot(u, w) * u
        V.append(w / np.linalg.norm(w))
    return np.array(V).T


@pytest.mark.parametrize('m', [1, 2, 3, 6])
def test_cocg_is_the_petrov_galerkin_iterate(m):
    """x_m in x0 + K_m and V^T r_m = 0 (transpose, not conjugate transpose)."""
    A, b = problem()
    V = krylov(A, b, m)
    y = np.linalg.solve(V.T @ A @ V, V.T @ b)
    x = cocg(A, b, tol=0, maxiter=m).x
    assert np.linalg.norm(x - V @ y) < 1e-10 * np.linalg.norm(x)


def test_thesis_code_is_cocg_restarted_after_one_step():
    A, b = problem()
    x1 = cocg(A, b, tol=0, maxiter=1).x
    ref = cocg(A, b, x0=x1, tol=0, maxiter=4).x
    old, _ = cocg_thesis(A, b, tol=0, maxiter=5)
    assert np.linalg.norm(old - ref) < 1e-11 * np.linalg.norm(ref)
    assert np.linalg.norm(old - cocg(A, b, tol=0, maxiter=5).x) > 1e-6 * np.linalg.norm(ref)


def test_equals_bicg_with_conjugate_shadow():
    A, b = problem()
    x = np.zeros(30, complex)
    r, rt = b.copy(), b.conj()
    p, pt = r.copy(), rt.copy()
    for _ in range(8):                                   # textbook complex BiCG
        q, rho = A @ p, np.vdot(rt, r)
        a = rho / np.vdot(pt, q)
        x, r, rt = x + a * p, r - a * q, rt - np.conj(a) * (A.conj().T @ pt)
        be = np.vdot(rt, r) / rho
        p, pt = r + be * p, rt + np.conj(be) * pt
    assert np.allclose(x, cocg(A, b, tol=0, maxiter=8).x, rtol=1e-9)


@pytest.mark.parametrize('solver', [cocg, cocr, lambda *a, **k: cocg(*a, smooth=True, **k)])
def test_solvers_converge(solver):
    A, b = problem()
    out = solver(A, b, tol=1e-10)
    assert out.status == 'converged'
    assert np.linalg.norm(b - A @ out.x) < 1e-9 * np.linalg.norm(b)


def test_cocr_residuals_are_A_conjugate_orthogonal():
    A, b = problem()
    R = np.array([b - A @ cocr(A, b, tol=0, maxiter=m).x for m in range(1, 7)] + [b]).T
    G = R.T @ A @ R
    assert abs(G - np.diag(np.diag(G))).max() < 1e-9 * abs(np.diag(G)).max()


def test_breakdowns_are_reported():
    assert cocg(np.eye(2), np.array([1, 1j])).status == 'breakdown-rho'
    assert cocg(np.diag([1.0, -1.0]), np.ones(2)).status == 'breakdown-pivot'


def test_breakdown_test_is_scale_invariant():
    A, b = problem()
    its = {cocg(c * A, b).iterations for c in (1e-12, 1.0, 1e12)}
    assert len(its) == 1


def test_shifted_real_symmetric_case_is_orthogonal_galerkin():
    """Proposition on A = zeta (H + sigma I), real b: COCG = Galerkin in the Hermitian inner product."""
    A = helmholtz(12, 9.0, eps=0.3).toarray()
    b = np.random.default_rng(1).standard_normal(144)
    x_ex = np.linalg.solve(A, b)
    ev = np.linalg.eigvals(A)
    th = np.linspace(0, 2 * np.pi, 20001)
    mu = max((np.exp(1j * t) * ev).real.min() for t in th)
    assert mu > 0
    for m in (2, 5, 10, 20):
        V = krylov(A, b.astype(complex), m)
        x = cocg(A, b, tol=0, maxiter=m).x
        assert np.linalg.norm(V.conj().T @ (b - A @ x)) < 1e-9 * np.linalg.norm(b)
        best = np.linalg.norm(x_ex - V @ (V.conj().T @ x_ex))
        assert np.linalg.norm(x_ex - x) <= abs(ev).max() / mu * best * (1 + 1e-9)


def test_symmetric_preconditioner():
    A = helmholtz(30, 20.0, eps=0.05)
    b = np.random.default_rng(0).standard_normal(900) + 0j
    lu = sla.splu(helmholtz(30, 20.0, eps=0.5).tocsc())
    plain, prec = cocg(A, b), cocg(A, b, M=lu.solve)
    assert prec.status == 'converged' and prec.iterations < plain.iterations / 2


@pytest.mark.parametrize('name', ['young2c', 'young4c'])
def test_young_files_are_not_symmetric_but_symmetrizable(name):
    A, header, both = read_mtx(ROOT / f'{name}.mtx')
    assert header == 'symmetric' and both and asymmetry(A) > 0.1
    S, d = symmetrize(A)
    assert asymmetry(S) < 1e-14
    assert abs(sp.diags(1 / d) @ S @ sp.diags(d) - A).max() < 1e-10
    H = header_reading(A)
    off = A - sp.diags(A.diagonal())
    assert asymmetry(H) == 0 and abs(H - A).max() > 0.5 * abs(off).max()


def test_young3c_is_real_and_not_symmetrizable():
    A, _, _ = read_mtx(ROOT / 'young3c.mtx')
    assert abs(A.imag).max() == 0 and symmetrize(A) is None


@pytest.mark.parametrize('name', ['qc324', 'qc2534'])
def test_qc_files_are_symmetric(name):
    A, header, _ = read_mtx(ROOT / f'{name}.mtx')
    assert header == 'general' and asymmetry(A) == 0


def test_thesis_theorem_2_19_first_bound_is_off_by_one():
    """CG, A = diag(10, 5, 1): the printed bound (index m+1) fails at m = 1; index m is attained."""
    lam = np.array([10.0, 5.0, 1.0])
    ratio = 0
    for t in np.linspace(0.01, np.pi / 2 - 0.01, 4000):
        e0 = np.array([np.cos(t), 0, np.sin(t)])
        r0 = lam * e0
        e1 = e0 - (r0 @ r0) / (r0 @ (lam * r0)) * r0
        ratio = max(ratio, np.sqrt((lam * e1) @ e1 / ((lam * e0) @ e0)))
    assert ratio > (5 - 1) / (5 + 1) + 0.1
    assert ratio == pytest.approx((10 - 1) / (10 + 1), abs=1e-5)
