"""Experiments for shifted COCG on multi-asset Black-Scholes problems:  python run_options.py [section ...]  (about 1 minute)

Writes note/generated/options.json, its figures (options*.png, *.pdf) and the tables case_*.tex.  Times are CPU times, taken one after another."""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(v, '1')
import json
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.special import ndtr

from csym import cocg
from options import Market, grid, margrabe, price_and_greeks, setup
from run_experiments import BLUE, MUTED, ORANGE, OUT, finish, plt
from shifted import exp_action, parabola
from timestepping import adi, crank_nicolson, lanczos_exp

TOL = 1e-6
TWO = Market(0.03, [0.2, 0.3], [[1, 0.5], [0.5, 1]])
THREE = Market(0.03, [0.2, 0.3, 0.25], [[1, .5, .2], [.5, 1, -.3], [.2, -.3, 1]])


class Counted(sla.LinearOperator):
    """Counts products with a matrix (a block of k vectors counts as k)."""
    def __init__(self, A):
        super().__init__(A.dtype, A.shape)
        self.A, self.count = A, 0

    def _matmat(self, X):
        self.count += X.shape[1]
        return self.A @ X

    def _matvec(self, x):
        self.count += 1
        return self.A @ x

    def _adjoint(self):
        return self                     # H is real symmetric


def timed(f):
    """CPU time of this process: one thread, and less sensitive to other programs than elapsed time."""
    t = time.process_time()
    out = f()
    return out, time.process_time() - t


def save(fig, name):
    fig.savefig(OUT / f'{name}.png', dpi=160)
    fig.savefig(OUT / f'{name}.pdf', metadata={'CreationDate': None})


def flat(G):
    """Outputs of price_and_greeks as plain numbers: delta1, delta2, ..."""
    return {f'{k}{i + 1}' if np.size(v) > 1 else k: float(q) for k, v in G.items() if k not in ('iterations', 'error')
            for i, q in enumerate(np.ravel(v))}


def exchange():
    """Exchange option, S1 = S2 = 100, one year: error against the closed form."""
    exact, rows = margrabe(100, 100, 1.0, TWO), []
    for n in (39, 79, 159):
        H, b, g = setup(TWO, grid([20, 20], [500, 500], n), lambda S: np.maximum(S[0] - S[1], 0))
        o = exp_action(H, b, 1.0, tol=1e-8, lower=TWO.c)
        rows.append({'n': n, 'iterations': o.iterations, 'error': (o.w[0] * g).reshape(n, n)[n // 2, n // 2] - exact})
    return {'exact': exact, 'grids': rows}


def barrier(n):
    """Basket call (strike 100) on three assets, knocked out when any price leaves (62.5, 160)."""
    return setup(THREE, grid([62.5] * 3, [160] * 3, n), basket)


def compare(n):
    H, b, g = barrier(n)
    nb, c = np.linalg.norm(b), THREE.c
    o, t_shift = timed(lambda: exp_action(H, b, 1.0, tol=TOL, lower=c))
    z, w = parabola(1.0, o.nodes)
    dist = np.where(z.real >= -c, abs(z + c), abs(z.imag))

    def separate():                     # one COCG run per node, each with an equal share of the same error bound
        its = []
        for s, tol in zip(z, TOL / z.size * dist / abs(w[0])):
            its.append(cocg(H + s * sp.identity(b.size), b, tol=tol).iterations)
        return its

    its, t_sep = timed(separate)
    C = Counted(H * -1.0)
    ref, t_exp = timed(lambda: sla.expm_multiply(C, b, traceA=-H.diagonal().sum()))
    return {'n': n, 'unknowns': b.size, 'nodes': z.size, 'price': (o.w[0] * g).reshape([n] * 3)[(n // 2,) * 3],
            'shifted': {'products': o.iterations, 'seconds': t_shift, 'error': np.linalg.norm(o.w[0] - ref) / nb,
                        'bound': o.bound[0] / nb},
            'separate': {'products': sum(its), 'per_node': its, 'seconds': t_sep},
            'expm_multiply': {'products': C.count, 'seconds': t_exp}}


def maturities(n=29):
    """Twelve monthly maturities from one Krylov space."""
    H, b, _ = barrier(n)
    t = np.arange(1, 13) / 12
    o, sec = timed(lambda: exp_action(H, b, t, tol=TOL, lower=THREE.c))
    ref = sla.expm_multiply(-H, b, start=1 / 12, stop=1.0, num=12)
    err = np.linalg.norm(o.w - ref, axis=1) / np.linalg.norm(b)
    one = exp_action(H, b, 1.0, tol=TOL, lower=THREE.c)
    return {'n': n, 'nodes': o.nodes, 'products': o.iterations, 'seconds': sec, 'max_error': err.max(),
            'max_bound': o.bound.max() / np.linalg.norm(b), 'one_maturity_products': one.iterations}


def history(n=19):
    H, b, _ = barrier(n)
    nb, ref = np.linalg.norm(b), sla.expm_multiply(-H, b)
    ks = list(range(2, 70, 3))
    err = [np.linalg.norm(exp_action(H, b, 1.0, tol=0, N=14, lower=THREE.c, maxiter=k).w[0] - ref) / nb for k in ks]
    bound = exp_action(H, b, 1.0, tol=0, N=14, lower=THREE.c, maxiter=ks[-1]).history[:, 0] / nb
    fig, ax = plt.subplots(figsize=(4.6, 2.9), layout='constrained')
    ax.plot(bound, color=ORANGE, lw=1.6, label='computable bound')
    ax.plot(ks, err, color=BLUE, lw=1.6, marker='o', ms=3.5, label='actual error')
    finish(ax, f'Three-asset barrier option, {b.size} unknowns')
    ax.set_ylabel(r'error in $e^{-TH}b$, relative to $\|b\|_2$')
    ax.legend(frameon=False, fontsize=8)
    save(fig, 'options')
    return {'k': ks, 'error': err, 'bound': [bound[k] for k in ks]}


def basket(S):
    return np.maximum(sum(S) / 3 - 100, 0)


def versus(n=39, repeats=2):
    """Time against error in e^{-TH} b for several accuracies; best of `repeats` runs, one after another."""
    ax = grid([62.5] * 3, [160] * 3, n)
    H, b, g = setup(THREE, ax, basket)
    ref, nb = sla.expm_multiply(-H, b), np.linalg.norm(b)
    s, step = np.ravel_multi_index((n // 2,) * 3, (n,) * 3), adi(THREE, ax)
    runs = {'Shifted COCG': (lambda q: exp_action(H, b, 1.0, tol=q, lower=THREE.c).w[0], [1, 1e-2, 1e-3, 1e-4, 1e-6]),
            'Lanczos, stored basis': (lambda q: lanczos_exp(H, b, 1.0, q), [25, 45, 60, 75, 110]),
            'ADI (Craig-Sneyd)': (lambda q: step(b, 1.0, q), [5, 10, 20, 40, 80]),
            'Crank-Nicolson + CG': (lambda q: crank_nicolson(H, b, 1.0, q)[0], [5, 10, 20, 40, 80])}
    out = {}
    for name, (f, params) in runs.items():
        out[name] = []
        for q in params:
            w, t = min((timed(lambda: f(q)) for _ in range(repeats)), key=lambda p: p[1])
            out[name].append({'parameter': q, 'seconds': t, 'error': np.linalg.norm(w - ref) / nb,
                              'price_error': g[s] * (w[s] - ref[s])})
    draw_versus(out, b.size)
    return out


def draw_versus(out, unknowns=39 ** 3):
    fig, axis = plt.subplots(figsize=(5.2, 3.3), layout='constrained')
    styles = {'Shifted COCG': (BLUE, '-', 'o'), 'Lanczos, stored basis': (BLUE, '--', 'o'),
              'ADI (Craig-Sneyd)': (ORANGE, '-', 's'), 'Crank-Nicolson + CG': (MUTED, '-', '^')}
    for name, (c, ls, m) in styles.items():
        axis.plot([r['seconds'] for r in out[name]], [r['error'] for r in out[name]], color=c, ls=ls, marker=m,
                  ms=4, lw=1.4, label=name)
    finish(axis, f'Three-asset barrier option, {unknowns} unknowns')
    axis.set_xscale('log')
    axis.set_xlabel('CPU time (s, one thread)')
    axis.set_ylabel(r'error in $e^{-TH}b$, relative to $\|b\|_2$')
    axis.legend(frameon=False, fontsize=8)
    save(fig, 'options_methods')


def greeks(n=39):
    """Price, delta, gamma, theta and the seven parameter sensitivities, against the cost of the price alone."""
    ax = grid([62.5] * 3, [160] * 3, n)
    H, b, _ = setup(THREE, ax, basket)
    _, t_price = min((timed(lambda: (setup(THREE, ax, basket), exp_action(H, b, 1.0, tol=TOL, lower=THREE.c)))
                      for _ in range(3)), key=lambda p: p[1])
    G, t_all = min((timed(lambda: price_and_greeks(THREE, ax, basket, 1.0, tol=TOL)) for _ in range(3)), key=lambda p: p[1])
    G.pop('error')                                                         # see greeks_bound
    G = {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in G.items()}
    return {'values': G, 'seconds_price': t_price, 'seconds_all': t_all}


def greeks_bound():
    """Computable error bounds of all outputs against their errors; reference: the same code with tol = 1e-12."""
    out = []
    for n, tols in ((9, [1e-6]), (19, [1e-6]), (39, [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8])):
        ax = grid([62.5] * 3, [160] * 3, n)
        ref = price_and_greeks(THREE, ax, basket, 1.0, tol=1e-12)
        ref_bound, ref = flat(ref.pop('error')), flat(ref)
        for tol in tols:
            G = price_and_greeks(THREE, ax, basket, 1.0, tol=tol)
            bound, G_ = flat(G.pop('error')), flat(G)
            out.append({'n': n, 'tol': tol, 'products': sum(G['iterations']), 'bound': bound,
                        'error': {k: abs(G_[k] - ref[k]) for k in ref}, 'reference_bound': ref_bound})
    return out


def greeks_exchange():
    """Greeks of the exchange option of `exchange` against the derivatives of the closed form."""
    S, (s1, s2), rho = 100.0, TWO.sigma, TWO.corr[0, 1]
    v = np.sqrt(s1 ** 2 + s2 ** 2 - 2 * rho * s1 * s2)                      # T = 1 and S1 = S2, so d1 = v / 2 = -d2
    phi = np.exp(-v ** 2 / 8) / np.sqrt(2 * np.pi)
    exact = {'price': margrabe(S, S, 1.0, TWO), 'theta': S * phi * v / 2, 'delta1': ndtr(v / 2), 'delta2': -ndtr(-v / 2),
             'gamma1': phi / (S * v), 'gamma2': phi / (S * v), 'r': 0.0, 'sigma1': S * phi * (s1 - rho * s2) / v,
             'sigma2': S * phi * (s2 - rho * s1) / v, 'rho12': -S * phi * s1 * s2 / v}
    rows = []
    for n in (39, 79, 159):
        G = flat(price_and_greeks(TWO, grid([20, 20], [500, 500], n), lambda S: np.maximum(S[0] - S[1], 0), 1.0, tol=1e-9))
        rows.append({'n': n, 'error': {k: G[k] - exact[k] for k in exact}})
    return {'exact': exact, 'grids': rows}


def greeks_grid():
    """Values on three grids whose spacing is halved each time (tol = 1e-8), to estimate the error of the spatial grid."""
    return [{'n': n, 'values': flat(price_and_greeks(THREE, grid([62.5] * 3, [160] * 3, n), basket, 1.0, tol=1e-8))}
            for n in (9, 19, 39)]


NAMES = {'price': 'price', 'theta': r'$\partial_T$', 'r': r'$\partial_r$'}
NAMES.update({f'{g}{i}': rf'$\{g.capitalize()}_{i}$' for g in ('delta', 'gamma') for i in (1, 2, 3)})
NAMES.update({f'sigma{i}': rf'$\partial_{{\sigma_{i}}}$' for i in (1, 2, 3)})
NAMES.update({f'rho{ij}': rf'$\partial_{{\rho_{{{ij}}}}}$' for ij in ('12', '13', '23')})


def tables():
    """LaTeX tables of note/options_case_study.tex, from the stored results only."""
    d = json.loads((OUT / 'options.json').read_text(encoding='utf8'))

    def sci(x):
        m, e = f'{x:.1e}'.split('e')
        return rf'${m}\cdot10^{{{int(e)}}}$'

    def write(name, rows):
        (OUT / f'case_{name}.tex').write_text('\n'.join(' & '.join(r) + r' \\' for r in rows) + '\n', encoding='utf8', newline='\n')

    ex = d['greeks_exchange']
    write('exchange', [[NAMES[k], f'${v:.5f}$'] + [sci(r['error'][k]) for r in ex['grids']]
                       + ['--' if k == 'r' else f"{ex['grids'][1]['error'][k] / ex['grids'][2]['error'][k]:.2f}"]
                       for k, v in ex['exact'].items()])
    write('products', [[f"${r['n']}^3$", str(r['nodes'])] + [f"{r[m]['products']}" for m in ('shifted', 'separate', 'expm_multiply')]
                       + [sci(r['shifted'][q]) for q in ('bound', 'error')] for r in d['barrier']])
    grids = [r['values'] for r in d['greeks_grid']]
    run = next(r for r in d['greeks_bound'] if r['n'] == 39 and r['tol'] == TOL)
    write('greeks', [[NAMES[k], f'${v:.4f}$', sci(abs(v - grids[1][k]) / 3), sci(run['error'][k]), sci(run['bound'][k])]
                     for k, v in grids[2].items()])


SECTIONS = {'exchange': exchange, 'barrier': lambda: [compare(n) for n in (9, 19, 39)], 'maturities': maturities,
            'history': history, 'versus': versus, 'greeks': greeks,
            'greeks_bound': greeks_bound, 'greeks_exchange': greeks_exchange, 'greeks_grid': greeks_grid}


def main(names):
    """Runs the given sections (all by default); each one is saved as soon as it is finished."""
    path = OUT / 'options.json'
    for name in names or SECTIONS:
        out = json.loads(path.read_text(encoding='utf8')) if path.exists() else {}
        out[name] = SECTIONS[name]()
        path.write_text(json.dumps(out, indent=1, default=float), encoding='utf8')
        print(name, 'done', flush=True)
    if not names:
        tables()


if __name__ == '__main__':
    main(sys.argv[1:])
