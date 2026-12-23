"""Regenerates every number, table and figure of the note:  python run_experiments.py

Independent runs go to separate processes (one BLAS thread each)."""
import os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(v, '1')
import json
import platform
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import scipy
import scipy.sparse.linalg as sla

from csym import cocg, cocg_thesis, cocr, header_reading, helmholtz, read_mtx, symmetrize

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / 'note' / 'generated'
TOL, MAXIT, SEEDS = 1e-8, 10000, 20
GMRES_CAP = 1500
WORKERS = max(1, min(6, (os.cpu_count() or 2) - 2))

LABELS = {'young2c-S': r'\texttt{young2c}, $DTD^{-1}$', 'young4c-S': r'\texttt{young4c}, $DTD^{-1}$',
          'qc324': r'\texttt{qc324}', 'qc2534': r'\texttt{qc2534}',
          'helm-const': 'Helmholtz, constant damping', 'helm-layer': 'Helmholtz, absorbing layer'}
THESIS = {'young2c': None, 'young3c': 1093, 'young4c': 724}
DAMPING = (0.5, 0.2, 0.1, 0.05, 0.02, 0.01)
ACCURACY = {'young4c-S': 2500, 'qc324': 3500}
ROUNDING = [k for k in LABELS if k != 'qc2534']     # qc2534 does not converge


def raw(name):
    return read_mtx(ROOT / f'{name}.mtx')[0]


def system(key):
    if key == 'helm-const':
        return helmholtz(100, 40.0, eps=0.05)
    if key == 'helm-layer':
        return helmholtz(100, 40.0, layer=1.0)
    return symmetrize(raw(key[:-2]))[0] if key.endswith('-S') else raw(key)


def rhs(n, seed=0):
    g = np.random.default_rng(seed)
    return g.standard_normal(n) + 1j * g.standard_normal(n)


def smoothed(A, b, **k):
    return cocg(A, b, smooth=True, **k)


def sci(v):
    m, e = f'{v:.1e}'.split('e')
    return f'${m}\\cdot10^{{{int(e)}}}$'


def write(name, rows):
    (OUT / name).write_text('\n'.join(' & '.join(r) + r' \\' for r in rows) + '\n', encoding='utf8')


def outcome(A, b, x, xe):
    return {'true': float(np.linalg.norm(b - A @ x) / np.linalg.norm(b)),
            'err': float(np.linalg.norm(x - xe) / np.linalg.norm(xe))}


def task_short(key):
    """Short-recurrence methods, reference solution and condition number."""
    A = system(key)
    n = A.shape[0]
    b = rhs(n)
    xe = sla.splu(A.tocsc()).solve(b)
    d = {'n': n, 'cond': None}
    if n < 3000:
        s = np.linalg.svd(A.toarray(), compute_uv=False)
        d['cond'] = float(s[0] / s[-1])
    for name, f in (('COCG', cocg), ('COCR', cocr), ('QMR', smoothed)):
        o = f(A, b, tol=TOL, maxiter=MAXIT)
        d[name] = {'it': o.iterations, 'status': o.status, 'min_updated': float(o.updated.min()), **outcome(A, b, o.x, xe)}
    return d


def task_gmres(key):
    """One full GMRES cycle of at most GMRES_CAP steps."""
    A = system(key)
    b = rhs(A.shape[0])
    xe = sla.splu(A.tocsc()).solve(b)
    cnt = []
    x, _ = sla.gmres(A, b, rtol=TOL, restart=min(b.size, GMRES_CAP), maxiter=1, callback=cnt.append,
                     callback_type='pr_norm')
    return {'it': len(cnt), **outcome(A, b, x, xe)}


def task_young(name):
    H = header_reading(raw(name))

    def run(b):
        return cocg_thesis(H, b, TOL, MAXIT)[1], cocg(H, b, tol=TOL, maxiter=MAXIT).iterations

    ones = run(np.full(841, 1 + 1j))
    k = np.array([run(rhs(841, s)) for s in range(SEEDS)])
    q = lambda c: [int(c.min()), float(np.median(c)), int(c.max())]
    return {'ones_old': ones[0], 'ones_new': ones[1], 'random_old': q(k[:, 0]), 'random_new': q(k[:, 1])}


def task_damping(eps):
    A, b = helmholtz(100, 40.0, eps=eps), rhs(100 ** 2)
    P = sla.splu(helmholtz(100, 40.0, eps=0.5).tocsc())
    out = [cocg(A, b, tol=TOL, maxiter=MAXIT), cocr(A, b, tol=TOL, maxiter=MAXIT),
           cocg(A, b, tol=TOL, maxiter=MAXIT, M=P.solve)]
    assert all(o.status == 'converged' for o in out)
    return [eps] + [o.iterations for o in out]


def task_rounding(key):
    """Range of iteration counts when each entry of b is perturbed by at most machine epsilon (relative)."""
    A = system(key)
    b, g, u = rhs(A.shape[0]), np.random.default_rng(1), np.finfo(float).eps
    bs = [b * (1 + u * g.integers(-1, 2, b.size)) for _ in range(SEEDS)]
    count = lambda f: [f(A, c, tol=TOL, maxiter=MAXIT).iterations for c in bs]
    return {n: [min(c), max(c)] for n, c in (('COCG', count(cocg)), ('COCR', count(cocr)))}


def task_accuracy(key, name):
    A = system(key)
    return {'COCG': cocg, 'COCR': cocr}[name](A, rhs(A.shape[0]), tol=1e-16, maxiter=ACCURACY[key], record_true=True)


INK, MUTED, BLUE, ORANGE = '#1f1f1f', '#6b6b6b', '#257de0', '#f47230'
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'axes.edgecolor': MUTED, 'axes.labelcolor': INK,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False,
                     'pdf.fonttype': 42})


def finish(ax, title):
    ax.set_yscale('log')
    ax.set_title(title, loc='left', color=INK, fontsize=9)
    ax.set_xlabel('iteration $k$')
    ax.grid(axis='y', color='#e4e4e4', lw=.6)
    ax.set_axisbelow(True)


def figure(hist):
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.7), sharey=True, layout='constrained')
    for ax, key, t in zip(axs, ('young4c-S', 'qc324'), ('young4c (symmetrised)', 'qc324')):
        for name, c in (('COCG', BLUE), ('COCR', ORANGE)):
            o = hist[key, name]
            ax.plot(o.true, color=c, lw=1.3, label=f'{name}, true residual')
            ax.plot(o.updated, color=c, lw=1.0, ls=(0, (2, 2)), label=f'{name}, updated residual')
        finish(ax, t)
    axs[0].set_ylabel(r'$\|\cdot\|_2/\|b\|_2$')
    axs[0].set_ylim(1e-17, 1e4)
    fig.legend(*axs[0].get_legend_handles_labels(), loc='outside lower center', ncols=2, frameon=False, fontsize=8)
    fig.savefig(OUT / 'accuracy.pdf')
    fig.savefig(OUT / 'accuracy.png', dpi=130)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(WORKERS) as ex:
        # longest jobs first
        gm = {k: ex.submit(task_gmres, k) for k in ('helm-const', 'qc2534', 'helm-layer', 'young2c-S', 'young4c-S', 'qc324')}
        sh = {k: ex.submit(task_short, k) for k in LABELS}
        yo = {k: ex.submit(task_young, k) for k in THESIS}
        da = [ex.submit(task_damping, e) for e in DAMPING]
        ro = {k: ex.submit(task_rounding, k) for k in ROUNDING}
        ac = {(k, m): ex.submit(task_accuracy, k, m) for k in ACCURACY for m in ('COCG', 'COCR')}
        comp = {k: {**sh[k].result(), 'GMRES': gm[k].result()} for k in LABELS}
        young = {k: f.result() for k, f in yo.items()}
        damp = [f.result() for f in da]
        rounding = {k: f.result() for k, f in ro.items()}
        hist = {k: f.result() for k, f in ac.items()}

    show = lambda q: str(q['it']) if q['status'] == 'converged' else '--'
    write('comparison.tex', [[LABELS[k], str(d['n']), sci(d['cond']) if d['cond'] else '',
                              show(d['COCG']), show(d['COCR']), show(d['QMR']),
                              str(d['GMRES']['it']) if d['GMRES']['true'] < 2 * TOL else '--',
                              sci(d['COCG']['err']) if d['COCG']['status'] == 'converged' else '--']
                             for k, d in comp.items()])
    span = lambda q: f'{q[0]}--{q[2]}'
    write('young.tex', [[f'\\texttt{{{k}}}', str(THESIS[k] or '--'), str(y['ones_old']), str(y['ones_new']),
                         span(y['random_old']), span(y['random_new'])] for k, y in young.items()])
    write('damping.tex', [[f'{r[0]:g}'] + [str(i) for i in r[1:]] for r in damp])
    figure(hist)
    acc = {f'{k}/{m}': {'status': o.status, 'iterations': o.iterations, 'min_true': float(o.true.min()),
                        'final_true': float(o.true[-1]), 'min_updated': float(o.updated.min()),
                        'peak': float(o.updated.max())} for (k, m), o in hist.items()}
    (OUT / 'results.json').write_text(json.dumps(
        {'versions': {'python': platform.python_version(), 'numpy': np.__version__, 'scipy': scipy.__version__},
         'comparison': comp, 'young_header_reading': young, 'damping': damp, 'rounding': rounding,
         'accuracy': acc}, indent=1), encoding='utf8')


if __name__ == '__main__':
    main()
