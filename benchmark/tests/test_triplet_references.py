"""Known-answer tests of claim 3's state-only references (benchmark/stagec/score_triplet.py; PROTOCOL.md, section 9.3).
Over the base member's variable genes taken by name, cells of the same counts have the same features in every member,
even where each member chose its own variable genes (LineageSim), so both references give R_B = 0 exactly when the
thinned member's progenitors are the base member's cells; a comparison of columns by position does not. And the reader
of the truth recovers a change of the truth that expression carries.
Run: env/matrix/bin/python -I -m pytest -q benchmark/tests/test_triplet_references.py
"""
import os
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'stagec'))
import score_triplet as ST  # noqa: E402

FAIL = []


def check(name, ok, detail=''):
    print(('ok   ' if ok else 'FAIL ') + name + (f'  ({detail})' if detail else ''))
    if not ok:
        FAIL.append(name)


class FakeMember:
    """What the references read of a member: its stored variable genes' values (log1p of counts scaled to 10,000 per
    cell, as the layout stores them), their names, and every gene's counts."""
    def __init__(self, counts, names, hvg):
        self.C, self.names, self.genes = sp.csr_matrix(counts), list(names), list(hvg)
        X = np.log1p(counts / counts.sum(1, keepdims=True) * 1e4)
        pos = {g: i for i, g in enumerate(names)}
        self.X = X[:, [pos[g] for g in hvg]]

    def all_counts(self):
        return self.C, self.names


def test_genes_by_name_give_R_B_zero():
    rng = np.random.default_rng(0)
    n, G, n_prog = 160, 40, 70
    names = [f'gene{j:04d}' for j in range(G)]
    base = rng.poisson(5, (n, G)).astype(float) + 1
    changed = base.copy()
    changed[:n_prog, :10] += rng.poisson(3, (n_prog, 10))      # the progenitors' expression moves in the changed member
    thinned = base.copy()
    thinned[n_prog:] = rng.poisson(5, (n - n_prog, G)) + 1      # the other cells differ in the thinned member
    B = FakeMember(base, names, names[:30])
    C = FakeMember(changed, names, names[5:35])                 # each member its own variable genes, in its own order
    H = FakeMember(thinned, names, names[10:40][::-1])
    XB, XC, XH = ST.aligned_features([B, C, H])
    prog = np.arange(n_prog)
    check('over the base genes by name, the thinned member\'s progenitors keep the base features',
          np.array_equal(XB[prog], XH[prog]))
    check('the positional columns of the thinned member hold other genes', not np.array_equal(B.X[prog], H.X[prog]))
    x_b = rng.random(n_prog)
    sb = np.arange(n_prog, n)
    yb = rng.dirichlet(np.ones(3), n - n_prog)
    for r in ST.state_references(XB, XC, XH, prog, prog, prog, sb, yb, x_b, true_change=-0.1):
        check(f"{r['tool']}: R_B = 0 exactly", r['R_B'] == 0.0, f"R_B {r['R_B']}, R_P {r['R_P']:.3f}")


def test_reader_recovers_a_change_carried_by_expression():
    """The truth is linear in the progenitors' expression; the changed member's progenitors move along it. The reader
    trained on the base member's truth then gives R_P close to 1, and R_B = 0."""
    rng = np.random.default_rng(1)
    n, d = 400, 20
    beta = rng.normal(0, 1, d)
    beta /= np.linalg.norm(beta)
    Xb = rng.normal(0, 1, (n, d))
    shift = -0.4 * beta                                         # the changed member's progenitors, moved along beta
    Xc = Xb + shift
    names = [f'g{j:02d}' for j in range(d)]

    class Same:
        def __init__(self, X):
            self.X, self.genes = X, names
    x_b = Xb @ beta * 0.1 + 0.5
    x_c = Xc @ beta * 0.1 + 0.5
    tc = float((x_c - x_b).mean())
    XB, XC, XH = ST.aligned_features([Same(Xb), Same(Xc), Same(Xb.copy())])
    rows = np.arange(n)
    refs = ST.state_references(XB, XC, XH, rows, rows, rows, rows, rng.dirichlet(np.ones(2), n), x_b, tc)
    rd = next(r for r in refs if r['tool'].startswith('reader of the truth'))
    check('the reader of the truth: R_P close to 1 for a change carried by expression', 0.9 < rd['R_P'] < 1.05,
          f"R_P {rd['R_P']:.3f}, alpha {rd['alpha']}")
    check('the reader of the truth: R_B = 0', rd['R_B'] == 0.0)


if __name__ == '__main__':
    test_genes_by_name_give_R_B_zero()
    test_reader_recovers_a_change_carried_by_expression()
    print('all checks passed' if not FAIL else f'FAILED: {FAIL}')
