"""Analyses beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md): what they share.

Every analysis here reads the confirmation data through the scorer's own functions (benchmark/confirm/score.py) and
writes only its own folder under results/benchmark/beside/; no verdict, rule or frozen file changes.

- Each dataset's scores are rebuilt as score.confirmation builds them: the truth, the snapshot at L, the reference
  trained on clones at the primary minimum, and score.Accuracy.
- Every skill rebuilt here that the frozen scores also hold (results/benchmark/confirm/scores/<id>.json) is checked
  against them before anything is written; a difference stops the analysis (Mismatch).
"""
import json
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
import score as SC  # noqa: E402

S, T = SC.S, SC.T
OUT = os.path.join(ROOT, 'results', 'benchmark', 'beside')
SCORES = os.path.join(SC.CONFIRM, 'scores')
TIER1 = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8')
BESIDE_TIER1 = ('C7',)                       # Watermelon, beside tier 1 (section 2.4)
TIER1B = ('B1', 'B2', 'B6', 'B9', 'B11')
WITH_CLONES = TIER1 + BESIDE_TIER1 + TIER1B
GRID = tuple(d for d in SC.GRID_DATASETS if d.startswith('C'))     # the grid's confirmation datasets: C2, C5, C3
TOL = 1e-9                                   # a rebuilt skill against the frozen one


class Mismatch(RuntimeError):
    """A value rebuilt here differs from the frozen scores."""


def frozen(ds):
    with open(os.path.join(SCORES, f'{ds}.json')) as fh:
        return json.load(fh)


def setup(ds, minimum=SC.PRIMARY):
    """The scorer's Accuracy for dataset ds at a minimum of later end-state cells, as score.confirmation builds it."""
    name = SC.NAME_OF[ds]
    inputs = os.path.join(SC.PATHS['inputs'], f'{ds}_{SC.L}')
    snap = SC.Snapshot(inputs)
    tp = SC.truth(ds, SC.PRIMARY, inputs)
    t = tp if minimum == SC.PRIMARY else SC.truth(ds, minimum, inputs)
    nm = SC.NEU_MONO.get(name)
    nm = nm if nm and all(x in t['ends'] for x in nm) else None
    acc = SC.Accuracy(t, snap, SC.reference(tp, snap, t['rows']), nm)
    return dict(ds=ds, name=name, inputs=inputs, man=SC.read_manifest(inputs), snap=snap, tp=tp, t=t, acc=acc,
                minimum=minimum, timed=os.path.join(SC.PATHS['timed'], ds),
                grid=os.path.join(SC.STAGED, 'grid', ds))


def folds_of(clone_of_row, folds=5, seed=0):
    """The fold of each row in the reference trained on clones, as truth.clone_reference draws it: the clones permuted
    with the seed, each clone's fold its position modulo the number of folds."""
    u = np.unique(clone_of_row)
    fold_of = dict(zip(np.random.default_rng(seed).permutation(u), np.arange(len(u)) % folds))
    return np.array([fold_of[c] for c in clone_of_row])


def per_row_scores(acc, P, sel=None):
    """As score.Accuracy.score computes them: the rows used, their clones, the corrected score of the shares P (a cell
    without an estimate filled with the floor's shares) and of the floor, and the bootstrap's draws of clones."""
    full = sel is None
    sel = np.arange(len(acc.y)) if full else np.asarray(sel)
    P = np.asarray(P, float)[sel]
    Pf, cov = T.fill_missing(P, acc.floor_row)
    sm = ((Pf - acc.y[sel]) ** 2).sum(1) - acc.plug[sel]
    cl = acc.clone[sel]
    uc = np.unique(cl)
    bidx = acc.boot if full else np.random.default_rng(0).integers(0, len(uc), (SC.REPS, len(uc)))
    return dict(sel=sel, cl=cl, sm=sm, sf=acc.sf[sel], cov=cov, bidx=bidx)


def paired_difference(acc, PA, PB, sel=None):
    """skill(A) - skill(B) over the same rows, with its 95% percentile interval over the same bootstrap draws of clones
    as score.Accuracy.score draws (section 5.3's rule: an undefined draw voids the interval). Each clone counts once."""
    a, b = per_row_scores(acc, PA, sel), per_row_scores(acc, PB, sel)
    _, ma = S.by_clone(a['sm'], a['cl'])
    _, mb = S.by_clone(b['sm'], b['cl'])
    _, mf = S.by_clone(a['sf'], a['cl'])
    point = float((mb.mean() - ma.mean()) / mf.mean()) if mf.mean() > 0 else float('nan')
    den = mf[a['bidx']].mean(1)
    draws = np.where(den > 0, (mb[a['bidx']].mean(1) - ma[a['bidx']].mean(1)) / np.where(den > 0, den, 1.0), np.nan)
    lo, hi = S.percentile_interval(draws, 0.95, 'void')
    return dict(difference=point, ci95=[float(lo), float(hi)],
                above_zero=bool(np.isfinite(lo) and lo > 0), below_zero=bool(np.isfinite(hi) and hi < 0))


def levels(acc, P, sel=None):
    """Per fate, over the rows with an estimate, each clone counting once: the mean share and the mean truth, and the
    share minus the truth (the level of the shares, which a constant can match without reading any cell)."""
    sel = np.arange(len(acc.y)) if sel is None else np.asarray(sel)
    P = np.asarray(P, float)[sel]
    cov = np.all(np.isfinite(P), 1)
    if not cov.any():
        return None
    w = S.clone_weights(acc.clone[sel][cov])
    share = (w[:, None] * P[cov]).sum(0) / w.sum()
    truth = (w[:, None] * acc.y[sel][cov]).sum(0) / w.sum()
    return {e: dict(share=float(s), truth=float(y), share_minus_truth=float(s - y))
            for e, s, y in zip(acc.ends, share, truth)}


def check_skill(where, rebuilt, frozen_value):
    """A skill rebuilt here against the frozen one (both None, or equal within TOL)."""
    if frozen_value is None and rebuilt is None:
        return
    if frozen_value is None or rebuilt is None or not np.isclose(rebuilt, frozen_value, rtol=0, atol=TOL):
        raise Mismatch(f'{where}: rebuilt {rebuilt!r}, frozen {frozen_value!r}')


def jsonable(x):
    return SC.jsonable(x)


def commit():
    try:
        out = subprocess.run(['git', '-C', ROOT, 'rev-parse', 'HEAD'], capture_output=True, text=True, check=True)
        dirty = subprocess.run(['git', '-C', ROOT, 'status', '--porcelain', '--', 'benchmark'], capture_output=True,
                               text=True, check=True).stdout.strip()
        return out.stdout.strip() + (' (benchmark/ has uncommitted changes)' if dirty else '')
    except (OSError, subprocess.CalledProcessError):
        return 'unknown'


def write_json(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(jsonable(obj), fh, indent=1, sort_keys=False, allow_nan=True)
        fh.write('\n')


def stamp():
    return time.strftime('%Y-%m-%d %H:%M:%S')


def fmt(x, nd=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return '—'
    return f'{x:+.{nd}f}' if isinstance(x, float) else str(x)


def fmt_ci(ci, nd=3, kind='f'):
    if not ci or ci[0] is None or not np.all(np.isfinite(ci)):
        return 'undefined'
    return f'{ci[0]:+.{nd}{kind}} to {ci[1]:+.{nd}{kind}}'


def pct(x):
    return '—' if x is None else f'{x:.0%}'


ABSOLUTE = re.compile(r'/(?:[^\s/]+/)+?(?=(?:results|benchmark)/)')


def relative(text):
    """A text with every absolute path into a checkout made relative to it: no worktree or scratch path in an
    output."""
    return ABSOLUTE.sub('', str(text))
