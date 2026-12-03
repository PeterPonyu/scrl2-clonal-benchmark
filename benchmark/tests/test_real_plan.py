"""Stage D's plan of the perturbed runs on real data (benchmark/staged/real_plan.py; notes/benchmark/DEVIATIONS.md,
deviation 4), on a synthetic tree:
- before every default at L has its verdict: every entrant's perturbed runs are listed on the dataset, whatever its
  default's fate; no output of a perturbed run is read (rule 1 and the draws in an embedding follow verdicts alone);
- once every default has its verdict: an entrant whose default did not finish with an estimate for a scored cell, after
  rule 1, has every perturbed run on the dataset moved unread to the superseded folder (records kept, a line in
  moves.log) and recorded as not run in the matrix's folder, those not yet made included, and none listed; rule 1 in
  full (Palantir's remedied run also where its default finished without an estimate for an end); in an embedding, an
  entrant whose run on all cells did not finish with an estimate after rule 1 has its draws there moved and recorded as
  not run;
- rule 1 by the default's verdict and message (correction C8, benchmark/staged/remedy_real.py): a remedied run only
  after the tool's own check (its message in the run's log) or Palantir's end without an estimate, never after the time
  limit, a cap or another error, nor after CellRank's default that finished without an estimate; at L, a remedied run
  made before C8 after a default over the time limit is not the entrant's result (rule 2 follows), and the defaults'
  verdicts are complete without a remedy that rule 1 does not make;
- the two forms of depletion that coincide (the branch not run), the method's own seeds (with --seeds), a run refused
  for the 32 GiB cap left for the window, and the depletion inputs named as benchmark/confirm/perturb.py names them.

Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_real_plan.py
"""
import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
import real_plan as RP  # noqa: E402

N, ENDS = 10, ['A', 'B']
MAN = dict(ends=ENDS, cells=N, end_cells=dict(A=50, B=40))
NEGATIVE = ("ValueError: `3` value(s) are negative. Try decreasing the tolerance as `tol=...`, specifying a "
            "preconditioner as `preconditioner=...` or use a direct solver as `solver='direct'`")
NO_TERMINAL = 'ValueError: No cells provided for run_palantir terminal_states'
ARPACK = 'scipy.sparse.linalg.ArpackError: ARPACK error -9999: Could not build an Arnoldi factorization.'
TIMEOUT = 'exceeded 30 minutes'


def inputs(folder, extra=None):
    os.makedirs(folder, exist_ok=True)
    json.dump(dict(MAN, **(extra or {})), open(os.path.join(folder, 'manifest.json'), 'w'))
    pd.DataFrame(dict(cell=range(N), scored=[True] * 3 + [False] * 7)).to_csv(os.path.join(folder, 'obs.csv'),
                                                                                index=False)


def run(runs, tool, verdict='finished', estimates=True, log=None, alone=None):
    """A run's record; finished: its shares, an estimate everywhere (estimates=True), none for the scored cells
    (False: every end has an estimate in another cell), or none for the end B in any cell ('end': Palantir without a
    terminal cell there); log: the last line of its log; alone: the record's 'alone' (0: made sharing the machine)."""
    d = os.path.join(runs, tool)
    os.makedirs(d, exist_ok=True)
    if verdict == 'finished':
        if estimates == 'end':
            S = np.c_[np.full(N, 1.0), np.full(N, np.nan)]
        else:
            S = np.full((N, 2), 0.5) if estimates else np.r_[np.full((3, 2), np.nan), np.full((7, 2), 0.5)]
        np.savez(os.path.join(d, 'shares.npz'), shares=S, fates=np.array(ENDS))
    if log is not None:
        open(os.path.join(d, 'run.log'), 'w').write('Traceback (most recent call last):\n' + log + '\n')
    rec = dict(tool=tool, verdict=verdict, **({} if alone is None else {'alone': alone}))
    json.dump(rec, open(os.path.join(d, 'run_status.json'), 'w'))


def plan(tmp, seeds=False):
    """(the runs listed as (tag, tool), the runs left for the window, whether every default has its verdict, the folders
    whose shares were read)."""
    RP._INPUTS.clear()
    read_from, real = [], RP.read_run

    def spy(base, name, ends, n, **kw):                       # kw: deviation 7's zero_rows_none, passed on
        read_from.append(os.path.relpath(base, tmp))
        return real(base, name, ends, n, **kw)
    RP.read_run = RP.remedy_real.read_run = spy             # the plan's reader and rule 1's
    try:
        known = RP.defaults_known(('CX',))
        p = RP.Plan(read=known)
        RP.tier1(p, ('CX',), seeds=seeds)
    finally:
        RP.read_run = RP.remedy_real.read_run = real
    rel = lambda x: os.path.relpath(x, tmp)  # noqa: E731
    lines = {(rel(f).split('/', 3)[-1], t) for _, f, r, t in p.lines}
    return lines, {(rel(r), t) for _, f, r, t in p.further}, known, read_from


def keeps_paths(test):
    """real_plan.PATHS as it was, after the test (the tests point it at scratch folders)."""
    import functools

    @functools.wraps(test)
    def run_it(*a, **k):
        paths0 = dict(RP.PATHS)
        try:
            return test(*a, **k)
        finally:
            RP.PATHS.clear()
            RP.PATHS.update(paths0)
            RP._INPUTS.clear()
    return run_it


def tags_of(lines, tag):
    return {t for g, t in lines if g == tag}


@keeps_paths
def test_plan():
    with tempfile.TemporaryDirectory() as tmp:
        RP.PATHS.update(inputs=os.path.join(tmp, 'inputs'), perturbed=os.path.join(tmp, 'pert'),
                        timed=os.path.join(tmp, 'timed'), runs=os.path.join(tmp, 'real'),
                        superseded=os.path.join(tmp, 'real_superseded'))
        inputs(os.path.join(tmp, 'inputs', 'CX_12000'))
        P = os.path.join(tmp, 'pert', 'CX_12000')
        for tag in ('keep_0.9_0@pca', 'keep_0.5_0@pca', 'full@umap2', 'keep_0.9_0@umap2', 'full@umap2_1', 'full@umap3',
                    'keep_0.9_0@umap3', 'root_1@pca', 'pseudotime_palantir@pca', 'deplete_A_0.5_0@pca',
                    'branch_B_0.5_0@pca'):
            inputs(os.path.join(P, tag))
        inputs(os.path.join(P, 'branch_A_0.5_0@pca'), dict(coincides_with='deplete:A:0.5:0'))
        R = os.path.join(tmp, 'real', 'CX')
        T = os.path.join(tmp, 'timed', 'CX')

        # deviation 4, before the defaults: every entrant listed; verdicts only
        lines, _, known, read_from = plan(tmp)
        assert not known
        assert tags_of(lines, 'keep_0.9_0@pca') == set(RP.RERUN)
        assert tags_of(lines, 'full@umap2') == set(RP.CLAIM1) and not tags_of(lines, 'keep_0.9_0@umap2')
        assert tags_of(lines, 'deplete_A_0.5_0@pca') == set(RP.CLAIM3) == tags_of(lines, 'branch_B_0.5_0@pca')
        assert tags_of(lines, 'root_1@pca') == set(RP.ROOTED) and tags_of(lines, 'pseudotime_palantir@pca') == {'cellrank'}
        assert RP.verdict(os.path.join(R, 'branch_A_0.5_0@pca'), 'cellrank').startswith('not run: the two forms')
        assert not [f for f in read_from if f.startswith('real')], read_from
        # made in this phase: CellRank's 2-D UMAP run finished without an estimate (not seen: verdicts only), Palantir's
        # stopped by its own check (its remedy listed, from the log); a perturbed Palantir run without an estimate for an
        # end and a perturbed CellRank run without an estimate; CellRank over the time limit, and failed with another
        # error, Palantir stopped by its own check, on other inputs (correction C8); PBA's runs everywhere
        run(os.path.join(R, 'full@umap2'), 'cellrank', estimates=False)
        run(os.path.join(R, 'full@umap2'), 'palantir', 'failed (exit 1)', log=NO_TERMINAL)
        run(os.path.join(R, 'full@umap2'), 'statot')
        run(os.path.join(R, 'keep_0.5_0@pca'), 'palantir', estimates='end')
        run(os.path.join(R, 'keep_0.5_0@pca'), 'cellrank', estimates=False)
        run(os.path.join(R, 'keep_0.9_0@pca'), 'cellrank', TIMEOUT)
        run(os.path.join(R, 'root_1@pca'), 'cellrank', 'failed (exit 1)', log=ARPACK)
        run(os.path.join(R, 'root_1@pca'), 'palantir', 'failed (exit 1)', log=NO_TERMINAL)
        for tag in ('keep_0.9_0@pca', 'full@umap2', 'deplete_A_0.5_0@pca'):
            run(os.path.join(R, tag), 'pba')
        run(os.path.join(R, 'deplete_A_0.5_0@pca'), 'stemnet',
            'not started: a run under the 32 GiB cap outside a window named by the author')
        lines, further, known, read_from = plan(tmp)
        assert not known and not [f for f in read_from if f.startswith('real')], read_from
        assert ('full@umap2', 'palantir_fallback') in lines and ('full@umap2', 'cellrank_remedy_direct') not in lines
        assert ('keep_0.5_0@pca', 'palantir_fallback') not in lines                 # not seen before the defaults
        assert ('keep_0.5_0@pca', 'cellrank_remedy_direct') not in lines
        assert ('keep_0.9_0@pca', 'cellrank_remedy_direct') not in lines            # C8: none after the time limit
        assert ('root_1@pca', 'cellrank_remedy_direct') not in lines                # C8: none after another error
        assert ('root_1@pca', 'palantir_fallback') in lines                         # the tool's own check, from its log
        assert tags_of(lines, 'keep_0.9_0@umap2') == {'cellrank', 'pba', 'statot'}  # Palantir waits for its remedy
        assert ('real/CX/deplete_A_0.5_0@pca', 'stemnet') in further and ('deplete_A_0.5_0@pca', 'stemnet') not in lines
        run(os.path.join(R, 'keep_0.9_0@umap2'), 'cellrank')
        run(os.path.join(R, 'keep_0.9_0@umap2'), 'pba')
        # every default at L gets its verdict: PBA's did not finish; CellRank's was stopped by its own check and its
        # remedy finished
        for t in RP.ENTRANTS:
            if t == 'cellrank':
                run(T, t, 'failed (exit 1)', log=NEGATIVE)
            else:
                run(T, t, 'killed by the memory limit (journal: OOM at the cap)' if t == 'pba' else 'finished')
        lines, further, known, read_from = plan(tmp)
        assert not known                                   # CellRank's remedy at L not yet made
        run(T, 'cellrank_remedy_direct')
        lines, further, known, read_from = plan(tmp)
        assert known
        # rule 2: PBA's perturbed runs moved unread and recorded as not run, those not made too; none listed
        assert not [x for x in lines if x[1] == 'pba']
        for tag in ('keep_0.9_0@pca', 'full@umap2', 'deplete_A_0.5_0@pca', 'keep_0.5_0@pca', 'keep_0.9_0@umap2'):
            v = RP.verdict(os.path.join(R, tag), 'pba')
            assert v is not None and v.startswith('not run: rule 2 (deviation 4'), (tag, v)
        for tag in ('keep_0.9_0@pca', 'full@umap2', 'deplete_A_0.5_0@pca', 'keep_0.9_0@umap2'):
            moved = os.path.join(tmp, 'real_superseded', 'CX', tag, 'pba', 'run_status.json')
            assert os.path.exists(moved) and json.load(open(moved))['verdict'] == 'finished', tag
        log = open(os.path.join(tmp, 'real_superseded', 'moves.log')).read()
        assert log.count('/pba ->') == 4 and 'unread' in log
        assert not os.path.exists(os.path.join(tmp, 'real_superseded', 'CX', 'keep_0.5_0@pca', 'pba'))
        assert RP.verdict(os.path.join(R, 'root_1@pca'), 'pba') is None           # PBA is not an entrant there
        # rule 1 in full: the perturbed Palantir run without an estimate for an end now gets its remedy; CellRank's
        # finished runs without an estimate get none (C8), nor its run over the time limit
        assert ('keep_0.5_0@pca', 'palantir_fallback') in lines
        assert not {('keep_0.5_0@pca', 'cellrank_remedy_direct'), ('full@umap2', 'cellrank_remedy_direct'),
                    ('keep_0.9_0@pca', 'cellrank_remedy_direct'), ('root_1@pca', 'cellrank_remedy_direct')} & lines
        run(os.path.join(R, 'full@umap2'), 'palantir_fallback')
        lines, _, _, _ = plan(tmp)
        # in the 2-D UMAP: CellRank's run on all cells has no estimate, and no remedy, so its draw there is moved and
        # recorded as not run
        v = RP.verdict(os.path.join(R, 'keep_0.9_0@umap2'), 'cellrank')
        assert v.startswith('not run: rule 2 (its run on all cells in this space'), v
        assert os.path.exists(os.path.join(tmp, 'real_superseded', 'CX', 'keep_0.9_0@umap2', 'cellrank'))
        assert tags_of(lines, 'keep_0.9_0@umap2') == {'palantir', 'statot'}
        assert tags_of(lines, 'full@umap2_1') == {'palantir', 'statot'}
        # the method's own seeds, once run_real.sh runs them; PBA has none (not seeded), FateCompass's under rule 1
        lines, _, _, _ = plan(tmp, seeds=True)
        assert tags_of(lines, 'CX_12000') == {f'{t}_seed{k}' for t in RP.SEEDED for k in range(1, 5)}
        run(os.path.join(R, 'snapshot'), 'palantir_seed2', 'failed (exit 1)', log=NO_TERMINAL)
        run(os.path.join(R, 'snapshot'), 'palantir_seed3', TIMEOUT)
        lines, _, _, _ = plan(tmp, seeds=True)
        assert ('CX_12000', 'palantir_fallback_seed2') in lines
        assert ('CX_12000', 'palantir_fallback_seed3') not in lines                 # C8: none after the time limit


@keeps_paths
def test_rule1_at_L():
    """Correction C8 at L (the window's timed part): a remedied run made after a default over the time limit (by the
    rule before C8) is not the entrant's result, so rule 2 leaves out the entrant's perturbed runs; a default killed at
    its cap has no remedy to wait for; Palantir's default without an estimate for an end waits for its remedy, whose
    run is the entrant's result."""
    with tempfile.TemporaryDirectory() as tmp:
        RP.PATHS.update(inputs=os.path.join(tmp, 'inputs'), perturbed=os.path.join(tmp, 'pert'),
                        timed=os.path.join(tmp, 'timed'), runs=os.path.join(tmp, 'real'),
                        superseded=os.path.join(tmp, 'real_superseded'))
        snap = os.path.join(tmp, 'inputs', 'CX_12000')
        inputs(snap)
        for tag in ('keep_0.9_0@pca', 'keep_0.5_0@pca'):
            inputs(os.path.join(tmp, 'pert', 'CX_12000', tag))
        T, R = os.path.join(tmp, 'timed', 'CX'), os.path.join(tmp, 'real', 'CX')
        for t in RP.ENTRANTS:
            run(T, t, {'cellrank': TIMEOUT, 'palantir': 'finished',
                       'pba': 'killed by the memory limit (journal: OOM at the cap)'}.get(t, 'finished'),
                estimates='end' if t == 'palantir' else True)
        run(T, 'cellrank_remedy_direct')                   # made at L by the rule before C8, after the time limit
        run(os.path.join(R, 'keep_0.9_0@pca'), 'cellrank')  # a perturbed run made before the defaults
        RP._INPUTS.clear()
        assert not RP.defaults_known(('CX',))              # Palantir's remedy at L not yet made
        assert RP.outcome(snap, T, 'cellrank') is False    # the remedied run made is not the entrant's result
        assert RP.outcome(snap, T, 'palantir') is None
        run(T, 'palantir_fallback')
        RP._INPUTS.clear()
        assert RP.defaults_known(('CX',))                  # no remedy to wait for after CellRank's or PBA's
        assert RP.outcome(snap, T, 'palantir') is True and RP.outcome(snap, T, 'pba') is False
        lines, _, known, _ = plan(tmp)
        assert known and not [x for x in lines if x[1] in ('cellrank', 'pba', 'cellrank_remedy_direct')], lines
        assert tags_of(lines, 'keep_0.9_0@pca') == set(RP.RERUN) - {'cellrank', 'pba'}
        for tag in ('keep_0.9_0@pca', 'keep_0.5_0@pca'):
            v = RP.verdict(os.path.join(R, tag), 'cellrank')
            assert v.startswith('not run: rule 2 (deviation 4'), (tag, v)
        assert os.path.exists(os.path.join(tmp, 'real_superseded', 'CX', 'keep_0.9_0@pca', 'cellrank', 'run_status.json'))


@keeps_paths
def test_over_time_while_sharing():
    """Correction C11 (section 8.3: "A run that exceeds its time limit while sharing the machine is repeated alone
    before it is called unfinished"): a run over its limit outside the window (its record's 'alone' 0) is listed for
    the window's further part and not taken as made; no remedied run follows it; in an embedding, the draws that depend
    on its run on all cells there are neither listed nor moved until it has been made alone. A run over its limit alone
    (its record's 'alone' 1) is unfinished: a result, listed nowhere."""
    with tempfile.TemporaryDirectory() as tmp:
        RP.PATHS.update(inputs=os.path.join(tmp, 'inputs'), perturbed=os.path.join(tmp, 'pert'),
                        timed=os.path.join(tmp, 'timed'), runs=os.path.join(tmp, 'real'),
                        superseded=os.path.join(tmp, 'real_superseded'))
        snap = os.path.join(tmp, 'inputs', 'CX_12000')
        inputs(snap)
        for tag in ('keep_0.9_0@pca', 'keep_0.9_1@pca', 'full@umap2', 'keep_0.9_0@umap2'):
            inputs(os.path.join(tmp, 'pert', 'CX_12000', tag))
        T, R = os.path.join(tmp, 'timed', 'CX'), os.path.join(tmp, 'real', 'CX')
        for t in RP.ENTRANTS:
            run(T, t, alone=1)                                       # every default at L finished, in the window
        run(os.path.join(R, 'keep_0.9_0@pca'), 'cellrank', TIMEOUT, alone=0)   # over the limit while sharing
        run(os.path.join(R, 'keep_0.9_1@pca'), 'cellrank', TIMEOUT, alone=1)   # over the limit alone: unfinished
        run(os.path.join(R, 'full@umap2'), 'cellrank', TIMEOUT, alone=0)       # its run on all cells in the 2-D UMAP
        run(os.path.join(R, 'keep_0.9_0@umap2'), 'cellrank')                   # one of the draws there, made before
        RP._INPUTS.clear()
        assert RP.defaults_known(('CX',))
        assert RP.over_time_sharing(os.path.join(R, 'keep_0.9_0@pca'), 'cellrank')
        assert not RP.over_time_sharing(os.path.join(R, 'keep_0.9_1@pca'), 'cellrank')
        assert RP.outcome(os.path.join(tmp, 'pert', 'CX_12000', 'full@umap2'), os.path.join(R, 'full@umap2'),
                          'cellrank') is None                      # not yet known: repeated alone first
        lines, further, known, _ = plan(tmp)
        assert known
        assert {('real/CX/keep_0.9_0@pca', 'cellrank'), ('real/CX/full@umap2', 'cellrank')} <= further, further
        assert ('real/CX/keep_0.9_1@pca', 'cellrank') not in further
        assert not [x for x in lines if x[1].startswith('cellrank') and x[0] in
                    ('keep_0.9_0@pca', 'keep_0.9_1@pca', 'full@umap2', 'keep_0.9_0@umap2')], lines  # nor its remedy
        assert RP.verdict(os.path.join(R, 'keep_0.9_0@umap2'), 'cellrank') == 'finished'          # the draw not moved
        assert not os.path.exists(os.path.join(tmp, 'real_superseded', 'CX', 'keep_0.9_0@umap2'))
        assert ('keep_0.9_0@pca', 'palantir') in lines              # the other entrants' runs listed as before


def plan2(tmp, datasets):
    RP._INPUTS.clear()
    p = RP.Plan(read=True)
    RP.tier2(p, datasets)
    rel = lambda x: os.path.relpath(x, tmp)  # noqa: E731
    return {(rel(f).split('/', 3)[-1], r.split('/')[-2], t) for _, f, r, t in
            [(d, f, os.path.relpath(r, tmp), t) for d, f, r, t in p.lines]}, p


@keeps_paths
def test_tier2():
    """Deviation 5: the time tier only where a record has sampling times; the perturbed runs of tier 2 after every one
    of its runs on all cells; claim 1's draws and the end cluster's depletion only."""
    with tempfile.TemporaryDirectory() as tmp:
        RP.PATHS.update(inputs=os.path.join(tmp, 'inputs'), perturbed=os.path.join(tmp, 'pert'),
                        timed=os.path.join(tmp, 'timed'), runs=os.path.join(tmp, 'real'),
                        superseded=os.path.join(tmp, 'real_superseded'))
        inputs(os.path.join(tmp, 'inputs', 'T1_12000'), dict(tier='2', time_tier=dict(status='not run: no sampling times (deviation 5)')))
        inputs(os.path.join(tmp, 'inputs', 'T4_12000'), dict(tier='2', time_tier=dict(status="run on the record's days (deviation 5)")))
        for ds in ('T1', 'T4'):
            for tag in ('keep_0.9_0@pca', 'full@umap2', 'keep_0.9_0@umap2', 'deplete_A_0.5_0@pca'):
                inputs(os.path.join(tmp, 'pert', f'{ds}_12000', tag))
        lines, p = plan2(tmp, ('T1', 'T4'))
        snap = {(ds, t) for tag, ds, t in lines if tag.endswith('_12000')}
        assert {t for ds, t in snap if ds == 'T1'} == set(RP.RERUN) - {'moscot', 'wot'}
        assert {t for ds, t in snap if ds == 'T4'} == set(RP.RERUN)
        for t in ('moscot', 'wot'):
            v = RP.verdict(os.path.join(tmp, 'real', 'T1', 'snapshot'), t)
            assert v.startswith('not run: no sampling times (deviation 5'), v
        assert not [x for x in lines if not x[0].endswith('_12000')]        # the perturbed runs wait
        for ds in ('T1', 'T4'):
            for t in RP.RERUN:
                if ds == 'T1' and t in ('moscot', 'wot'):
                    continue
                run(os.path.join(tmp, 'real', ds, 'snapshot'), t, 'failed (exit 1)' if (ds, t) == ('T4', 'pba') else 'finished')
        lines, p = plan2(tmp, ('T1', 'T4'))
        assert {(tag, t) for tag, ds, t in lines if ds == 'T1'} == (
            {('keep_0.9_0@pca', t) for t in RP.CLAIM1} | {('full@umap2', t) for t in RP.CLAIM1} |
            {('deplete_A_0.5_0@pca', t) for t in RP.CLAIM3})
        assert not [x for x in lines if x[2] in ('moscot', 'wot')]          # no time tier in claim 1 or depletion
        assert not [x for x in lines if x[1] == 'T4' and x[2] == 'pba']      # rule 2 on lung's PBA
        v = RP.verdict(os.path.join(tmp, 'real', 'T4', 'keep_0.9_0@pca'), 'pba')
        assert v.startswith('not run: rule 2 (its run on all cells of the snapshot'), v


@keeps_paths
def test_depletion_names():
    sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
    import perturb as PB
    for man in (dict(ends=['Ery/Meg', 'Mono', 'Neutro', 'Lym'], end_cells={'Ery/Meg': 326, 'Mono': 5123, 'Neutro': 763,
                                                                        'Lym': 256}),
                dict(ends=['A', 'B'], end_cells=dict(A=40, B=40))):
        want = [PB.tag(s) for s in PB.specs(man) if s.startswith(('deplete:', 'branch:'))]
        assert RP.depletion_tags(man) == want, (RP.depletion_tags(man), want)


@keeps_paths
def test_grid():
    """The settings grid (real_plan.py's grid): every entrant's settings beyond the defaults on the five datasets at L
    (42 each, 210 in all), none listed again once made; rule 1 by setting (a setting's run stopped by the tool's own
    check, or Palantir's that finished without an estimate for an end, gets the default's remedy under the setting's
    name; none after the time limit or another error, correction C8); no rule 2 (a setting is no perturbation: listed
    whatever the defaults did)."""
    with tempfile.TemporaryDirectory() as tmp:
        RP.PATHS.update(inputs=os.path.join(tmp, 'inputs'), grid=os.path.join(tmp, 'grid'),
                        discovery=os.path.join(tmp, 'disc'), timed=os.path.join(tmp, 'timed'))
        for ds in RP.GRID:
            inputs(RP.grid_inputs(ds), dict(dataset=ds))
        RP._INPUTS.clear()
        p = RP.Plan(read=True)
        RP.grid(p)
        assert len(p.lines) == 210 and len({(d, t) for d, _, _, t in p.lines}) == 210
        for ds in RP.GRID:
            names = [t for d, _, _, t in p.lines if d == ds]
            assert len(names) == 42 and names[:4] == ['cellrank_CR-2', 'cellrank_CR-3', 'cellrank_CR-4', 'cellrank_CR-5']
        runs = os.path.join(tmp, 'grid', 'C2')
        run(runs, 'cellrank_CR-2', 'failed (exit 1)', log=NEGATIVE)   # stopped by its own check
        run(runs, 'palantir_PAL-2', estimates='end')                  # finished, no estimate for an end
        run(runs, 'cellrank_CR-3', TIMEOUT)                           # C8: no remedy after the time limit
        run(runs, 'palantir_PAL-3', 'failed (exit 1)', log=ARPACK)    # C8: nor after another error
        run(runs, 'scrl_SCRL-2')
        run(runs, 'pba_PBA-A1', 'failed (exit 1)')                    # no remedy for PBA
        RP._INPUTS.clear()
        p = RP.Plan(read=True)
        RP.grid(p, ('C2',))
        names = {t for _, _, _, t in p.lines}
        assert {'cellrank_remedy_direct_CR-2', 'palantir_fallback_PAL-2'} <= names
        assert not names & {'cellrank_CR-2', 'palantir_PAL-2', 'cellrank_CR-3', 'palantir_PAL-3', 'scrl_SCRL-2',
                            'pba_PBA-A1', 'cellrank_remedy_direct_CR-3', 'palantir_fallback_PAL-3'}
        assert len(names) == 42 - 6 + 2
        assert RP.split_name('palantir_fallback_PAL-2_seed3') == ('palantir_fallback', '_PAL-2_seed3')
        assert RP.split_name('cellrank_CR-2') == ('cellrank', '_CR-2') and RP.split_name('scrl_seed1') == ('scrl', '_seed1')
        # the discovery snapshots' folders and the confirmation datasets' (the grid's inputs)
        assert RP.grid_inputs('celltag').endswith('disc/celltag/limit_12000_0@pca')
        assert RP.grid_inputs('C5').endswith('inputs/C5_12000')


@keeps_paths
def test_media():
    """The cytokine experiment's five media: claim 3's seven entrants on each medium's snapshot, rule 2 by each
    entrant's run at the defaults on C2's snapshot at L (read), rule 1 on each medium's own runs, a medium not built
    waiting."""
    with tempfile.TemporaryDirectory() as tmp:
        RP.PATHS.update(inputs=os.path.join(tmp, 'inputs'), timed=os.path.join(tmp, 'timed'), runs=os.path.join(tmp, 'real'),
                        superseded=os.path.join(tmp, 'real_superseded'))
        inputs(os.path.join(tmp, 'inputs', 'C2_12000'))
        for med in RP.MEDIA[:-1]:                                     # SCF not built
            inputs(os.path.join(tmp, 'inputs', f"C2_{med.replace(' ', '_')}_12000"))
        timed = os.path.join(tmp, 'timed', 'C2')
        for t in RP.CLAIM3:
            run(timed, t, 'failed (exit 1)' if t in ('pba', 'cellrank') else 'finished',
                log=NEGATIVE if t == 'cellrank' else None)
        run(timed, 'cellrank_remedy_direct')                          # rule 1 at L: CellRank's remedied run finished
        RP._INPUTS.clear()
        p = RP.Plan(read=True)
        RP.media(p)
        got = {(os.path.basename(r), t) for _, _, r, t in p.lines}
        want = {(f"medium_{m.replace(' ', '_')}", t) for m in RP.MEDIA[:-1] for t in RP.CLAIM3 if t != 'pba'}
        assert got == want, sorted(got ^ want)
        assert any('SCF is not built' in w for w in p.waiting)
        for m in RP.MEDIA[:-1]:
            v = RP.verdict(os.path.join(tmp, 'real', 'C2', f"medium_{m.replace(' ', '_')}"), 'pba')
            assert v.startswith('not run: rule 2'), v
        runs = os.path.join(tmp, 'real', 'C2', 'medium_Epo')
        run(runs, 'palantir', estimates='end')                        # finished, no estimate for an end
        run(runs, 'cellrank', TIMEOUT)                                # C8: no remedy after the time limit
        RP._INPUTS.clear()
        p = RP.Plan(read=True)
        RP.media(p)
        epo = {t for _, _, r, t in p.lines if r == runs}
        assert 'palantir_fallback' in epo and not epo & {'palantir', 'cellrank', 'cellrank_remedy_direct'}, epo


if __name__ == '__main__':
    test_plan()
    print('ok  test_plan')
    test_rule1_at_L()
    print('ok  test_rule1_at_L')
    test_over_time_while_sharing()
    print('ok  test_over_time_while_sharing')
    test_depletion_names()
    print('ok  test_depletion_names')
    test_tier2()
    print('ok  test_tier2')
    test_grid()
    print('ok  test_grid')
    test_media()
    print('ok  test_media')
