"""The confirmation scorer (benchmark/confirm/score.py) on the discovery data, against the scores stage B and stage C
computed there (the coordinating session's request of 2026-11-27, point 4: its agreement on the discovery data before
it reads any run of the confirmation data). The scorer is given the truth those stages used (benchmark/truth.py's load,
the culture's and CellTag's own definitions) and their runs, and must give their numbers:

  at L        stage C's dry run at L = 12,000 cells (benchmark/stagec/score_limit.py, limit_dryrun_L12000.json), both
              minima: each run's verdict, coverage, skill and its interval, skill over the covered cells, coverage of
              the earliest third and claim 2's quantities there with their intervals and reading; the reference
              trained on clones; LineageOT over its held-out clones. Stage C trained the reference on the scored cells
              at each minimum; section 3.3 trains it at the primary minimum, as the scorer does for the confirmation
              data, so at the minimum of 5 the check gives it stage C's reference, and prints beside what the
              protocol's reference changes there (claim 2 is decided at the primary minimum);
  full size   stage B's dry run (benchmark/stageb/score_dryrun.py, scores_min2.json and scores.json): every quantity
              of each run's row (the skill and its forms, the calibration, the reliability curve, c_ref, S2, claim
              2's block, the neutrophil-or-monocyte task), the reference's row and LineageOT's;
  perturbed   stage B's perturbed runs at full size (benchmark/stageb/score_perturbed.py, perturbed/scores.json): the
              coverage, change, spread, scale-free change, kept fraction and response index of each;
  draws       stage C's draws on the discovery data (benchmark/stagec/counts.py, counts.json, its per-draw values,
              rounded there to 5 decimals): the cells kept at 90% and 50%, claim 1's paired ratio, the UMAP's seed,
              depletion of the end cluster and of the whole branch, the method's own seed, the root, the pseudotime;
  claim 1     stage C's claim 1 at L (benchmark/stagec/claim1_dev.py, claim1_dev/L.json): each entrant's ratios and
              coverages per draw and spreads, and decide.claim1_dataset's dataset-level result.
  mixing      stage C's mixing ratio on the culture (counts.py's kind 'mixing'): each run's index per draw at 50%, the
              coverage of the Lin-Kit+Sca1+ population's scored cells and each end population's kept fraction (score.mixing_draw);
  claim 2     stage C's decision dry run (decide_dryrun.py, decision_dryrun.json): claim 2's entrants, D, E, the
              reference condition and eligibility (score.claim2). Beside, with no earlier value: claim 1's and claim
              2's variances for the summary beside their tests (score.claim1_variance, score.claim2).
It does not exercise score.truth(): the truth here is benchmark/truth.py's, the discovery data's own definitions.
score.truth() is checked by the scorer's own tests (benchmark/tests/test_confirm_score.py: known answers on synthetic
files, and the cytokine experiment's truth against a count written from the raw GEO files alone).
Writes results/benchmark/confirm/scorer_check.{json,md}. Reads no run of the confirmation data.
Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/score_check.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import score as SC  # noqa: E402

T, S, DEC = SC.T, SC.S, SC.DEC
STAGEB = os.path.join(ROOT, 'results', 'benchmark', 'stageb')
STAGEC = os.path.join(ROOT, 'results', 'benchmark', 'stagec')
OUT = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'scorer_check')
TOL = 1e-9                          # the same code on the same inputs: equal but for the order of float sums
TOL_ROUNDED = 5.0001e-6             # counts.json rounds its per-draw values to 5 decimals
LIMIT_ROWS = ('cellrank', 'cellrank_remedy_direct', 'palantir', 'palantir_fallback', 'pba', 'fatecompass', 'statot',
              'stemnet', 'slingshot', 'scrl', 'moscot', 'wot', 'prescient', 'lineageot', 'floor_absorption',
              'floor_centroid')
NEU_MONO = {'larry': ('Neutrophil', 'Monocyte')}


def flat(x, pre=''):
    """A nested record as {path: value}, numbers as floats."""
    out = {}
    if isinstance(x, dict):
        for k, v in x.items():
            out.update(flat(v, f'{pre}.{k}' if pre else str(k)))
    elif isinstance(x, (list, tuple)):
        for i, v in enumerate(x):
            out.update(flat(v, f'{pre}[{i}]'))
    elif isinstance(x, (bool, np.bool_)) or x is None or isinstance(x, str):
        out[pre] = x
    else:
        out[pre] = float(x)
    return out


F4_GROUPS = ('at L (score_limit.py)', 'full size (score_dryrun.py)')
F4_KEYS = __import__('re').compile(r'^c2_early_third\.(\w+_ci95(\[\d\])?|draws_undefined(\.\w+)?)$')


class Tally:
    def __init__(self):
        self.groups = {}

    def compare(self, group, where, ours, theirs, tol=TOL, keys=None):
        """Every value of their record (or of the keys given) against ours. In the rows' groups, for an entrant
        covering part of the earliest third's clones, the claim-2 block's intervals and shares of undefined draws are
        not compared (finding F4: the scorer draws all of the earliest third's clones, the draws of D and E; stages B
        and C drew the covered clones, the same draws where every clone is covered), and counted."""
        g = self.groups.setdefault(group, dict(values=0, max_abs_difference=0.0, mismatches=[]))
        a, b = flat(SC.jsonable(ours)), flat(SC.jsonable(theirs))
        blk = (ours or {}).get('c2_early_third') if isinstance(ours, dict) else None
        part = bool(blk) and blk.get('clones') is not None and blk['clones'] < blk.get('clones_drawn', blk['clones'])
        for k, v in b.items():
            if keys is not None and not any(k == x or k.startswith(x + '.') or k.startswith(x + '[') for x in keys):
                continue
            if group in F4_GROUPS and part and F4_KEYS.match(k):    # the same draws where every clone is covered
                g['not_compared_finding_f4'] = g.get('not_compared_finding_f4', 0) + 1
                continue
            g['values'] += 1
            w = a.get(k, '<missing>')
            if isinstance(v, float) and isinstance(w, float):
                if np.isnan(v) and np.isnan(w):
                    continue
                d = abs(v - w)
                g['max_abs_difference'] = max(g['max_abs_difference'], d)
                if not d <= tol:
                    g['mismatches'].append(f'{where}: {k}: ours {w!r}, theirs {v!r}')
            elif v != w and not (v is None and isinstance(w, float) and np.isnan(w)):
                g['mismatches'].append(f'{where}: {k}: ours {w!r}, theirs {v!r}')


def dev_held(ds, t, min_later):
    dev_file = SC.SD.DEV_CLONES_EXTENDED[ds] if ds in SC.SD.DEV_CLONES_EXTENDED and min_later < 5 \
        else SC.SD.DEV_CLONES[ds]
    with open(dev_file) as fh:
        dev = set(int(c) for c in json.load(fh)['development'])
    return np.flatnonzero(~np.isin(T.read_obs(ds)['clone'][t['rows']], list(dev)))


def at_limit(tally, notes):
    with open(os.path.join(STAGEC, 'limit_dryrun_L12000.json')) as fh:
        theirs = json.load(fh)
    for ds in ('celltag', 'larry'):
        snap = SC.Snapshot(os.path.join(STAGEB, 'perturbed', ds, 'limit_12000_0@pca'))
        runs = os.path.join(STAGEB, 'dryrun', ds, 'perturbed', 'limit_12000_0@pca')
        tp = T.load(ds, SC.PRIMARY)
        for ml in (2, 5):
            t = T.load(ds, ml)
            r = snap.pos(t['rows'])
            y = t['counts'] / t['counts'].sum(1, keepdims=True)
            mhat_c = T.clone_reference(snap.array('pca50.npy')[r], y, t['clone_of_row'])    # stage C's
            acc = SC.Accuracy(t, snap, mhat_c, NEU_MONO.get(ds))
            res = SC.rows_with_verdict(acc, runs, None, LIMIT_ROWS, {'lineageot': dev_held(ds, t, ml)})
            ref = acc.score(acc.mhat)
            res['reference trained on clones'] = dict(verdict='computed', **ref)
            want = theirs[f'{ds}_min{ml}']['at_limit']
            for tool, rec in want['rows'].items():
                ours = res.get(tool, {})
                if tool == 'lineageot' and 'held_out_cells' in rec:
                    ours = dict(ours, held_out_cells=ours.get('cells'))
                if 'skill_ci95' not in rec:               # stage C gives an interval over all scored cells only
                    ours = {k: v for k, v in ours.items() if k != 'skill_ci95'}
                tally.compare('at L (score_limit.py)', f'{ds} min {ml} {tool}', ours, rec)
            tally.compare('at L (score_limit.py)', f'{ds} min {ml} header',
                          dict(scored_cells=len(t['rows']), scored_clones=len(acc.ucl), snapshot_cells=snap.n),
                          {k: want[k] for k in ('scored_cells', 'scored_clones', 'snapshot_cells')})
            if ml != SC.PRIMARY:                          # beside: the protocol's reference (section 3.3)
                proto = SC.Accuracy(t, snap, SC.reference(tp, snap, t['rows']), NEU_MONO.get(ds))
                moved = {}
                for tool in LIMIT_ROWS:
                    P, v = SC.run_of(runs, tool, acc.ends, snap.n)
                    if P is None:
                        continue
                    a, b = acc.score(P[acc.r]), proto.score(P[proto.r])
                    if a is None or b is None or not a.get('c2_early_third') or not b.get('c2_early_third'):
                        continue
                    moved[tool] = {k: [a['c2_early_third'][k], b['c2_early_third'][k]]
                                   for k in ('c_ref', 'sd_ratio', 'cov_my', 'reading')}
                notes[f'{ds}_min{ml}_reference_at_primary_minimum'] = moved


def full_size(tally):
    for ds in ('celltag', 'larry'):
        snap = SC.Snapshot(T.inputs_dir(ds))
        base = os.path.join(STAGEB, 'dryrun', ds)
        for ml, f in ((2, 'scores_min2.json'), (5, 'scores.json')):
            with open(os.path.join(base, f)) as fh:
                theirs = json.load(fh)
            t = T.load(ds, ml)
            acc = SC.Accuracy(t, snap, T.primary_reference(ds, t['rows']), NEU_MONO.get(ds))
            names = [r['tool'] for r in theirs['results'] if r['tool'] in os.listdir(base)
                     and os.path.isdir(os.path.join(base, r['tool']))]
            held = dev_held(ds, t, ml)
            res = SC.rows_with_verdict(acc, base, None, names, {'lineageot': held})
            # LineageOT (section 3.3): the dry run's folder, or CellTag's include-check run where no dry run was made
            # (as score_dryrun.py reads it)
            lot_base = base if os.path.isdir(os.path.join(base, 'lineageot')) else os.path.join(STAGEB, 'include')
            lot = SC.rows_with_verdict(acc, lot_base, None, ['lineageot'], {'lineageot': held})['lineageot']
            ref = acc.score(acc.mhat)
            res['reference_trained_on_clones'] = dict(verdict='reference (cross-fitted by clone)', **ref)
            res['reference_trained_on_clones (held-out clones)'] = dict(verdict='reference, over the same cells as '
                                                                                'LineageOT', **acc.score(acc.mhat, held))
            res['lineageot (reference; held-out clones)'] = lot
            for rec in theirs['results']:
                tool = rec['tool']
                ours = res.get(tool)
                if ours is None:
                    continue
                skip = ('verdict', 'reliability', 'c_ref_lineageot_heldout', 'c_ref_heldout',
                        'c2_c_ref_lineageot_heldout')
                want = {k: v for k, v in rec.items() if k not in skip}
                if 'finished, no estimate' in str(rec.get('verdict')):
                    continue
                if 'coverage' in want and want.get('coverage') == 0.0 and 'skill' not in ours:
                    continue
                tally.compare('full size (score_dryrun.py)', f'{ds} min {ml} {tool}',
                              {k: v for k, v in ours.items() if k != 'tool'}, {k: v for k, v in want.items()
                                                                                if k != 'tool'})
                if 'reliability' in rec and 'reliability' in ours:
                    tally.compare('full size (score_dryrun.py)', f'{ds} min {ml} {tool} reliability',
                                  ours['reliability'], rec['reliability'])
            tally.compare('full size (score_dryrun.py)', f'{ds} min {ml} header',
                          dict(acc.header(), dataset=ds),
                          {k: theirs[k] for k in ('scored_cells', 'scored_clones', 'floor_abundance',
                                                  'floor_score_mean', 'rows_with_a_single_cell_stratum',
                                                  'plugin_overcorrection', 'early_third')})


REFUSED_F1 = []          # stage B's or C's records the scorer refuses as not yet a result (finding F1), each named
# the exception lives here, not in the scorer (the coordinating session, 2026-11-29): the one stage B record the scorer
# is expected to refuse, by the run's name: the culture's keep_0.9_0 Waddington-OT run (an out-of-memory kill below its
# cap), which stage B read as no finished run
EXPECTED_F1 = {('larry', 'keep_0.9_0', 'wot')}
# stage B's attempts kept beside a run are named <tool>_run<k>_<why> (its own layout, the check's expectation; the
# scorer matches the stage D drivers' exact naming, H6)
SC.ATTEMPT = __import__('re').compile(r'^.+_run\d+_[a-z][a-z0-9_]*$')
# stage B's records the scorer refuses and stage B read as no finished run (H5: without the wrapper's 'alone' or cap;
# F1: the out-of-memory kill below its cap), by each run's path: read as stage B read them, each one met recorded
EXPECTED_STAGEB = ('dryrun/larry/perturbed/keep_0.9_0/wot', 'dryrun/larry/lineageot', 'dryrun/larry/pba',
                   'dryrun/larry/slingshot', 'dryrun/larry/statot', 'dryrun/celltag/perturbed/full@umap2_4/cellrank',
                   'dryrun/celltag/perturbed/keep_0.9_0@umap2/cellrank') + tuple(
    # H2: CellRank stopped at its own check where stage B made no remedy (stage B read the entrant as no finished run)
    f'dryrun/{x}/cellrank_remedy_direct' for x in (
        'larry/perturbed/full@pca', 'larry/perturbed/keep_0.5_1@pca', 'larry/perturbed/keep_0.9_1@pca',
        'larry/perturbed/keep_0.9_2@pca', 'larry/perturbed/keep_0.9_3@pca', 'larry/perturbed/keep_0.9_4@pca',
        'larry/perturbed/pseudotime_palantir@pca', 'larry/perturbed/root_1@pca', 'larry/perturbed/root_2@pca',
        'celltag/perturbed/full@umap2_1', 'celltag/perturbed/full@umap2_2', 'celltag/perturbed/full@umap2_3',
        'celltag/perturbed/full@umap3', 'celltag/perturbed/keep_0.9_0@umap3', 'celltag/perturbed/keep_0.9_4@umap2'))
SC.EXPECTED_REFUSALS = {os.path.realpath(os.path.join(STAGEB, x)): 'stage B: no finished run' for x in EXPECTED_STAGEB}


def perturbed_full(tally):
    for ds in ('celltag', 'larry'):
        with open(os.path.join(STAGEB, 'dryrun', ds, 'perturbed', 'scores.json')) as fh:
            theirs = json.load(fh)
        t = T.load(ds)
        D = SC.Dataset(T.inputs_dir(ds), os.path.join(STAGEB, 'dryrun', ds), os.path.join(STAGEB, 'perturbed', ds),
                       os.path.join(STAGEB, 'dryrun', ds, 'perturbed'), t['rows'], t['clone_of_row'], t['ends'])
        for rec in theirs:
            try:
                ours = D.perturbed(rec['perturbation'], rec['tool'])
            except SC.NotAResultYet as e:      # finding F1: a record not yet a result is refused; stage B read it as
                name = (ds, rec['perturbation'], rec['tool'])          # no finished run on that side: expected by name
                tally.compare('perturbed at full size (score_perturbed.py)',
                              f"{ds} {rec['perturbation']} {rec['tool']} (refused by the scorer, finding F1)",
                              dict(no_finished_run=True, expected=name in EXPECTED_F1),
                              dict(no_finished_run='note' in rec, expected=True))
                REFUSED_F1.append(dict(group='perturbed at full size', dataset=ds, perturbation=rec['perturbation'],
                                       tool=rec['tool'], why=str(e)))
                continue
            ours = dict(ours, run_full=ours.get('run_all'), verdict_full=ours.get('verdict_all'),
                        spread_full=ours.get('spread_all'))
            keys = [k for k in rec if k not in ('perturbation', 'tool')]
            if 'note' in rec:                  # a side with no finished run: stage B names the default and its verdict
                assert 'note' in ours, rec
                for side in ('full', 'perturbed'):
                    if ours[f'run_{side}'] is None:
                        ours[f'run_{side}'] = rec['tool']
                        ours[f'verdict_{side}'] = ours[f'verdict_{side}'].split(': ', 1)[1] \
                            if ours[f'verdict_{side}'].startswith(rec['tool'] + ': ') else ours[f'verdict_{side}']
                keys = [k for k in keys if k != 'note']
            tally.compare('perturbed at full size (score_perturbed.py)', f"{ds} {rec['perturbation']} {rec['tool']}",
                          ours, rec, keys=keys)
    unexpected = sorted((x['dataset'], x['perturbation'], x['tool']) for x in REFUSED_F1)
    tally.compare('perturbed at full size (score_perturbed.py)', 'refusals outside the expected, by the run\'s name',
                  dict(unexpected=[list(x) for x in unexpected], count=len(unexpected)), dict(unexpected=[], count=0))


def draws(tally):
    with open(os.path.join(STAGEC, 'counts.json')) as fh:
        theirs = json.load(fh)
    cache = {}
    for rec in theirs['results']:
        ds, tool = rec['dataset'], rec['tool']
        if ds not in cache:
            t = T.load(ds, SC.PRIMARY)
            full = os.path.join(STAGEB, 'perturbed', ds, 'full@pca')
            runs = os.path.join(STAGEB, 'dryrun', ds, 'perturbed')
            cache[ds] = SC.Dataset(full, os.path.join(runs, 'full@pca'), os.path.join(STAGEB, 'perturbed', ds), runs,
                                   t['rows'], t['clone_of_row'], t['ends'], seeds_runs=os.path.join(runs, 'full@pca'))
        D = cache[ds]
        for k in rec['kinds']:
            kind, want = k['kind'], k['per_draw']
            ours = []
            if kind.startswith('fraction_'):
                frac = kind.split('_')[1]
                ids = k.get('ids') or range(len(want))
                seeds = [s for s in range(10) if os.path.isdir(os.path.join(D.runs_root, f'keep_{frac}_{s}@pca'))]
                ours = [D.perturbed(f'keep_{frac}_{s}@pca', tool).get('scale_free_change') for s in seeds]
                ours = [x for x in ours if x is not None][:len(want)]
            elif kind == 'c1_ratio':
                Fp, Fu = D.at(None, tool), D.at('full@umap2', tool)
                for s in k['seeds']:
                    cp = SC.compare(Fp, D.at(f'keep_0.9_{s}@pca', tool))['scale_free_change']
                    cu = SC.compare(Fu, D.at(f'keep_0.9_{s}@umap2', tool))['scale_free_change']
                    ours.append(cu / cp)
            elif kind == 'embedding_seed':
                ours = [D.perturbed(f'full@umap2_{u}', tool).get('scale_free_change') for u in range(1, 5)
                        if os.path.isdir(os.path.join(D.runs_root, f'full@umap2_{u}'))]
                ours = [x for x in ours if x is not None]
            elif kind == 'depletion':
                form = 'deplete' if k['form'] == 'end cluster only' else 'branch'
                ours = [D.perturbed(f"{form}_{k['end']}_0.5_{s}@pca", tool).get('response_index') for s in range(3)
                        if os.path.isdir(os.path.join(D.runs_root, f"{form}_{k['end']}_0.5_{s}@pca"))]
                ours = [x for x in ours if x is not None]
            elif kind == 'own_seed':
                ours = [SC.compare(D.at(None, tool), D.seed(tool, s))['scale_free_change'] for s in (1, 2)]
                ours = [x for x in ours if x is not None]
            elif kind == 'root':
                ours = [D.perturbed(f'root_{s}@pca', tool).get('scale_free_change') for s in (1, 2)]
                ours = [x for x in ours if x is not None]
            elif kind == 'pseudotime':
                ours = [D.perturbed('pseudotime_palantir@pca', tool).get('scale_free_change')]
            elif kind == 'mixing':
                continue                              # the culture's mixing ratio: section 6.3, scored apart
            else:
                raise ValueError(kind)
            label = kind + (f" ({k['form']}, {k['end']})" if 'form' in k else '')
            tally.compare('draws (counts.py)', f'{ds} {tool} {label}', [round(float(x), 5) for x in ours], want,
                          tol=TOL_ROUNDED)
            tally.compare('draws (counts.py)', f'{ds} {tool} {label} coverage',
                          [round(c, 4) for c in coverages(D, tool, k)], k['coverage'] or [], tol=5.0001e-5)


def coverages(D, tool, k):
    kind = k['kind']
    if kind.startswith('fraction_'):
        frac = kind.split('_')[1]
        tags = [f'keep_{frac}_{s}@pca' for s in range(10) if os.path.isdir(os.path.join(D.runs_root,
                                                                                         f'keep_{frac}_{s}@pca'))]
        out = [D.perturbed(tg, tool).get('covered_in_both') for tg in tags]
    elif kind == 'c1_ratio':
        Fp, Fu = D.at(None, tool), D.at('full@umap2', tool)
        out = [min(SC.compare(Fp, D.at(f'keep_0.9_{s}@pca', tool))['covered_in_both'],
                   SC.compare(Fu, D.at(f'keep_0.9_{s}@umap2', tool))['covered_in_both']) for s in k['seeds']]
    elif kind == 'embedding_seed':
        out = [D.perturbed(f'full@umap2_{u}', tool).get('covered_in_both') for u in range(1, 5)
               if os.path.isdir(os.path.join(D.runs_root, f'full@umap2_{u}'))]
    elif kind == 'depletion':
        form = 'deplete' if k['form'] == 'end cluster only' else 'branch'
        out = [D.perturbed(f"{form}_{k['end']}_0.5_{s}@pca", tool).get('covered_in_both') for s in range(3)
               if os.path.isdir(os.path.join(D.runs_root, f"{form}_{k['end']}_0.5_{s}@pca"))]
    elif kind == 'own_seed':
        out = [SC.compare(D.at(None, tool), D.seed(tool, s)).get('covered_in_both') for s in (1, 2)]
    elif kind == 'root':
        out = [D.perturbed(f'root_{s}@pca', tool).get('covered_in_both') for s in (1, 2)]
    else:
        out = [D.perturbed('pseudotime_palantir@pca', tool).get('covered_in_both')]
    return [x for x in out if x is not None][:len(k['coverage'] or [])]


def claim1_at_limit(tally, beside=None):
    with open(os.path.join(STAGEC, 'claim1_dev', 'L.json')) as fh:
        theirs = json.load(fh)
    for ds in ('celltag', 'larry'):
        t = T.load(ds, SC.PRIMARY)
        runs = os.path.join(STAGEB, 'dryrun', ds, 'perturbed')
        D = SC.Dataset(os.path.join(STAGEB, 'perturbed', ds, 'limit_12000_0@pca'),
                       os.path.join(runs, 'limit_12000_0@pca'), os.path.join(STAGEB, 'perturbed', ds), runs,
                       t['rows'], t['clone_of_row'], t['ends'], space_refs={'umap2': 'limit_12000_0@umap2'})
        ratios, run_state, detail = SC.claim1(D, (0, 1, 2), 'umap2', 'limit_12000_0+keep_0.9_{s}@pca',
                                              'limit_12000_0+keep_0.9_{s}@{space}')
        res = DEC.claim1_dataset(ratios, run_state)
        for tool, rec in theirs[ds]['entrants'].items():
            ours = dict(detail[tool], all_cells=dict(pca=detail[tool]['all_cells']['pca'],
                                                     umap2=detail[tool]['all_cells']['umap']),
                        spread=dict(pca=detail[tool]['spread']['pca'], umap2=detail[tool]['spread']['umap']),
                        draws={str(s): dict(pca=v['pca'], umap2=v['umap']) for s, v in detail[tool]['draws'].items()},
                        has_value=tool in res['entrants'], why_no_value=res['no_value'].get(tool))
            tally.compare('claim 1 at L (claim1_dev.py)', f'{ds} {tool}', ours, rec)
        tally.compare('claim 1 at L (claim1_dev.py)', f'{ds} claim1_dataset', res, theirs[ds]['claim1'])
        # beside (stage C made no bootstrap): L's variance for the summary, SE_c^2 + s_d^2 / n (score.claim1_variance,
        # which checks that its bootstrap at one weight per clone gives these ratios)
        if beside is not None:
            beside.setdefault('claim1', {})[ds] = SC.claim1_variance(D, ratios, res, (0, 1, 2), 'umap2',
                                                        'limit_12000_0+keep_0.9_{s}@pca',
                                                        'limit_12000_0+keep_0.9_{s}@{space}')


def claim1_simulated_dev(tally):
    """Claim 1 on the simulations' development seeds (score.claim1_simulated, through simulations.claim1) against
    stage C's (benchmark/stagec/claim1_dev.py sims, claim1_dev/sims.json): each seed's L, its median's entrants and their
    ratios (Wright-Fisher seeds 0-5 and LineageSim 0 and 3-5 at the calibrated level). An entrant outside the median
    (flat, or without a run) enters no L; its ratio is compared beside, where deviation 7 may move it (stage C read the
    rows as stored): returned as {seed: {entrant: [ours, stage C's]}} where they differ."""
    import simulations as SIM
    with open(os.path.join(STAGEC, 'claim1_dev', 'sims.json')) as fh:
        theirs = json.load(fh)
    sims = os.path.join(ROOT, 'results', 'benchmark', 'sims')
    members = ([('wf', os.path.join(sims, 'wf', f'wf_M100_K3_r{s}_base_s039')) for s in range(6)] +
               [('lineagesim', os.path.join(sims, 'lineagesim', f'ls_r{s}_base_b040')) for s in (0, 3, 4, 5)])
    _, per = SIM.claim1(members, os.path.join(STAGEC, 'dev_triplets', 'runs'),
                        os.path.join(STAGEC, 'claim1_dev', 'sims_inputs'), os.path.join(STAGEC, 'claim1_dev', 'sims_runs'))
    outside = {}
    for f, seeds in per.items():
        for name, r in seeds.items():
            t = theirs['per_seed'][f][name]
            med = t['median_entrants']
            tally.compare('claim 1 on the development seeds (claim1_dev.py)', name,
                          dict(L=r['L'], median_entrants=r['decision']['entrants'],
                               ratios={e: r['entrants'][e]['ratio_per_draw'][0] for e in med}),
                          dict(L=t['L'], median_entrants=med, ratios={e: t['entrants'][e]['ratio'] for e in med}))
            for e in SC.CLAIM1:
                a, b = r['entrants'][e]['ratio_per_draw'][0], t['entrants'][e]['ratio']
                if e not in med and not (a is None and b is None or a is not None and b is not None
                                         and abs(a - b) <= 1e-9 * max(1.0, abs(b))):
                    outside.setdefault(name, {})[e] = [a, b]
    return outside


def claim3_variance_culture(beside):
    """R_B and its variance on the culture's depletions at full size (score.claim3 and score.claim3_variance; the end
    cluster and the whole branch of Monocyte, three draws each, stage B's runs): printed beside, no earlier value; the
    bootstrap at one weight per clone gives each index and R_B (checked inside)."""
    t = T.load('larry', SC.PRIMARY)
    runs = os.path.join(STAGEB, 'dryrun', 'larry', 'perturbed')
    D = SC.Dataset(os.path.join(STAGEB, 'perturbed', 'larry', 'full@pca'), os.path.join(runs, 'full@pca'),
                   os.path.join(STAGEB, 'perturbed', 'larry'), runs, t['rows'], t['clone_of_row'], t['ends'])
    res3 = SC.claim3(D, [('deplete', 'Monocyte'), ('branch', 'Monocyte')])
    v = SC.claim3_variance(D, res3)
    beside['claim3_culture'] = {e: dict(R_B=res3[e]['R_B'], **{k: v[e].get(k) for k in ('s_d', 'SE_c', 'variance')})
                                for e in SC.CLAIM23 if res3[e]['R_B'] is not None}


def mixing_culture(tally):
    """The mixing ratio's index (score.mixing_draw) on the culture's three draws at 50% against stage C's (counts.py's
    kind 'mixing', its per-draw values rounded to 5 decimals): the scored cells of the Lin-Kit+Sca1+ population
    (cohort LSK, the population with more scored clones), each entrant's run on all cells at full size against its
    run on the draw; the index, the coverage of the population's scored cells and each end population's kept
    fraction. Where stage C has no value for a draw (NaN), the scorer's index is undefined or its coverage below one
    half (section 6.1's rule, which stage C applied there)."""
    with open(os.path.join(STAGEC, 'counts.json')) as fh:
        theirs = json.load(fh)
    t = T.load('larry', SC.PRIMARY)
    runs = os.path.join(STAGEB, 'dryrun', 'larry', 'perturbed')
    D = SC.Dataset(os.path.join(STAGEB, 'perturbed', 'larry', 'full@pca'), os.path.join(runs, 'full@pca'),
                   os.path.join(STAGEB, 'perturbed', 'larry'), runs, t['rows'], t['clone_of_row'], t['ends'])
    cells = np.asarray(T.read_obs('larry')['cohort'])[t['rows']] == 'LSK'
    for rec in theirs['results']:
        for k in rec['kinds']:
            if rec['dataset'] != 'larry' or k['kind'] != 'mixing':
                continue
            tool = rec['tool']
            ours = [SC.mixing_draw(D, f'mix_0.5_{s}@pca', tool, cells) for s in range(len(k['per_draw']))]
            got = [r.get('mixing_index') for r in ours]
            cov = [r.get('covered_in_both') for r in ours]
            for s, (g, w, c) in enumerate(zip(got, k['per_draw'], cov)):
                where = f'larry {tool} mix_0.5_{s}@pca'
                if w is not None and np.isfinite(w):
                    tally.compare('mixing on the culture (counts.py)', where, round(float(g), 5) if g is not None
                                  else None, w, tol=TOL_ROUNDED)
                elif not (g is None or c is None or c < 0.5):
                    tally.compare('mixing on the culture (counts.py)', where, g, 'no value (stage C)')
            tally.compare('mixing on the culture (counts.py)', f'larry {tool} coverage',
                          [round(c, 4) for c in cov], k['coverage'], tol=5.0001e-5)
            tally.compare('mixing on the culture (counts.py)', f'larry {tool} kept fractions',
                          [{e: round(v, 4) for e, v in r['kept_fraction_by_end'].items()} for r in ours],
                          k['kept_fraction_by_end'], tol=5.0001e-5)


CLAIM2_VARIANCES = {'celltag': dict(var_D=0.0010546648296427194, var_E=0.0014873293692968298, draws=2000,
                                    draws_undefined=dict(D=0, E=0)),
                    'larry': dict(var_D=0.0017675385808288277, var_E=0.0005399957655692259, draws=2000,
                                  draws_undefined=dict(D=0, E=0))}


def claim2_at_limit(tally, beside):
    """Claim 2's block on one dataset (score.claim2) on the discovery data at L, at the primary minimum, against stage
    C's decision dry run (benchmark/stagec/decide_dryrun.py, decision_dryrun.json: decide.claim2_dataset on the limit
    dry run's rows): the medians' entrants, D, E, the reference condition, eligibility, and the run each entrant's
    values come from. The variances of D and E (a bootstrap stage C did not make) are printed beside."""
    with open(os.path.join(STAGEC, 'decision_dryrun.json')) as fh:
        theirs = json.load(fh)
    for ds in ('celltag', 'larry'):
        folder = os.path.join(STAGEB, 'perturbed', ds, 'limit_12000_0@pca')
        snap = SC.Snapshot(folder)
        runs = os.path.join(STAGEB, 'dryrun', ds, 'perturbed', 'limit_12000_0@pca')
        t = T.load(ds, SC.PRIMARY)
        r = snap.pos(t['rows'])
        y = t['counts'] / t['counts'].sum(1, keepdims=True)
        acc = SC.Accuracy(t, snap, T.clone_reference(snap.array('pca50.npy')[r], y, t['clone_of_row']),
                          NEU_MONO.get(ds))
        cond = SC.claim2_condition(acc)                  # from the reference and the truth alone, before the runs
        res = SC.rows_with_verdict(acc, runs, None, LIMIT_ROWS)
        res['reference trained on clones'] = dict(verdict='computed', **acc.score(acc.mhat))
        tally.compare('claim 2 at L (decide_dryrun.py)', f'{ds} the condition, as the reference\'s own row gives it',
                      cond['cov_my_ci95'], res['reference trained on clones']['c2_early_third']['cov_my_ci95'])
        choice = {tl: SC.shares_at(folder, runs, tl, t['rows'], t['ends']) for tl in SC.CLAIM23}
        c2 = SC.claim2(acc, cond, {tl: SC.entrant_choice(res, choice[tl]) for tl in SC.CLAIM23},
                       {tl: choice[tl]['P'] for tl in SC.CLAIM23})
        tally.compare('claim 2 at L (decide_dryrun.py)', f'{ds} claim2_dataset', c2['decision'],
                      theirs['claim2']['datasets'][ds])
        used = theirs['runs_used_claim2'][ds]
        tally.compare('claim 2 at L (decide_dryrun.py)', f'{ds} runs', {tl: c2['runs'][tl] for tl in used}, used)
        # the variances, frozen from the joint bootstrap's first version (stage-e-claim2, 47c71fed): any change of the
        # draws, the weights or the medians moves them (the independent reading of 2026-11-29)
        tally.compare('claim 2 at L (the variances as first computed)', f'{ds} variances',
                      {k: c2['variance'][k] for k in ('var_D', 'var_E', 'draws', 'draws_undefined')},
                      CLAIM2_VARIANCES[ds], tol=1e-15)
        beside.setdefault('claim2', {})[ds] = dict(D=c2['decision']['D'], E=c2['decision']['E'], **c2['variance'])
        beside.setdefault('claim2_limit_values', {})[ds] = dict(c_ref=c2['c_ref'], spread=c2['spread'],
                                                                spread_all=c2.get('spread_all'))    # point 3


POINT3_NOTE = 'computed by the scorer alone: stage B has no value to compare'


def claim2_larger_culture(beside):
    """Claim 2 at 49,116 cells on the discovery data (section 9.2's comparison; score.claim2_values_at): the culture at
    its full size, 49,116 cells, from stage D's runs there (results/benchmark/staged/scale/larry, the scale part on the
    discovery input full@pca), beside its values at L (claim2_at_limit's), compared by decide's own rule
    (decide._snapshot_size: per effect, the entrants with a value at both sizes, at least three). Beside, each
    entrant's values at full size against stage B's dry run there (score_dryrun.py's scores_min2.json), where the run
    gives the dry run's shares again. No earlier value to agree with: printed beside."""
    if 'larry' not in beside.get('claim2_limit_values', {}):
        return
    t = T.load('larry', SC.PRIMARY)
    larger, detail = SC.claim2_values_at(t, os.path.join(STAGEB, 'perturbed', 'larry', 'full@pca'),
                                         os.path.join(ROOT, 'results', 'benchmark', 'staged', 'scale', 'larry'))
    # point 3 (the coordinating session, 2026-11-30): the spreads at both sizes through the confirmation path's own two
    # calls (claim2's spread_all at L, claim2_values_at's at 49,116), so that the flat line runs here on real shares
    # once; computed by the scorer alone (stage B has no value to compare): no group of the check, no change of its exit
    cmp = DEC._snapshot_size({'larry': (beside['claim2_limit_values']['larry'],
                                        dict(larger, spread_all=detail.get('spread_all')))})
    with open(os.path.join(STAGEB, 'dryrun', 'larry', 'scores_min2.json')) as fh:
        dry = {r['tool']: r for r in json.load(fh)['results']}
    vs = {}
    for e in SC.CLAIM23:
        run = detail['runs'][e]
        b = (dry.get(run) or {}).get('c2_early_third') or {}
        if larger['c_ref'][e] is not None and b.get('c_ref') is not None:
            vs[e] = dict(run=run, c_ref=[larger['c_ref'][e], b['c_ref']], spread=[larger['spread'][e], b.get('sd_ratio')])
    beside['claim2_larger_culture'] = dict(larger=larger, detail=detail, comparison=cmp, against_stage_b=vs,
                                           point3=dict(note=POINT3_NOTE, by_effect={
                                               eff: v['flat_beside']['datasets'].get('larry')
                                               for eff, v in cmp['effects'].items()}))


def claim2_values_full_size(tally):
    """score.claim2_values_at on the culture at full size as stage B's dry run made it (results/benchmark/stageb/inputs/
    larry and its runs in dryrun/larry: the reference trained on that snapshot's own principal components and clones,
    its own earliest third, rule 1, deviation 7) against the dry run's own claim-2 block (score_dryrun.py's
    scores_min2.json, c2_early_third: c_ref and the spread ratio) for every entrant with a value; and its reference
    condition against section 9.2's (333 clones in the earliest third; the interval of Cov(m, y) 0.111 to 0.147, as the
    protocol rounds it)."""
    t = T.load('larry', SC.PRIMARY)
    larger, detail = SC.claim2_values_at(t, os.path.join(STAGEB, 'inputs', 'larry'), os.path.join(STAGEB, 'dryrun', 'larry'))
    with open(os.path.join(STAGEB, 'dryrun', 'larry', 'scores_min2.json')) as fh:
        dry = {r['tool']: r for r in json.load(fh)['results']}
    n = 0
    for e in SC.CLAIM23:
        if larger['c_ref'][e] is None and larger['spread'][e] is None:
            continue
        b = (dry.get(detail['runs'][e]) or {}).get('c2_early_third') or {}
        tally.compare('claim 2 at full size (score_dryrun.py)', f"larry {e} ({detail['runs'][e]})",
                      dict(c_ref=larger['c_ref'][e], sd_ratio=larger['spread'][e]),
                      dict(c_ref=b.get('c_ref'), sd_ratio=b.get('sd_ratio')))
        n += 1
    c = detail['condition']
    tally.compare('claim 2 at full size (score_dryrun.py)', 'larry: the reference condition (section 9.2)',
                  dict(clones=c['clones'], lo=round(c['cov_my_ci95'][0], 3), hi=round(c['cov_my_ci95'][1], 3),
                       holds=c['holds'], entrants=n),
                  dict(clones=333, lo=0.111, hi=0.147, holds=True, entrants=4))


def claim1_beside_full(beside):
    """score.claim1_beside (section 9.1, beside claim 1) on the discovery data at full size (stage B's runs on the 2-D
    UMAP's seeds 1-4 with all cells and its draws at 90% there): printed beside, no earlier value (stage B's perturbed
    scores hold no run on an embedding); each change is compare's, which the perturbed group checks."""
    for ds in ('celltag', 'larry'):
        t = T.load(ds, SC.PRIMARY)                       # the primary minimum (T.load's default is the minimum of 5)
        D = SC.Dataset(T.inputs_dir(ds), os.path.join(STAGEB, 'dryrun', ds), os.path.join(STAGEB, 'perturbed', ds),
                       os.path.join(STAGEB, 'dryrun', ds, 'perturbed'), t['rows'], t['clone_of_row'], t['ends'])
        beside.setdefault('claim1_beside_full', {})[ds] = {
            e: {k: v.get(k) for k in ('seed_alone', 'at_90', 'difference', 'seeds_with_a_value', 'draws_with_a_value',
                                      'spread_on_the_embedding', 'why')}
            for e, v in SC.claim1_beside(D).items()}
        beside.setdefault('graph_overlap_full', {})[ds] = SC.graph_overlaps(D)     # R12, beside: the inputs alone


def inclusion_full_size(tally, beside):
    """score.inclusion (section 2.3, point 4) on the discovery data at full size (each dataset's own inputs, the
    reference the scorer trains there) against benchmark/reference_condition.py's results as recorded in the ledger
    (results/benchmark/reference_condition/<dataset>.json); beside, its value on the snapshot at L, where the scorer
    computes it on the confirmation data (ruling R3: benchmark/confirm/inclusion.py, at L)."""
    for ds in ('larry', 'celltag'):
        t = T.load(ds, SC.PRIMARY)
        snap = SC.Snapshot(T.inputs_dir(ds))
        r = SC.inclusion(SC.Accuracy(t, snap, SC.reference(t, snap, t['rows'])))
        with open(os.path.join(ROOT, 'results', 'benchmark', 'reference_condition', f'{ds}.json')) as fh:
            theirs = json.load(fh)
        tally.compare('section 2.3, point 4 at full size (reference_condition.py)', ds,
                      dict(skill=r['skill'], ci95=r['ci95'], met=r['condition_met'], clones=r['clones'], cells=r['cells']),
                      dict(skill=theirs['reference_skill'], ci95=theirs['ci95'], met=theirs['condition_met'],
                           clones=theirs['clones'], cells=theirs['scored_cells']))
        folder = os.path.join(STAGEB, 'perturbed', ds, f'limit_{SC.L}_0@pca')
        snap = SC.Snapshot(folder)
        beside.setdefault('inclusion_at_L', {})[ds] = SC.inclusion(SC.Accuracy(t, snap, SC.reference(t, snap, t['rows'])))


def main():
    tally, notes, beside = Tally(), {}, {}
    for step in (at_limit, full_size, perturbed_full, draws, mixing_culture, claim1_at_limit, claim1_simulated_dev,
                 claim2_at_limit, claim2_values_full_size, inclusion_full_size):
        if step is at_limit:
            step(tally, notes)
        elif step in (claim1_at_limit, claim2_at_limit, inclusion_full_size):
            step(tally, beside)
        elif step is claim1_simulated_dev:
            beside['claim1_simulated_outside_the_median'] = step(tally)
        else:
            step(tally)
        print(step.__name__, {g: (v['values'], len(v['mismatches'])) for g, v in tally.groups.items()}, flush=True)
    claim2_larger_culture(beside)                         # beside: no earlier value to agree with
    claim3_variance_culture(beside)
    claim1_beside_full(beside)
    met = sorted({os.path.relpath(x['run'], os.path.realpath(STAGEB)) for x in SC.EXPECTED_MET})
    tally.compare('perturbed at full size (score_perturbed.py)', 'the expected refusals met are expected, by name',
                  dict(unexpected=[x for x in met if x not in EXPECTED_STAGEB]), dict(unexpected=[]))
    beside['expected_refusals'] = dict(met=met, not_met=[x for x in EXPECTED_STAGEB if x not in met],
                                       why={os.path.relpath(x['run'], os.path.realpath(STAGEB)): x['why']
                                            for x in SC.EXPECTED_MET})
    out = dict(groups=tally.groups, notes=notes, variances_beside=beside, refused_finding_f1=REFUSED_F1,
               agrees=all(not g['mismatches'] for g in tally.groups.values()))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT + '.json', 'w') as fh:
        json.dump(SC.jsonable(out), fh, indent=1)
    md = ['# The confirmation scorer on the discovery data', '',
          'benchmark/confirm/score.py given the truth and the runs of stages B and C (benchmark/confirm/score_check.py). '
          'Agrees: ' + ('**yes**' if out['agrees'] else '**no**'), '',
          'The truth here is benchmark/truth.py\'s (the discovery data\'s definitions), so this check does not exercise '
          'score.truth(); that is checked by the scorer\'s own tests (benchmark/tests/test_confirm_score.py: known '
          'answers on synthetic files, and the cytokine experiment\'s truth against a count from the raw GEO files '
          'alone).', '',
          '| Against | Values compared | Largest difference | Mismatches |', '|---|---|---|---|']
    for g, v in tally.groups.items():
        md.append(f"| {g} | {v['values']:,} | {v['max_abs_difference']:.2e} | {len(v['mismatches'])} |")
    f4 = {g: v['not_compared_finding_f4'] for g, v in tally.groups.items() if v.get('not_compared_finding_f4')}
    if f4:
        md += ['', 'Not compared (finding F4): for the entrants covering part of the earliest third\'s clones, the '
               'claim-2 block\'s intervals and shares of undefined draws, which the scorer draws over all of the '
               'earliest third\'s clones (the draws of D and E) where stages B and C drew the covered clones (the '
               'same draws where every clone is covered, compared); their readings are compared above (on the discovery data none differs, '
               'notes/benchmark/checks/stageE_f4_readings_2026-11-29.py): ' +
               '; '.join(f'{g}: {n} values' for g, n in f4.items()) + '.']
    for g, v in tally.groups.items():
        if v['mismatches']:
            md += ['', f'**{g}**', ''] + [f'- {m}' for m in v['mismatches'][:40]]
    if REFUSED_F1:
        md += ['', 'Refused by the scorer as not yet a result (finding F1), each read by stage B or C as no finished run '
               'on that side (compared so above):', ''] + \
              [f"- {x['group']}: {x['dataset']} {x['perturbation']} {x['tool']}: {x['why']}" for x in REFUSED_F1]
    if notes:
        md += ['', 'Beside, at the minimum of 5 (stage C trained the reference at that minimum; section 3.3 at the '
               'primary minimum, as the scorer does): claim 2\'s c_ref, spread ratio, Cov(m, y) and reading, stage C\'s '
               'reference / the protocol\'s.', '']
        for k, moved in notes.items():
            md.append(f'- {k}: ' + '; '.join(f"{tool} c_ref {v['c_ref'][0]:.3f} / {v['c_ref'][1]:.3f}, sd ratio "
                                             f"{v['sd_ratio'][0]:.3f} / {v['sd_ratio'][1]:.3f}, reading "
                                             f"{v['reading'][0]} / {v['reading'][1]}" for tool, v in moved.items()))
    if beside.get('claim1'):
        md += ['', 'Beside, claim 1 at L: L\'s variance for the summary beside the test, SE_c^2 + s_d^2 / n, SE_c from '
               '2,000 draws of the scored cells\' clones with the three draws held fixed (score.claim1_variance; stage '
               'C made no such bootstrap).', '']
        for ds, v in beside['claim1'].items():
            md.append(f"- {ds}: SE_c {v['SE_c']}, s_d {v['s_d']}, defined draws {v['draws_defined']}, variance "
                      f"{v['variance']}; bootstrap draws undefined {v.get('bootstrap_draws_undefined')}")
    if beside.get('claim2'):
        md += ['', 'Beside, claim 2 at L (the primary minimum): the variances of D and E for the summary beside the '
               'test, from the 2,000 draws of the earliest third\'s clones that every entrant shares (score.claim2; '
               'stage C made no such bootstrap).', '']
        for ds, v in beside['claim2'].items():
            md.append(f"- {ds}: D {v['D']:.4f}, variance {v['var_D']}; E {v['E']:.4f}, variance {v['var_E']}; draws "
                      f"with a median's entrant undefined: {v.get('draws_undefined')}")
    if beside.get('claim3_culture'):
        md += ['', 'Beside, claim 3\'s R_B on the culture\'s depletions at full size (Monocyte\'s end cluster and branch, '
               'three draws each) and its variance, SE_c^2 + s_d^2 / n (score.claim3_variance; no earlier value):', '']
        for e, v in beside['claim3_culture'].items():
            md.append(f"- {e}: R_B {v['R_B']:.4f}, s_d {v['s_d']}, SE_c {v['SE_c']}, variance {v['variance']}")
    if beside.get('claim2_larger_culture'):
        x = beside['claim2_larger_culture']
        md += ['', 'Beside, claim 2 at 49,116 cells on the culture (its full size; stage D\'s runs there, the scale part; '
               'score.claim2_values_at) against its values at L, by decide\'s own comparison over the entrants with a '
               'value at both sizes:', '']
        for eff, v in x['comparison']['effects'].items():
            md.append(f"- {eff}: at L {v['limit']}, at 49,116 cells {v['larger']}, datasets compared {v['datasets']}, "
                      f"other sign {v['other_sign']}")
        md.append(f"- the runs at 49,116 cells: {x['detail']['runs']}; without a value: {x['detail']['why_no_value']}")
        for eff, f in x['point3']['by_effect'].items():         # point 3's line, beside the comparison's D and E
            if f is None:
                md.append(f"- point 3, {eff} ({POINT3_NOTE}): not compared (fewer than three entrants at both sizes)")
            elif 'note' in f:
                md.append(f"- point 3, {eff} ({POINT3_NOTE}): {f['note']}")
            else:
                md.append(f"- point 3, {eff} ({POINT3_NOTE}): over {f['entrants']} entrants with a value at both sizes, "
                          f"at L {f['at_L']}, at 49,116 {f['at_49116']}; flat at L {f['flat_at_L']}, flat at 49,116 "
                          f"{f['flat_at_49116']}; without the flat at L {f['at_L_without_the_flat']} "
                          f"({f['entrants_at_L']}), at 49,116 {f['at_49116_without_the_flat']} "
                          f"({f['entrants_at_49116']}); without the flat at either: at L "
                          f"{f['at_L_without_the_flat_at_either']}, at 49,116 {f['at_49116_without_the_flat_at_either']} "
                          f"({f['entrants_without_the_flat_at_either']})")
        md.append('- against stage B\'s dry run at full size (c_ref, spread ratio: these runs / the dry run\'s): ' +
                  '; '.join(f"{e} ({v['run']}) {v['c_ref'][0]:.4f} / {v['c_ref'][1]:.4f}, {v['spread'][0]:.4f} / "
                            f"{v['spread'][1]:.4f}" for e, v in x['against_stage_b'].items()))
    if beside.get('claim1_beside_full'):
        md += ['', 'Beside, claim 1 at full size (section 9.1; score.claim1_beside): per entrant, the change from the 2-D '
               'UMAP\'s seed alone with all cells kept, the change at 90% on it, and their difference:', '']
        for ds, v in beside['claim1_beside_full'].items():
            md.append(f'- {ds}: ' + '; '.join(f"{e} {x['seed_alone']} - {x['at_90']} = {x['difference']} (seeds "
                                              f"{x['seeds_with_a_value']}, draws {x['draws_with_a_value']}"
                                              + (f"; {x['why']}" if x.get('why') else '') + ')'
                                              for e, x in v.items()))
    if beside.get('inclusion_at_L'):
        md += ['', 'Beside, section 2.3\'s point 4 on the snapshot at L at the primary minimum (score.inclusion, where '
               'the scorer computes it on the confirmation data, by ruling R3 (inclusion.py); at full '
               'size it is reference_condition.py\'s, above):', '']
        for ds, v in beside['inclusion_at_L'].items():
            md.append(f"- {ds}: skill {v['skill']:.4f}, 95% interval {v['ci95']}, met {v['condition_met']} "
                      f"({v['clones']} clones, {v['cells']} cells; {v['where']})")
    with open(OUT + '.md', 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print('\n'.join(md))
    return 0 if out['agrees'] else 1


if __name__ == '__main__':
    sys.exit(main())
