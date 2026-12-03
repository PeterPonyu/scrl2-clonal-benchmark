"""The development data of the tables' renderer (benchmark/confirm/tables.py), by the coordinating session's ruling of
2026-11-30 in place of section 13's order (DEVIATIONS A2): the renderer is run first on development data, and those
outputs are committed and named in the ledger before its first run on the confirmation data.

- The per-dataset tables: the confirmation-format output of the tests' toy datasets. Each test named in TOYS is run as
  it stands (pytest, its own fixtures and temporary folders), and the result that score.confirmation returns to it is
  saved as score.jsonable writes it, under the name TOYS gives, where the test passes. The blocks that confirmation()
  writes on C1, C2, C3 and C5 alone (the settings grid, the mixing ratio, the cytokine experiment's slopes, claim 2 at
  49,116 cells) are on no toy dataset: each is taken from the test of BLOCKS that builds it on its own toy, as the
  scorer's function returns it there, and the four are written as one file, T0-blocks.json, under the keys
  confirmation() gives them. Nothing of a test is changed and no fault is planted in any of them; in the results'
  texts, the tests' temporary folders are written <tmp> (their names change from run to run).
- The cost (T13): stage B's run records on the discovery data, read whole, at L on CellTag and the culture and at
  49,116 cells on the culture (results/benchmark/stageb/dryrun/<dataset>/perturbed/<limit or full>/<run>/
  run_status.json), with their snapshots' manifests (results/benchmark/stageb/perturbed/...).
- The decision's and the claims' tables: stage C's decision_dryrun.json (benchmark/stagec/decide_dryrun.py's, on the
  discovery data and the development triplets), and beside it decision.py's own form on the synthetic results of
  benchmark/tests/test_decision.py (its scores() and simulations()), where the inclusion records are the scorer's (that
  test's setting: INCLUSION_DIR None).

Nothing here reads a confirmation dataset, a run or a score file of the confirmation data.
Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/tables_dev.py [out folder]
    writes <out>/scores/<toy>.json, <out>/decision_toy.json, and the renderer's outputs on stage C's dry run
    (<out>/on_decision_dryrun) and on the toys (<out>/on_the_toys); results/benchmark/confirm/tables_dev by default
"""
import functools
import json
import os
import re
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
TESTS = os.path.join(ROOT, 'benchmark', 'tests')
for p in (os.path.join(ROOT, 'benchmark'), os.path.join(ROOT, 'benchmark', 'stageb'), HERE, TESTS):
    if p not in sys.path:
        sys.path.insert(0, p)
import score as SC  # noqa: E402

OUT = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'tables_dev')
DRYRUN = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'decision_dryrun.json')
# test node id -> the name its toy's result is saved under (one result of confirmation() per test)
TOYS = {
    'benchmark/tests/test_confirm_score.py::test_confirmation_end_to_end': 'T0-end-to-end',
    'benchmark/tests/test_confirm_score.py::test_reference_at_the_primary_minimum': 'T0-runs-failed',
    'benchmark/tests/test_confirm_score.py::test_tier2_defaults': 'T9-tier2',
    'benchmark/tests/test_matrix_names_reading.py::test_tier1b_is_scored_with_its_list': 'T0-tier1b',
    'benchmark/tests/test_matrix_names_reading.py::test_c7_beside_strata_table': 'T0-replicate-strata',
    "benchmark/tests/test_matrix_names_reading.py::test_tier2_is_scored_to_the_end[run on the record's sampling times]":
        'T0-tier2-time-tier',
}
# test node id -> (the scorer's function, which of its returns in the test: 'first' or 'last' that is not None)
BLOCKS = {
    'benchmark/tests/test_grid_scores.py::test_the_block_and_its_call': ('grid_block', 'last'),
    'benchmark/tests/test_mixing_index.py::test_the_block_and_its_refusals': ('mixing_block', 'first'),
    'benchmark/tests/test_cytokine_slope.py::test_R_P_over_all_of_the_datasets_pairs': ('cytokine_block', 'first'),
    'benchmark/tests/test_claim2_larger.py::test_values_at_another_size': ('claim2_values_at', 'first'),
}
BLOCKS_NAME = 'T0-blocks'
# T13's development data (cost): stage B's runs on the discovery data at L on both datasets and at 49,116 cells on the
# culture, every run its folder holds with a record (score.run_folders, score._status_file), with their snapshots'
# manifests
STAGEB = os.path.join(ROOT, 'results', 'benchmark', 'stageb')
DEV_COST = (('celltag', 'limit_12000_0@pca'), ('larry', 'limit_12000_0@pca'), ('larry', 'full@pca'))


class Recorder:
    """A pytest plugin: score.confirmation's results in each test of TOYS, and the block functions' in each of BLOCKS,
    kept where the test passes."""

    def __init__(self):
        self.current, self.pending, self.kept, self.blocks, self.passed = None, {}, {}, {}, set()

    def pytest_runtest_setup(self, item):
        self.current, self.pending = item.nodeid, {}

    def pytest_runtest_logreport(self, report):
        if report.when != 'call' or not report.passed:
            return
        if report.nodeid in TOYS:
            got = self.pending.get('confirmation', [])
            if len(got) != 1:
                raise RuntimeError(f'{report.nodeid}: {len(got)} results of confirmation(), not one')
            self.kept[TOYS[report.nodeid]] = got[0]
            self.passed.add(report.nodeid)
        if report.nodeid in BLOCKS:
            fn, which = BLOCKS[report.nodeid]
            got = [x for x in self.pending.get(fn, []) if x is not None]
            if not got:
                raise RuntimeError(f'{report.nodeid}: no result of {fn}()')
            self.blocks[fn] = got[0] if which == 'first' else got[-1]
            self.passed.add(report.nodeid)


def untemp(x):
    """The tests' temporary folders in a text written as <tmp> (the folder's name changes from run to run)."""
    tmp = re.escape(tempfile.gettempdir())
    pat = re.compile(tmp + r'/(pytest-of-[^/]+/pytest-\d+/[^/\s]+|[^/\s]+)')
    if isinstance(x, dict):
        return {k: untemp(v) for k, v in x.items()}
    if isinstance(x, list):
        return [untemp(v) for v in x]
    return pat.sub('<tmp>', x) if isinstance(x, str) else x


def jsonable(x):
    return untemp(json.loads(json.dumps(SC.jsonable(x))))


def run_tests():
    """Run the tests of TOYS and BLOCKS; return ({toy: confirmation()'s result}, {function: its result})."""
    import pytest
    rec = Recorder()
    wanted = ['confirmation'] + [fn for fn, _ in BLOCKS.values()]
    orig = {fn: getattr(SC, fn) for fn in wanted}

    def wrap(fn):
        @functools.wraps(orig[fn])          # its source and signature as before (a test reads confirmation's source)
        def recorded(*a, **k):
            res = orig[fn](*a, **k)
            if rec.current in TOYS or rec.current in BLOCKS:
                rec.pending.setdefault(fn, []).append(None if res is None else jsonable(res))
            return res
        return recorded
    for fn in wanted:
        setattr(SC, fn, wrap(fn))
    try:
        os.chdir(ROOT)
        code = pytest.main(['-q', '-p', 'no:cacheprovider', '-W', 'ignore', *TOYS, *BLOCKS], plugins=[rec])
    finally:
        for fn in wanted:
            setattr(SC, fn, orig[fn])
    missing = (set(TOYS) | set(BLOCKS)) - rec.passed
    if code != 0 or missing:
        raise RuntimeError(f'the toys\' tests did not all pass (exit {code}; without a result: {sorted(missing)})')
    return rec.kept, rec.blocks


def blocks_file(blocks):
    """The four blocks as confirmation() writes them, under its keys (score.confirmation: grid, mixing, cytokine,
    claim2's larger and larger_detail)."""
    larger, detail = blocks['claim2_values_at']
    claim2 = dict(larger=larger)
    if detail is not None:
        claim2['larger_detail'] = detail
    return dict(dataset=BLOCKS_NAME, name='the blocks written on C1, C2, C3 and C5 alone, each from its own test\'s toy',
                grid=blocks['grid_block'], mixing=blocks['mixing_block'], cytokine=blocks['cytokine_block'],
                claim2=claim2)


def toy_decision():
    """decision.py's form (decision.json) on test_decision.py's synthetic results, the inclusion records the scorer's."""
    import decision as DN
    import test_decision as TD
    old = DN.INCLUSION_DIR
    DN.INCLUSION_DIR = None
    try:
        return jsonable(dict(without_watermelon=DN.decision(TD.scores(), TD.simulations()),
                             with_watermelon_beside=DN.decision(TD.scores(), TD.simulations(), True),
                             files_not_read=[]))
    finally:
        DN.INCLUSION_DIR = old


def write(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh:
        json.dump(obj, fh, indent=1)
    os.replace(tmp, path)


def names():
    return [TOYS[k] for k in TOYS] + [BLOCKS_NAME]


def dev_cost():
    """tables.read_cost's spec for stage B's runs (DEV_COST): every run its folder holds with a record, stage B's own
    set-aside runs left out."""
    import tables as TB
    spec = []
    for ds, tag in DEV_COST:
        folder = os.path.join(STAGEB, 'dryrun', ds, 'perturbed', tag)
        names = [r for r in SC.run_folders(folder) if os.path.isfile(SC._status_file(folder, r))
                 and '_superseded' not in r]                # stage B's runs set aside by its own naming
        spec.append(dict(dataset=ds, part=TB.PART_L if tag.startswith('limit') else TB.PART_LARGER, folder=folder,
                         names=names, manifest=os.path.join(STAGEB, 'perturbed', ds, tag, 'manifest.json')))
    return spec


def render_dev(out):
    """The renderer on the development inputs already written under out."""
    import tables as TB
    TB.render(DRYRUN, None, None, os.path.join(out, 'on_decision_dryrun'))
    TB.render(os.path.join(out, 'decision_toy.json'), os.path.join(out, 'scores'), None,
              os.path.join(out, 'on_the_toys'), datasets=names(), cost_spec=dev_cost())


def main(out=None):
    out = out or OUT
    if os.path.exists(out):
        shutil.rmtree(out)
    toys, blocks = run_tests()
    for name, res in toys.items():
        write(os.path.join(out, 'scores', f'{name}.json'), res)
    write(os.path.join(out, 'scores', f'{BLOCKS_NAME}.json'), blocks_file(blocks))
    write(os.path.join(out, 'decision_toy.json'), toy_decision())
    render_dev(out)
    return 0


if __name__ == '__main__':
    sys.exit(main(*sys.argv[1:]))
