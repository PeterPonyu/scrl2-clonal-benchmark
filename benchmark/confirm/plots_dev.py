"""The development data of the figures (benchmark/confirm/plots.py), as the tables' (DEVIATIONS A2 (b); A12): the
figures are plotted first on development data, and those outputs are committed and named in the ledger at their
commit before the first plot of the confirmation data.

- On the toys (on_the_toys): the tables' development inputs, as committed (results/benchmark/confirm/tables_dev:
  the tests' toy datasets in the confirmation's form and decision_toy.json, decision.py's form on test_decision's
  synthetic results), beside them simulations_toy.json, test_decision's synthetic simulations' summaries (its
  simulations(), in simulations.json's form), and stage B's run records for the cost (tables_dev.dev_cost).
- On stage C's dry run (on_decision_dryrun): results/benchmark/stagec/decision_dryrun.json alone.

Nothing here reads a confirmation dataset, a run or a result of the confirmation data.
Usage  env/matrix/bin/python -I -W ignore benchmark/confirm/plots_dev.py [out folder]
    writes <out>/simulations_toy.json and the figures on both (results/benchmark/confirm/figures_dev by default)
"""
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in (os.path.join(ROOT, 'benchmark'), os.path.join(ROOT, 'benchmark', 'stageb'), HERE,
          os.path.join(ROOT, 'benchmark', 'tests')):
    if p not in sys.path:
        sys.path.insert(0, p)
import plots as FG  # noqa: E402
import tables_dev as TDV  # noqa: E402

OUT = FG.DEV
TABLES_DEV = os.path.join(ROOT, 'results', 'benchmark', 'confirm', 'tables_dev')


def toy_simulations():
    """test_decision's synthetic simulations' summaries, in simulations.json's form (claim1, claim2, claim3)."""
    import test_decision as TD
    return json.loads(json.dumps(TD.simulations()))


def main(out=None):
    out = out or OUT
    if os.path.exists(out):
        shutil.rmtree(out)
    os.makedirs(out)
    sims = os.path.join(out, 'simulations_toy.json')
    with open(sims, 'w') as fh:
        json.dump(toy_simulations(), fh, indent=1)
    FG.render(TDV.DRYRUN, None, None, os.path.join(out, 'on_decision_dryrun'))
    FG.render(os.path.join(TABLES_DEV, 'decision_toy.json'), os.path.join(TABLES_DEV, 'scores'), sims,
              os.path.join(out, 'on_the_toys'), datasets=TDV.names(), cost_spec=TDV.dev_cost())
    return 0


if __name__ == '__main__':
    sys.exit(main(*sys.argv[1:]))
