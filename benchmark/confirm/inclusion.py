"""Section 2.3, point 4, on the confirmation data: the protocol's script (the coordinating session's ruling R3,
2026-11-29; benchmark/reference_condition.py holds the discovery data only). Per dataset with clones (tiers 1 and 1b;
tier 2 has none), at L, with the scorer's reference trained on clones on the snapshot's principal components, on the
analysed clones at the primary minimum: the skill with section 5.3's 95% percentile interval (2,000 draws of clones,
seed 0) and whether it lies above 0; beside it, from the same reference, section 9.2's 95% interval of Cov(m, y) over
the earliest third (score.inclusion). From the truth and the snapshot alone: no run is read. Run once per dataset,
after it is installed as its own change and named in the ledger, before any entrant's score on that dataset is read;
its results are entered in the ledger (the line it prints). A dataset that fails it is outside every verdict
(benchmark/confirm/decision.py).
Usage  env/matrix/bin/python -I benchmark/confirm/inclusion.py <id> [<id> ...]
Writes results/benchmark/confirm/inclusion/<id>.json.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import score as SC  # noqa: E402

OUT = os.path.join(SC.ROOT, 'results', 'benchmark', 'confirm', 'inclusion')


def compute(ds):
    """The condition on one dataset: score.inclusion on the snapshot at L at the primary minimum, the dataset's tier and
    the snapshot named; a dataset of tier 2 (no clones) is refused."""
    inputs = os.path.join(SC.PATHS['inputs'], f'{ds}_{SC.L}')
    man = SC.read_manifest(inputs)
    if str(man.get('tier')) == '2':
        raise SystemExit(f'{ds}: tier 2 has no clones; section 2.3, point 4 does not apply')
    t = SC.truth(ds, SC.PRIMARY, inputs)
    snap = SC.Snapshot(inputs)
    acc = SC.Accuracy(t, snap, SC.reference(t, snap, t['rows']))
    return dict(dataset=ds, tier=man.get('tier'), snapshot=os.path.relpath(inputs, SC.ROOT), minimum=SC.PRIMARY,
                **SC.inclusion(acc))


def ledger_line(r):
    lo, hi = r['ci95']
    c = r['beside_cov_my']
    return (f"{r['dataset']} (tier {r['tier']}): section 2.3, point 4, at L ({r['where']}): the reference trained on "
            f"clones, skill {r['skill']:.4f} (95% interval {lo} to {hi}) over {r['clones']} clones and {r['cells']} "
            f"cells: {'met' if r['condition_met'] else 'NOT met: outside every verdict'}; beside, Cov(m, y) over the "
            f"earliest third {c['cov_my']} (95% interval {c['cov_my_ci95']}).")


def main(ids):
    os.makedirs(OUT, exist_ok=True)
    for ds in ids:
        r = compute(ds)
        with open(os.path.join(OUT, f'{ds}.json'), 'w') as fh:
            json.dump(SC.jsonable(r), fh, indent=1)
        print(ledger_line(r))


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
