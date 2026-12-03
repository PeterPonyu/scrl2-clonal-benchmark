"""Item 4 beside the frozen verdicts (notes/benchmark/BESIDE_2026-12-01.md): claim 1's paired ratios again, with the
scorer's own functions (score.claim1, decide.claim1_dataset), from the runs that benchmark/beside/claim1_more.sh makes.

**pca2, the 2-D PCA control.** On the seven datasets that carry claim 1 (C2 C3 C4 C8 T1 T4 T5), the ratio per draw is
the scale-free change on the first two principal components over that on the 50, for draws 0-9 of 90% of the cells:
- the matrix's draws on the 50 PCs (results/benchmark/confirm/perturbed/, results/benchmark/staged/real/);
- the same draws on the 2-D PCA (results/benchmark/beside/claim1/).

It is set beside the frozen 2-D UMAP's value: the same 50-PC draws, and a space of two dimensions that is not a UMAP.

**more, more draws where few have a value.** C4, T4 and T5: draws 0-19 on the 50 PCs and the 2-D UMAP. Draws 0-9 are
the matrix's; draws 10-19 are new. L is read over the twenty, beside the frozen L over ten.

**How the runs are read.** A merged folder of links joins the matrix's inputs and runs and these, so that one
score.Dataset reads both. The Dataset is given a list of every run claim 1 reads (each tag's folder and the runs at the
defaults, each naming claim 1's entrants), so the scorer's own guards hold as on the frozen data:
- a draw not on the list stops the reading (M2);
- a named run without a folder (H1), a named run whose input is not built (M1), or a remedy that stands and is not
  made (H2) raises NotAResultYet, never a draw without a value;
- a run whose record is not yet a result (stopped at a cap, not started) is refused (finding F1).
A run that was made and failed stays what it is, a draw without a value, as in the matrix.

**The check.** The frozen value is rebuilt first through the same merged folders: the frozen draws 0-9 in the 2-D UMAP,
whose per-draw values and L must equal the frozen scores' (results/benchmark/confirm/scores/<id>.json). A difference
stops the analysis.

  env/matrix/bin/python -I benchmark/beside/claim1_more.py [check|pca2|more|all] [ids...]

Writes results/benchmark/beside/claim1/scores/: <part>_<id>.json, summary.md (every part on disk) and
record_<part>.md.
"""
import json
import os
import shutil
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

SC = C.SC
DEC = SC.DEC
OUT = os.path.join(C.OUT, 'claim1')
SCORES = os.path.join(OUT, 'scores')
PCA2_IDS = ('C2', 'C3', 'C4', 'C8', 'T1', 'T4', 'T5')
MORE_IDS = ('C4', 'T4', 'T5')
FROZEN_DRAWS = range(10)
MORE_DRAWS = range(20)


def merged(ds, tags_frozen, tags_beside):
    """A temporary folder of links: inputs/<tag> and runs/<tag> to the matrix's (tags_frozen) or to item 4's
    (tags_beside). Returns (inputs root, runs root, the folder to remove)."""
    tmp = tempfile.mkdtemp(prefix=f'claim1_{ds}_')
    for sub in ('inputs', 'runs'):
        os.makedirs(os.path.join(tmp, sub))
    roots = dict(inputs=(os.path.join(SC.PATHS['perturbed'], f'{ds}_{SC.L}'),
                         os.path.join(OUT, 'perturbed', f'{ds}_{SC.L}')),
                 runs=(os.path.join(SC.PATHS['runs'], ds), os.path.join(OUT, 'runs', ds)))
    for sub, (frozen_root, beside_root) in roots.items():
        for tags, root in ((tags_frozen, frozen_root), (tags_beside, beside_root)):
            for t in tags:
                src = os.path.join(root, t)
                if os.path.isdir(src):
                    os.symlink(os.path.realpath(src), os.path.join(tmp, sub, t))
    return os.path.join(tmp, 'inputs'), os.path.join(tmp, 'runs'), tmp


def dataset_of(ds, inputs_root, runs_root, tags):
    """score.Dataset over the merged folders, with the list of the runs claim 1 reads there (the guards above)."""
    inputs = os.path.join(SC.PATHS['inputs'], f'{ds}_{SC.L}')
    man = SC.read_manifest(inputs)
    if man['tier'] != '2':
        t = SC.truth(ds, SC.PRIMARY, inputs)
        rows, clone = t['rows'], t['clone_of_row']
    else:
        rows, clone = SC.tier2_rows(ds, inputs), None
    defaults = SC.defaults_folder(ds, man['tier'])
    named = {defaults: SC.CLAIM1, **{os.path.join(runs_root, t): SC.CLAIM1 for t in tags}}
    return SC.Dataset(inputs, defaults, inputs_root, runs_root, rows, clone, man['ends'],
                      space_refs={'umap2': 'full@umap2', 'pca2': 'full@pca2'}, matrix=named)


def read(ds, draws, space, tags_frozen, tags_beside):
    ir, rr, tmp = merged(ds, tags_frozen, tags_beside)
    try:
        D = dataset_of(ds, ir, rr, list(tags_frozen) + list(tags_beside))
        ratios, runs, detail = SC.claim1(D, draws=draws, space=space)
        return dict(entrants=detail, decision=DEC.claim1_dataset(ratios, runs), inputs=dict(ratios=ratios, runs=runs))
    finally:
        shutil.rmtree(tmp)


def frozen_tags(draws=FROZEN_DRAWS):
    return ['full@umap2'] + [f'keep_0.9_{s}@{sp}' for s in draws for sp in ('pca', 'umap2')]


def check(ds):
    """The frozen claim-1 value rebuilt through the merged folders: per-draw values and L equal the frozen ones."""
    got = read(ds, FROZEN_DRAWS, 'umap2', frozen_tags(), [])['decision']
    want = C.frozen(ds)['claim1']['decision']
    for k in ('per_draw', 'L', 'defined', 'entrants'):
        a, b = got.get(k), want.get(k)
        if k in ('per_draw', 'L'):
            a = np.array(a if isinstance(a, list) else [a], float)
            b = np.array(b if isinstance(b, list) else [b], float)
            same = a.shape == b.shape and np.allclose(a, b, equal_nan=True, rtol=0, atol=1e-12)
        else:
            same = a == b
        if not same:
            raise C.Mismatch(f'{ds}: claim 1 rebuilt through the merged folders: {k} {a!r} against the frozen {b!r}')
    return dict(dataset=ds, L=got['L'], defined=got['defined'], equal_to_the_frozen_scores=True)


def pca2(ds):
    tags_b = ['full@pca2'] + [f'keep_0.9_{s}@pca2' for s in FROZEN_DRAWS]
    rec = read(ds, FROZEN_DRAWS, 'pca2', [f'keep_0.9_{s}@pca' for s in FROZEN_DRAWS], tags_b)
    fz = C.frozen(ds)['claim1']['decision']
    return dict(dataset=ds, space='pca2', pca2=rec, frozen_umap2=dict(L=fz.get('L'), per_draw=fz.get('per_draw'),
                                                                     defined=fz.get('defined'),
                                                                     entrants=fz.get('entrants')))


def more(ds):
    new = [f'keep_0.9_{s}@{sp}' for s in range(10, 20) for sp in ('pca', 'umap2')]
    rec = read(ds, MORE_DRAWS, 'umap2', frozen_tags(), new)
    fz = C.frozen(ds)['claim1']['decision']
    return dict(dataset=ds, draws=20, umap2=rec, frozen_ten=dict(L=fz.get('L'), per_draw=fz.get('per_draw'),
                                                                 defined=fz.get('defined')))


def summary(results):
    md = ['# Claim 1 again, beside the verdict (item 4)', '',
          '- **L.** A dataset\'s L is decide.claim1_dataset\'s: the mean over its defined draws of the log of the '
          'median ratio over its entrants.',
          '- **The 2-D PCA control.** It takes the matrix\'s draws on the 50 principal components against the same '
          'draws on the first two principal components.',
          '- **More draws.** Draws 10-19 are added to the matrix\'s 0-9.', '']
    if results.get('check'):
        md += ['## The check', '',
               'The frozen value, rebuilt through the merged folders, equals the frozen scores on: ' +
               ', '.join(f"{r['dataset']} (L {r['L']:+.3f}, {r['defined']} draws)" for r in results['check']) + '.', '']
    if results.get('pca2'):
        md += ['## The 2-D PCA against the 2-D UMAP (draws 0-9)', '',
               '| dataset | L, 2-D UMAP (frozen) | defined | L, 2-D PCA | defined | entrants (2-D PCA) |',
               '|---|---|---|---|---|---|']
        for r in results['pca2']:
            d, f = r['pca2']['decision'], r['frozen_umap2']
            md.append(f"| {r['dataset']} | {C.fmt(f['L'])} | {f['defined']} | {C.fmt(d.get('L'))} | "
                      f"{d.get('defined')} | {', '.join(d.get('entrants') or [])} |")
        md.append('')
    if results.get('more'):
        md += ['## Twenty draws where ten gave few values', '',
               '| dataset | L over 10 (frozen) | defined | L over 20 | defined |', '|---|---|---|---|---|']
        for r in results['more']:
            d, f = r['umap2']['decision'], r['frozen_ten']
            md.append(f"| {r['dataset']} | {C.fmt(f['L'])} | {f['defined']} | {C.fmt(d.get('L'))} | "
                      f"{d.get('defined')} |")
        md.append('')
    return '\n'.join(md) + '\n'


def on_disk():
    """Every part's records written so far ({part: [records]}), so that the summary always holds them all."""
    out = {}
    if os.path.isdir(SCORES):
        for f in sorted(os.listdir(SCORES)):
            part, _, rest = f.partition('_')
            if rest.endswith('.json') and part in ('check', 'pca2', 'more'):
                with open(os.path.join(SCORES, f)) as fh:
                    out.setdefault(part, []).append(json.load(fh))
    return out


def main(argv):
    part = argv[0] if argv else 'all'
    ids = argv[1:]
    started = C.stamp()
    results = {}
    if part in ('check', 'all'):
        results['check'] = [check(ds) for ds in (ids or PCA2_IDS)]
    if part in ('pca2', 'all'):
        results['pca2'] = [pca2(ds) for ds in (ids or PCA2_IDS)]
    if part in ('more', 'all'):
        results['more'] = [more(ds) for ds in (ids or MORE_IDS)]
    for k, recs in results.items():
        for r in recs:
            C.write_json(os.path.join(SCORES, f"{k}_{r['dataset']}.json"), r)
    with open(os.path.join(SCORES, 'summary.md'), 'w') as fh:
        fh.write(summary(on_disk()))
    with open(os.path.join(SCORES, f'record_{part}.md'), 'w') as fh:
        fh.write(f'# Record: item 4 beside the frozen verdicts, part {part}\n\n'
                 f'- Code: benchmark/beside/claim1_more.py at {C.commit()}.\n'
                 f"- Run: {started} to {C.stamp()}, `env/matrix/bin/python -I benchmark/beside/claim1_more.py "
                 f"{' '.join(argv)}`.\n"
                 '- Read: the snapshots at L, the matrix\'s claim-1 inputs and runs (results/benchmark/confirm/'
                 'perturbed/, results/benchmark/staged/real/, the runs at the defaults), item 4\'s inputs and runs '
                 '(results/benchmark/beside/claim1/), the truth\'s rows and clones, the frozen scores; all read only.\n'
                 f"- Datasets: {', '.join(r['dataset'] for recs in results.values() for r in recs)}.\n")
    return results


if __name__ == '__main__':
    main(sys.argv[1:])
