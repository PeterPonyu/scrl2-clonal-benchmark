"""The pre-flight's check of the references' clones reader (benchmark/staged/preflight.py, readers LineageOT and CoSpar;
the coordinating session's condition of 2026-11-27, before their first run on confirmation data), on a scratch
confirmation input and its development-clones table (written under the repository's results and removed): each
reader, in its own environment, gives exactly section 2.6's half (benchmark/confirm/score.py, development_half), and the
check finds every fault planted in the table: a set-aside clone in the half (the reader stops), a development clone
left out, a held-out scored clone given, a table of another dataset. Neither the discovery data nor tier 2 is checked.
Usage  env/matrix/bin/python -I -W ignore benchmark/tests/test_preflight_references.py
"""
import json
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb', 'include'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, HERE)
import dev_clones as DC  # noqa: E402
import prepare_dev_clones as PD  # noqa: E402
import preflight as PF  # noqa: E402
import score as SC  # noqa: E402
from test_dev_clones import toy, write_table  # noqa: E402

DS = 'zz_test_preflight_references'


def check(inp, tmp):
    out = {}
    for reader in PF.REFERENCES:
        got, err = PF.run_references(reader, [(DS, inp)], tmp)
        out[reader] = PF.references_check(inp, got.get(inp, {'error': f'no answer ({err[-300:]})'}))
    return out


def test_references():
    base = tempfile.mkdtemp(dir=os.path.join(ROOT, 'results', 'benchmark', 'confirm'), prefix='.test_preflight_refs_')
    table = DC.table_path(ROOT, DS)
    made = not os.path.exists(os.path.dirname(table))
    try:
        inp = os.path.join(base, 'in')
        obs = toy(inp)
        tab = PD.confirm_table(DS, inp)
        write_table(ROOT, DS, tab)
        tmp = os.path.join(base, 'tmp')
        os.makedirs(tmp)
        res = check(inp, tmp)
        keys = sorted({k for k, a in zip(obs['clone'], obs['set_aside']) if k and not a})
        dev = SC.development_half('toy', keys)
        scored = {k for k, s in zip(obs['clone'], obs['scored']) if s}
        held = scored - SC.development_half('toy', sorted(scored))
        for reader, (d, n) in res.items():
            assert d == {}, (reader, d)
            assert n['clones_given'] == len(dev) and n['cells_given'] == 3 * len(dev), (reader, n)
            assert n['held_out_scored_clones'] == len(held) == len(keys) - len(dev) and n['set_aside_clones'] == 2
        # the faults: a set-aside clone in the half (the reader stops); a development clone left out; a held-out
        # scored clone given; a table of another dataset
        cases = (dict(tab, development=sorted(tab['development'] + ['B|19'])),
                 dict(tab, development=tab['development'][1:], other=sorted(tab['other'] + tab['development'][:1])),
                 dict(tab, development=sorted(tab['development'] + tab['other'][:1]), other=tab['other'][1:]),
                 dict(tab, dataset='CX'))
        wants = ('is set aside but its clone', 'clones given', 'held-out scored clones given', "the table of 'CX'")
        for bad, want in zip(cases, wants):
            write_table(ROOT, DS, bad)
            for reader, (d, _) in check(inp, tmp).items():
                assert d and (want in json.dumps(d)), (reader, want, d)
        assert not PF.has_clones('larry', inp) and not PF.has_clones('celltag', inp)
        man = json.load(open(os.path.join(inp, 'manifest.json')))
        json.dump(dict(man, tier='2'), open(os.path.join(inp, 'manifest.json'), 'w'))
        assert not PF.has_clones('T9', inp)                   # tier 2: no clones
    finally:
        shutil.rmtree(base, ignore_errors=True)
        if os.path.exists(table):
            os.remove(table)
        if made and os.path.isdir(os.path.dirname(table)) and not os.listdir(os.path.dirname(table)):
            os.rmdir(os.path.dirname(table))


if __name__ == '__main__':
    test_references()
    print('ok  test_references')
