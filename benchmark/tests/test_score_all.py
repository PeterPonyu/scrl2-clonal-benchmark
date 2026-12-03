"""The scoring's three new pieces (the coordinating session's go of 2026-11-30, its change 3): the driver
benchmark/staged/score_all.py (its order, its stop for R8's record, what it prints on a failure), sims.sh's scores stage,
and the printer of claim 3's check at the hidden level (benchmark/confirm/claim3_check.py). Fake programs in a test's
own folder for the driver, a trial of sims.sh outside results/ for its stage, a toy summary for the printer: no data
of the benchmark is read and nothing is written outside the test's folders."""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'staged'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'confirm'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import score_all as SA  # noqa: E402
import claim3_check as CC  # noqa: E402
import decide as DEC  # noqa: E402

VALUE = '0.73195'                      # a value a check's message would hold; never printed


# ---------------------------------------------------------------------------------------- a failure's report
def traceback_of(tmp_path, body):
    """A real traceback, from a script that raises as the scorer's code does."""
    f = tmp_path / 'raise.py'
    f.write_text('class ScorerError(RuntimeError):\n    pass\n\n\nclass NotAResultYet(ScorerError):\n    pass\n\n\n'
                 'class TruthError(RuntimeError):\n    pass\n\n\n' + body)
    r = subprocess.run([sys.executable, '-I', str(f)], capture_output=True, text=True)
    assert r.returncode == 1 and 'Traceback (most recent call last):' in r.stderr
    return r.stderr


@pytest.mark.parametrize('body, cls, func, readable, note', [
    (f"def claim1_bootstrap_L():\n    raise ScorerError('claim 1: cellrank, draw 3: the bootstrap gives {VALUE}')\n\n\n"
     "claim1_bootstrap_L()\n", 'ScorerError', 'claim1_bootstrap_L', False, True),
    (f"def claim3_variance():\n    raise ScorerError('claim 3: scrl: R_B at one weight per clone {VALUE}')\n\n\n"
     "def outer():\n    claim3_variance()\n\n\nouter()\n", 'ScorerError', 'claim3_variance', False, True),
    ("def absent():\n    raise NotAResultYet('real/C3/keep_0.9_0@pca/cellrank: not made')\n\n\nabsent()\n",
     'NotAResultYet', 'absent', True, False),
    ("def truth():\n    raise TruthError('C3: the snapshot differs from the rules run again: clone')\n\n\ntruth()\n",
     'TruthError', 'truth', True, False),
    ("def matrix_listed():\n    raise ScorerError('C3: the matrix: no list of the runs the matrix names')\n\n\n"
     "matrix_listed()\n", 'ScorerError', 'matrix_listed', True, False),
    ("def confirmation_guard():\n    raise ScorerError('confirmation: guard 1')\n\n\nconfirmation_guard()\n",
     'ScorerError', 'confirmation_guard', True, False),
    (f"def claim2():\n    raise ValueError('a spread {VALUE}')\n\n\nclaim2()\n", 'ValueError', 'claim2', False, False),
    (f"def claim1():\n    raise ScorerError('claim 1 on the umap2: the draw keep_0.9_3@umap2 {VALUE}')\n\n\nclaim1()\n",
     'ScorerError', 'claim1', False, False),
    (f"def claim1_bootstrap_L():\n    try:\n        1 / 0\n    except ZeroDivisionError:\n"
     f"        raise ScorerError('{VALUE}')\n\n\nclaim1_bootstrap_L()\n", 'ScorerError', 'claim1_bootstrap_L', False,
     True),
])
def test_a_failure_shows_its_class_and_place_and_a_message_only_where_it_names_a_run(tmp_path, body, cls, func,
                                                                                      readable, note):
    rep = SA.failure_report(traceback_of(tmp_path, body))
    assert rep['cls'] == cls and rep['func'] == func and rep['file'].endswith('raise.py') and rep['line'] > 0
    assert (rep['message'] is not None) == readable
    assert (rep['note'] is not None) == note
    if not readable:
        assert VALUE not in json.dumps(rep)


def test_no_traceback_no_report():
    assert SA.failure_report('the stage ended with exit 1\n') is None


# ------------------------------------------------------------------------------------ the driver, on fakes
FAKES = {
    'benchmark/confirm/score.py': '''import json, os, sys
calls = open('calls.txt', 'a')
if sys.argv[1] == 'grid':
    calls.write('grid\\n')
    os.makedirs('results/benchmark/confirm', exist_ok=True)
    json.dump({'tuned': {}}, open('results/benchmark/confirm/grid_tuned.json', 'w'))
elif sys.argv[1] == 'confirmation':
    assert sys.argv[3] == '--cleared'
    calls.write('confirmation ' + sys.argv[2] + '\\n')
    calls.close()
    if os.environ.get('FAIL_AT') == sys.argv[2]:
        class ScorerError(RuntimeError):
            pass
        def claim3_variance():
            raise ScorerError('claim 3: scrl: R_B at one weight per clone %s' % os.environ['VALUE'])
        claim3_variance()
    os.makedirs('results/benchmark/confirm/scores', exist_ok=True)
    json.dump({'dataset': sys.argv[2]}, open('results/benchmark/confirm/scores/%s.json' % sys.argv[2], 'w'))
''',
    'benchmark/staged/sims.sh': '''echo sims >> calls.txt
mkdir -p results/benchmark/staged/scores/calibrated
echo '{}' > results/benchmark/staged/scores/calibrated/wf_M100_K3_r1001_base_s039.json
''',
    'benchmark/confirm/simulations.py': '''import json, os
open('calls.txt', 'a').write('simulations\\n')
if os.environ.get('PARTIAL'):
    json.dump({'missing': ['claim 3: the calibrated triplets are not scored']},
              open('results/benchmark/confirm/simulations_partial.json', 'w'))
else:
    json.dump({'claim3': {}}, open('results/benchmark/confirm/simulations.json', 'w'))
print('written; missing: []')
''',
    'benchmark/confirm/claim3_check.py': '''open('calls.txt', 'a').write('check\\n')
print("Claim 3's check at the hidden level: k = 7 entrants covered")
''',
    'benchmark/confirm/decision.py': '''import json
open('calls.txt', 'a').write('decision\\n')
json.dump({'verdicts': {}}, open('results/benchmark/confirm/decision.json', 'w'))
print('verdicts: {...}')
''',
}


@pytest.fixture
def fake(tmp_path, monkeypatch):
    for rel, src in FAKES.items():
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(src)
    (tmp_path / 'results' / 'benchmark' / 'staged').mkdir(parents=True)
    (tmp_path / 'notes' / 'benchmark').mkdir(parents=True)
    monkeypatch.setattr(SA, 'ROOT', str(tmp_path))
    monkeypatch.setattr(SA, 'PY', sys.executable)
    monkeypatch.setattr(SA, 'SLOT', [])
    monkeypatch.setattr(SA, 'SHORT', [])
    monkeypatch.setenv('VALUE', VALUE)
    return tmp_path


def calls(tmp):
    p = tmp / 'calls.txt'
    return p.read_text().split('\n')[:-1] if p.exists() else []


def test_the_first_part_runs_its_four_steps_prints_the_check_and_stops(fake, capsys):
    assert SA.main(['simulations']) == 0
    assert calls(fake) == ['grid', 'sims', 'simulations', 'check']        # nothing of the confirmation data
    out = capsys.readouterr().out
    assert "Claim 3's check at the hidden level: k = 7 entrants covered" in out
    assert 'stop: the coordinating session writes notes/benchmark/claim3_check_record.json' in out
    assert 'written; missing' not in out                               # a program's own output stays in its log
    assert (fake / 'results/benchmark/confirm/claim3_check.txt').exists()


def test_a_summary_with_a_part_missing_stops_before_the_check(fake, capsys, monkeypatch):
    monkeypatch.setenv('PARTIAL', '1')
    assert SA.main(['simulations']) == 1
    assert calls(fake) == ['grid', 'sims', 'simulations']
    assert "missing: ['claim 3: the calibrated triplets are not scored']" in capsys.readouterr().out


def test_the_first_part_does_not_run_again_once_the_record_is_written(fake, capsys):
    (fake / SA.RECORD).write_text('{}')
    assert SA.main(['simulations']) == 1 and calls(fake) == []


def git(tmp, *args):
    subprocess.run(['git', '-C', str(tmp)] + list(args), check=True, capture_output=True,
                   env=dict(os.environ, GIT_AUTHOR_NAME='t', GIT_AUTHOR_EMAIL='t@t', GIT_COMMITTER_NAME='t',
                            GIT_COMMITTER_EMAIL='t@t'))


RECORD_OK = json.dumps(dict(departs=[], fault_found=False, rerun=False, date='2026-11-30'))


def committed(tmp, record=RECORD_OK, ledger=True):
    git(tmp, 'init', '-q')
    (tmp / SA.RECORD).write_text(record)
    (tmp / SA.LEDGER).write_text('| ... |\n' + ('| the record notes/benchmark/claim3_check_record.json |\n' if ledger
                                                else ''))
    git(tmp, 'add', SA.RECORD, SA.LEDGER)
    git(tmp, 'commit', '-q', '-m', 'the record')


def first_part(tmp):
    (tmp / 'results/benchmark/confirm').mkdir(parents=True, exist_ok=True)
    json.dump({'claim3': {}}, open(tmp / 'results/benchmark/confirm/simulations.json', 'w'))


@pytest.mark.parametrize('case, why', [('none', 'is not written'), ('uncommitted', 'is not committed'),
                                       ('changed', 'differs from its committed version'),
                                       ('unledgered', 'is not named in the committed ledger'),
                                       ('unreadable', 'is not a record decision.py reads'),
                                       ('no summaries', 'simulations.json')])
def test_the_second_part_needs_the_committed_and_ledgered_record(fake, capsys, case, why):
    if case != 'no summaries':
        first_part(fake)
    if case == 'uncommitted':
        git(fake, 'init', '-q')
        (fake / SA.RECORD).write_text(RECORD_OK)
    elif case == 'changed':
        committed(fake)
        (fake / SA.RECORD).write_text(RECORD_OK.replace('false, "rerun"', 'true, "rerun"'))
    elif case == 'unledgered':
        committed(fake, ledger=False)
    elif case == 'unreadable':
        committed(fake, record=json.dumps(dict(departs=[], fault_found='no', rerun=False)))
    elif case == 'no summaries':
        committed(fake)
    elif case == 'none':
        git(fake, 'init', '-q')
    assert SA.main(['confirmation']) == 1
    assert not any(c.startswith(('confirmation', 'decision')) for c in calls(fake))   # no dataset scored
    assert why in capsys.readouterr().out


def test_the_second_part_scores_in_order_then_decides_its_printout_to_a_file(fake, capsys):
    first_part(fake)
    committed(fake)
    assert SA.main(['confirmation']) == 0
    assert calls(fake) == [f'confirmation {ds}' for ds in SA.DATASETS] + ['decision']
    out = capsys.readouterr().out
    assert 'verdicts' not in out                                        # the printout is not printed
    assert (fake / 'results/benchmark/confirm/decision_printout.txt').read_text() == 'verdicts: {...}\n'
    assert SA.main(['confirmation']) == 1                               # never twice: decision.json is written
    assert 'decision.json is written' in capsys.readouterr().out


def test_a_value_check_failing_stops_the_driver_and_its_value_is_not_printed(fake, capsys, monkeypatch):
    first_part(fake)
    committed(fake)
    monkeypatch.setenv('FAIL_AT', 'C4')
    assert SA.main(['confirmation']) == 1
    assert calls(fake) == ['confirmation C1', 'confirmation C2', 'confirmation C3', 'confirmation C4']
    out = capsys.readouterr().out
    assert 'ScorerError raised at benchmark/confirm/score.py:' in out and 'in claim3_variance' in out
    assert "one of the scorer's value checks fired" in out and VALUE not in out


def test_the_datasets_and_their_order():
    assert SA.DATASETS == ('C1', 'C2', 'C3', 'C4', 'C5', 'C8', 'C7', 'B1', 'B2', 'B6', 'B9', 'B11', 'T1', 'T2', 'T4',
                           'T5')
    assert SA.VALUE_CHECKS == {'claim1_bootstrap_L', 'claim3_variance'}
    assert SA.GUARDS == {'confirmation_guard', 'matrix_listed'} and SA.READABLE == {'NotAResultYet', 'TruthError'}


def test_the_value_checks_are_the_scorers():
    """The functions named as value checks raise the scorer's ScorerError with values in their message, and the
    readable classes and guards are the scorer's own."""
    import inspect
    import score as SC
    for f in SA.VALUE_CHECKS:
        src = inspect.getsource(getattr(SC, f))
        assert 'raise ScorerError(' in src, f
    assert issubclass(SC.NotAResultYet, SC.ScorerError) and hasattr(SC, 'TruthError')
    for g in SA.GUARDS:
        assert 'raise ScorerError(' in inspect.getsource(getattr(SC, g)), g


# ------------------------------------------------------------------------------------- sims.sh's scores stage
def test_sims_sh_scores_on_a_trial(tmp_path):
    """The stage scores every base member of the calibrated stage into <out>/scores/calibrated, its tables to
    scores_calibrated.log only, a triplet that fails logged by name and the stage ending with exit 1: on a trial of
    seeds 0 and 1 (Wright-Fisher at 0.39 alone) whose members are not generated, both fail by name."""
    out = tmp_path / 'trial'
    env = dict(os.environ, STAGED_INHIBITED='1', STAGED_OUT=str(out), STAGED_TRIAL_SEEDS='0 1')
    r = subprocess.run(['bash', os.path.join(ROOT, 'benchmark', 'staged', 'sims.sh'), 'scores'], capture_output=True,
                       text=True, env=env, cwd=ROOT)
    assert r.returncode == 1 and r.stdout == '' and r.stderr == ''      # nothing to the terminal
    log = (out / 'sims.log').read_text()
    assert 'scores: start (2 triplets of the calibrated stage)' in log
    for s in (0, 1):
        assert f'score wf_M100_K3_r{s}_base_s039: failed' in log
    assert 'scores: 2 triplets failed' in log
    assert (out / 'scores' / 'calibrated').is_dir() and (out / 'scores_calibrated.log').stat().st_size > 0
    src = open(os.path.join(ROOT, 'benchmark', 'staged', 'sims.sh')).read()
    arm = src[src.index('  scores)'):src.index('log "scores: done" ;;')]
    assert "calibrated_members | grep '_base_'" in arm and '--out "$OUT/scores/calibrated"' in arm
    assert '--runs "$RUNS"' in arm and '>> "$OUT/scores_calibrated.log" 2>&1' in arm


# --------------------------------------------------------------------------------- the check's printer (R8)
def rec(R_B, R_P, evaluated=None):
    return dict(R_B=list(R_B), R_P=list(R_P), evaluated=[True] * len(R_B) if evaluated is None else list(evaluated))


def test_the_printer_prints_the_hidden_check_alone(tmp_path, capsys):
    """claim3_check.py prints decide.claim3_check on claim3['hidden'] and claim3['seeds']['hidden'] alone: k, the
    entrants covered and not evaluable, each one's state with its d summary, bounded, departs, passes; nothing of the
    calibrated level or of claims 1 and 2 (planted values that never appear)."""
    planted = 98765.4321
    hidden = {e: rec([0, 0, 0], [0.0, 0.01, -0.01]) for e in DEC.CLAIM23}
    hidden['scrl'] = rec([0, 0, 0], [0.5, 0.52, 0.48])                    # departs
    hidden['fatecompass'] = rec([0, 0, np.nan], [0, 0.01, np.nan], [True, False, False])   # not evaluable
    sims = dict(claim1=dict(simulations=dict(wf=[planted])),
                claim2=dict(simulations=dict(wf=dict(D=[planted], E=[planted]))),
                claim3=dict(families=dict(wf={e: rec([planted], [planted]) for e in DEC.CLAIM23}), hidden=hidden,
                            seeds=dict(wf=1, lineagesim=1, hidden=3)))
    path = tmp_path / 'simulations.json'
    path.write_text(json.dumps(sims).replace('NaN', 'null'))
    assert CC.main([str(path)]) == 0
    out = capsys.readouterr().out
    want = DEC.claim3_check({e: dict(R_B=[np.nan if x is None else x for x in r['R_B']],
                                     R_P=[np.nan if x is None else x for x in r['R_P']], evaluated=r['evaluated'])
                             for e, r in json.loads(path.read_text())['claim3']['hidden'].items()}, 3)
    assert out == '\n'.join(CC.lines(want, 3)) + '\n'
    assert str(planted) not in out and '98765' not in out
    assert 'departs: scrl' in out and 'not evaluable (fewer than two thirds of the seeds evaluated): fatecompass' in out
    assert 'the check passes (at least one bounded, none departing): False' in out
    assert f"k = {want['k']} entrants covered" in out
