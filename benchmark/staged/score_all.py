"""The scoring of the confirmation data in the coordinating session's order (its plan and go of 2026-11-30, with its
four changes), from master's installed code. Two parts, with the record of R8 between them:

  env/matrix/bin/python -I benchmark/staged/score_all.py simulations
      1. score.py grid            the culture's tuned settings, frozen (results/benchmark/confirm/grid_tuned.json)
      2. sims.sh scores           claim 3's calibrated-stage triplets (results/benchmark/staged/scores/calibrated)
      3. simulations.py           the simulations' summaries (results/benchmark/confirm/simulations.json)
      4. claim3_check.py          claim 3's check at the hidden level, printed in full, then the driver stops
  The coordinating session writes notes/benchmark/claim3_check_record.json from it; the record is committed and named
  in the ledger.
  env/matrix/bin/python -I benchmark/staged/score_all.py confirmation
      5. score.py confirmation <id> --cleared, one dataset at a time (DATASETS, in that order)
      6. decision.py              results/benchmark/confirm/decision.json, its printout to decision_printout.txt
  The second part refuses to start unless the record is there, committed as it is in the working tree, named in the
  committed ledger, and readable by decision.claim3_record; and unless the summaries of the first part are written.
A part does not run twice by mistake: the first refuses once the record is written (a second run is R8's rerun of the
triplets, on the coordinating session's word), the second once decision.json is written (scoring again after the
first reading is a deviation). The frozen grid record already written is kept (write_grid_tuned).

What it prints: one line per step and dataset, with its start, its exit code, its time and the file written with its
size, and step 4's check in full. Every program's own output goes to its log under results/benchmark/confirm/score_logs
and is not printed. The record and decision.py's printout are the only results read. On a failure it prints the
exception's class and where it was raised (file, line and function of the last frame of its log's last traceback),
and stops. The message is printed only where it names a run, a check or a file: for NotAResultYet and TruthError, and
for a raise in a guard (confirmation_guard, matrix_listed). A ScorerError from one of the scorer's value checks
(claim1_bootstrap_L, claim3_variance), whose messages hold an entrant's values, is named as such, and its message is
not printed. No scores/<id>.json is opened here. Each step that computes runs in an 8-core slot (slot.sh --cap 8); the
two short ones (steps 4 and 6) run on cores 20-23. One run of the driver at a time.
"""
import fcntl
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))     # where the steps run (a test sets its own)
REPO = ROOT                                                  # this repository: decision.claim3_record's reader
PY = 'env/matrix/bin/python'
CONFIRM = os.path.join('results', 'benchmark', 'confirm')
LOGS = os.path.join(CONFIRM, 'score_logs')
DATASETS = ('C1', 'C2', 'C3', 'C4', 'C5', 'C8', 'C7', 'B1', 'B2', 'B6', 'B9', 'B11', 'T1', 'T2', 'T4', 'T5')
RECORD = os.path.join('notes', 'benchmark', 'claim3_check_record.json')
LEDGER = os.path.join('notes', 'benchmark', 'LEDGER.md')
SLOT = ['bash', 'benchmark/stageb/slot.sh', '--cap', '8', '--']
SHORT = ['taskset', '-c', '20-23']
READABLE = {'NotAResultYet', 'TruthError'}            # their messages name a run, a check or a file
GUARDS = {'confirmation_guard', 'matrix_listed'}
VALUE_CHECKS = {'claim1_bootstrap_L', 'claim3_variance'}   # their ScorerErrors' messages hold an entrant's values
FRAME = re.compile(r'^\s*File "([^"]+)", line (\d+), in (\S+)')


class Stop(Exception):
    """The driver stops here; the reason has been printed."""


def say(*a):
    print(time.strftime('%Y-%m-%d %H:%M:%S'), *a, flush=True)


def at(rel):
    return os.path.join(ROOT, rel)


def failure_report(text):
    """What a failed step's log may show: dict(cls, file, line, func, message or None, note or None) from its last
    traceback, or None where it holds none. The message only for READABLE classes and raises in GUARDS."""
    blocks = text.split('Traceback (most recent call last):')
    if len(blocks) < 2:
        return None
    lines = blocks[-1].splitlines()
    last, after = None, -1
    for i, ln in enumerate(lines):
        m = FRAME.match(ln)
        if m:
            last, after = m, i
    if last is None:
        return None
    exc = next((ln for ln in lines[after + 1:] if ln.strip() and not ln[0].isspace()), '')
    head, _, msg = exc.partition(':')
    cls = head.strip().rsplit('.', 1)[-1] or 'unknown'
    func = last.group(3)
    readable = cls in READABLE or func in GUARDS
    note = None
    if cls == 'ScorerError' and func in VALUE_CHECKS:
        note = ('one of the scorer\'s value checks fired: its message holds values and is not printed; the '
                'coordinating session is told, and the cause is found on a toy')
    return dict(cls=cls, file=os.path.relpath(last.group(1), ROOT) if last.group(1).startswith(ROOT)
                else last.group(1), line=int(last.group(2)), func=func,
                message=msg.strip() if readable else None, note=note)


def failed(name, log, rc):
    rep = failure_report(open(at(log), errors='replace').read()) if os.path.exists(at(log)) else None
    if rep is None:
        say(f'{name}: exit {rc}; no traceback in its log ({log}, not printed)')
    else:
        say(f"{name}: exit {rc}: {rep['cls']} raised at {rep['file']}:{rep['line']} in {rep['func']}")
        if rep['message'] is not None:
            say(f"{name}: its message ({rep['cls']}{' in a guard' if rep['func'] in GUARDS else ''}): {rep['message']}")
        else:
            say(f'{name}: its message stays in {log}')
        if rep['note']:
            say(f"{name}: {rep['note']}")
    raise Stop(name)


def run(name, cmd, log, out=None, stdout=None, fresh=True):
    """One step: its command from the repository's root, stdout and stderr to its log (stdout to `stdout` where given);
    exit 0 and, where `out` is given, that file written during the step (or there, with fresh False), or the driver
    stops."""
    os.makedirs(at(LOGS), exist_ok=True)
    say(f'{name}: start')
    t0 = time.time()
    with open(at(log), 'w') as fh:
        so = open(at(stdout), 'w') if stdout else fh
        try:
            rc = subprocess.run(cmd, cwd=ROOT, stdout=so, stderr=fh, stdin=subprocess.DEVNULL).returncode
        finally:
            if stdout:
                so.close()
    dt = time.time() - t0
    if rc != 0:
        failed(name, log, rc)
    if out is not None:
        if not os.path.exists(at(out)) or (fresh and os.path.getmtime(at(out)) < t0):
            say(f'{name}: exit 0 after {dt:.0f} s, but {out} was not written')
            raise Stop(name)
        say(f'{name}: exit 0, {dt:.0f} s, wrote {out} ({os.path.getsize(at(out))} bytes)')
    else:
        say(f'{name}: exit 0, {dt:.0f} s')
    return dt


def lock():
    os.makedirs(at(LOGS), exist_ok=True)
    fh = open(at(os.path.join(LOGS, '.score_all.lock')), 'w')
    try:
        fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        say('another run of the driver holds its lock: not started')
        raise Stop('lock')
    return fh


def failed_triplets(t0):
    """The triplets sims.sh scores logged as failed since t0, by name (its log's own lines: no value)."""
    path, out = at(os.path.join('results', 'benchmark', 'staged', 'sims.log')), []
    since = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(t0 - 1))
    for ln in open(path, errors='replace') if os.path.exists(path) else []:
        m = re.match(r'^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)  score (\S+): failed$', ln.strip())
        if m and m.group(1) >= since:
            out.append(m.group(2))
    return out


def part_simulations():
    if os.path.exists(at(RECORD)):
        say(f'not started: {RECORD} is written; the first part runs again only on the coordinating session\'s word '
            f'(R8\'s rerun of the triplets)')
        raise Stop('record exists')
    run('1 grid', SLOT + [PY, '-I', '-W', 'ignore', 'benchmark/confirm/score.py', 'grid'],
        os.path.join(LOGS, 'grid.log'), out=os.path.join(CONFIRM, 'grid_tuned.json'), fresh=False)
    t0 = time.time()                             # (a frozen choice already written stays as it is: write_grid_tuned)
    try:
        run('2 sims.sh scores', SLOT + ['bash', 'benchmark/staged/sims.sh', 'scores'],
            os.path.join(LOGS, 'sims_scores.log'))
    except Stop:
        for name in failed_triplets(t0):
            say(f'2 sims.sh scores: failed: {name}')
        raise
    folder = at(os.path.join('results', 'benchmark', 'staged', 'scores', 'calibrated'))
    new = [f for f in os.listdir(folder) if f.endswith('.json') and os.path.getmtime(os.path.join(folder, f)) >= t0]
    say(f'2 sims.sh scores: {len(new)} triplets scored into results/benchmark/staged/scores/calibrated')
    t0 = time.time()
    run('3 simulations', SLOT + [PY, '-I', '-W', 'ignore', 'benchmark/confirm/simulations.py'],
        os.path.join(LOGS, 'simulations.log'))
    full, partial = at(os.path.join(CONFIRM, 'simulations.json')), at(os.path.join(CONFIRM, 'simulations_partial.json'))
    if not os.path.exists(full) or os.path.getmtime(full) < t0:
        missing = '?'
        if os.path.exists(partial) and os.path.getmtime(partial) >= t0:
            with open(partial) as fh:
                missing = json.load(fh).get('missing')           # the parts missing, by name: no value
        say(f'3 simulations: only simulations_partial.json was written; missing: {missing}')
        raise Stop('3 simulations')
    say(f"3 simulations: wrote {os.path.join(CONFIRM, 'simulations.json')} ({os.path.getsize(full)} bytes)")
    out = os.path.join(CONFIRM, 'claim3_check.txt')
    run('4 the check at the hidden level', SHORT + [PY, '-I', '-W', 'ignore', 'benchmark/confirm/claim3_check.py'],
        os.path.join(LOGS, 'claim3_check.log'), out=out, stdout=out)
    with open(at(out)) as fh:
        print(fh.read(), end='', flush=True)
    say(f'stop: the coordinating session writes {RECORD} from the check above; it is committed and named in the '
        f'ledger; then: {PY} -I benchmark/staged/score_all.py confirmation')
    return 0


def git(*args):
    return subprocess.run(['git', '-C', ROOT] + list(args), capture_output=True, text=True)


def record_ready():
    """Why the second part may not start, or None: the record there, committed as it is, named in the committed
    ledger, readable by decision.claim3_record; and the first part's summaries written."""
    if not os.path.exists(at(RECORD)):
        return f'{RECORD} is not written'
    if git('ls-files', '--error-unmatch', RECORD).returncode != 0:
        return f'{RECORD} is not committed'
    if git('diff', '--quiet', 'HEAD', '--', RECORD).returncode != 0:
        return f'{RECORD} differs from its committed version'
    led = git('show', f'HEAD:{LEDGER}')
    if led.returncode != 0 or 'claim3_check_record.json' not in led.stdout:
        return f'{RECORD} is not named in the committed ledger'
    sys.path.insert(0, os.path.join(REPO, 'benchmark', 'confirm'))
    import decision as DN
    try:
        DN.claim3_record(at(RECORD))
    except (ValueError, KeyError, json.JSONDecodeError) as e:
        return f'{RECORD} is not a record decision.py reads ({type(e).__name__})'
    if not os.path.exists(at(os.path.join(CONFIRM, 'simulations.json'))):
        return 'the first part\'s summaries (simulations.json) are not written'
    return None


def part_confirmation():
    if os.path.exists(at(os.path.join(CONFIRM, 'decision.json'))):
        say('not started: decision.json is written; scoring again after the first reading is a deviation, made only on '
            'the coordinating session\'s word')
        raise Stop('decision exists')
    why = record_ready()
    if why:
        say(f'not started: {why}')
        raise Stop('record')
    say(f'{RECORD}: committed and named in the ledger')
    for ds in DATASETS:
        run(f'5 confirmation {ds}', SLOT + [PY, '-I', '-W', 'ignore', 'benchmark/confirm/score.py', 'confirmation', ds,
                                            '--cleared'],
            os.path.join(LOGS, f'confirmation_{ds}.log'), out=os.path.join(CONFIRM, 'scores', f'{ds}.json'))
    printout = os.path.join(CONFIRM, 'decision_printout.txt')
    run('6 decision', SHORT + [PY, '-I', '-W', 'ignore', 'benchmark/confirm/decision.py'],
        os.path.join(LOGS, 'decision.log'), out=os.path.join(CONFIRM, 'decision.json'), stdout=printout)
    say(f'6 decision: its printout in {printout} ({os.path.getsize(at(printout))} bytes), not printed here')
    return 0


def main(argv):
    part = argv[0] if argv else ''
    if part not in ('simulations', 'confirmation'):
        print(__doc__)
        return 2
    try:
        held = lock()
        try:
            return part_simulations() if part == 'simulations' else part_confirmation()
        finally:
            held.close()
    except Stop:
        return 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
