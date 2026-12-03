"""Rule 1 on a real dataset (notes/benchmark/PROTOCOL.md, section 8.3): is a tool's remedied run to be made after its
default run on one dataset's inputs? By the default's verdict and message (correction C8; the coordinating session's
reading of 2026-11-27, the confirmation scorer's condition: benchmark/confirm/score.py, REMEDY_MESSAGES and
remedy_stands, which benchmark/tests/test_remedy_real.py checks are the same): it is
  - where the default was stopped by the tool's own check with the message that names the remedy, read in the run's
    final exception (the last traceback's line, never the phrase anywhere in its log; the coordinating session's
    second reading of the scorer): CellRank's "value(s) are negative" or "value(s) do not sum to 1", whose message
    names the direct solver; Palantir's "No cells provided for run_palantir terminal_states", matched whole; or
  - where Palantir's default finished without an estimate for an end in any cell (rule 3: an end with no terminal
    cell),
and the remedied run has not been made. A default killed at a memory cap, over the time limit, recorded as not run, or
failed with any other error did not finish (rule 2): no remedy follows it. A default that finished otherwise is its own
result (CellRank's without an estimate for any scored cell among them: rule 2). Before C8 a remedy followed any default
that did not finish, or finished without an estimate for any scored cell; the scorer tables a remedied run made so
after a cap, the time limit or another error as made and not used.
A default run that was not started, or has no record, is not a failure of the tool: no remedy is made after it.
rule1() is also the driver's plan's (benchmark/staged/real_plan.py: the remedied runs it lists, and rules 1 and 2 in
its outcome), with read=False before every default at L has its verdict (deviation 4: the verdict and the log's message
are read, no shares).
The scored cells (scored_rows, read by the plan and the pre-flight): a confirmation dataset's inputs mark them (obs.csv,
column 'scored'; benchmark/confirm/inputs.py); a discovery dataset's (the culture's and CellTag's, whose snapshots at L
have no such column) are the discovery truth's at the primary minimum (benchmark/truth.py), found by each cell's row in
its file (column full_cell; correction C6: the reader knew the culture's only, so that on CellTag's snapshot the
decision stopped wherever the default had finished).
Only whether an estimate exists is read; no score is computed.
Usage  env/matrix/bin/python -I benchmark/staged/remedy_real.py <inputs folder> <runs folder> <remedied tool>
Prints one line, 'needed: <why>' or 'not made: <why>'.
"""
import json
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
from score_perturbed import REMEDIED, read_run  # noqa: E402

DEFAULT_OF = {v: k for k, v in REMEDIED.items()}
# the native arm's remedied runs, decided in the same way (section 3.4; benchmark/stagec/native.sh)
DEFAULT_OF.update(cellrank_native_remedy_direct='cellrank_native', palantir_native_fallback='palantir_native')


def status(runs, name):
    path = os.path.join(runs, name, 'run_status.json')
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh).get('verdict', '')


def scored_rows(inputs):
    obs = pd.read_csv(os.path.join(inputs, 'obs.csv'), keep_default_na=False)
    if 'scored' in obs.columns:
        return np.flatnonzero(obs['scored'].astype(str).isin(['True', 'true']).to_numpy())
    with open(os.path.join(inputs, 'manifest.json')) as fh:
        man = json.load(fh)
    if man.get('dataset') not in ('larry', 'celltag'):
        raise SystemExit(f'{inputs}: no scored column, and not a discovery dataset\'s inputs (the culture, CellTag)')
    sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
    import truth as T
    rows = np.asarray(T.load(man['dataset'], T.PRIMARY_MIN_LATER)['rows'])
    full = obs['full_cell' if 'full_cell' in obs.columns else 'cell'].to_numpy()
    return np.flatnonzero(np.isin(full, rows))


SETTING = re.compile(r'^(.+)_((CR|PAL|SCRL|STOT|MOS|PBA|FC|WOT|PRE|SL|STEM)-A?[0-9]+)$')      # a setting of the grid (SETTINGS_GRID.md)
# the messages of the tools' own checks that name the remedy (correction C8), read in the run's final exception, with
# Palantir's matched whole: benchmark/confirm/score.py's REMEDY_MESSAGES, WHOLE_MESSAGE, EXCEPTION and final_exception
REMEDY_MESSAGES = {'cellrank': (r'value\(s\) are negative', r'value\(s\) do not sum to 1'),
                   'palantir': (r'No cells provided for run_palantir terminal_states',)}
WHOLE_MESSAGE = ('palantir',)
EXCEPTION = re.compile(r'[A-Za-z_][\w.]*(?:Error|Exception|Exit|Interrupt|Iteration|Warning)(?:: .*)?')
LOGS = ('run.log', 'stderr.txt')


def final_exception(log):
    """The run's final exception as Python printed it ('Type: message', the message's first line), from the log's last
    traceback; '' where the log holds none."""
    i = log.rfind('Traceback (most recent call last):')
    if i < 0:
        return ''
    for line in log[i:].splitlines()[1:]:
        if line and not line[0].isspace() and EXCEPTION.fullmatch(line):
            return line
    return ''


def split(name):
    """(the run's name less its setting and seed, the setting's suffix, the seed's suffix):
    'cellrank_remedy_direct_CR-3_seed2' -> ('cellrank_remedy_direct', '_CR-3', '_seed2')."""
    base, _, k = name.rpartition('_seed')
    base, seed = (base, f'_seed{k}') if base and k.isdigit() else (name, '')   # under the method's own seed k
    m = SETTING.match(base)                                  # under a setting of the grid: its own default
    return (m.group(1), '_' + m.group(2), seed) if m else (base, '', seed)


def entrant_of(name):
    """The entrant of a run's name: 'cellrank_native_CR-3_seed2' and 'cellrank_native_remedy_direct' -> 'cellrank'."""
    base = split(name)[0]
    base = DEFAULT_OF.get(base, base)
    return base[:-len('_native')] if base.endswith('_native') else base


def stopped_by_check(runs, tool):
    """The message of the tool's own check that names the remedy, where the default run's final exception is it; else
    None."""
    log = ''
    for f in LOGS:
        path = os.path.join(runs, tool, f)
        if os.path.exists(path):
            with open(path, errors='replace') as fh:
                log += fh.read()
    exc, entrant = final_exception(log), entrant_of(tool)
    for rx in REMEDY_MESSAGES.get(entrant, ()):
        hit = (re.fullmatch(r'[\w.]+: (?:' + rx + ')', exc) if entrant in WHOLE_MESSAGE else
               re.search(rx + r'[^\n]{0,120}', exc))
        if hit:
            return hit.group(0)[:140]
    return None


def rule1(runs, tool, ends=None, n=None, read=True):
    """Whether rule 1's remedied run follows the default run `tool` in `runs` (correction C8): (True, why) where the
    default was stopped by the tool's own check with the message that names the remedy, or where Palantir's default
    finished without an estimate for an end in any cell (rule 3); (False, why) where it finished otherwise, or did not
    finish for any other reason (rule 2: a cap, the time limit, a run recorded as not run, any other error); (None, why)
    where it has no record, or, with read=False (deviation 4: no shares read), where only its shares could tell
    (Palantir's finished default). ends, n: the inputs' fates and number of cells (needed where read)."""
    if entrant_of(tool) not in REMEDY_MESSAGES:
        return False, f'{tool}: no remedied run for this entrant'
    v = status(runs, tool)
    if v is None:
        return None, f'the default run of {tool} has no record'
    if v.startswith('failed (exit'):
        hit = stopped_by_check(runs, tool)
        if hit:
            return True, f'the default run of {tool} was stopped by its own check ({hit})'
        return False, f'the default run of {tool} {v}, not at the check that names the remedy (rule 2: did not finish)'
    if v == 'finished':
        if entrant_of(tool) != 'palantir':
            return False, f'the default run of {tool} finished'
        if not read:
            return None, (f'the default run of {tool} finished (whether an end has no estimate: its shares, not read '
                          'yet)')
        P, got = read_run(runs, tool, list(ends), int(n))
        if P is None:
            return False, f'the default run of {tool} finished without shares ({got}; rule 2: no estimate)'
        missing = [e for j, e in enumerate(ends) if not np.isfinite(P[:, j]).any()]
        if missing:
            return True, f'the default run of {tool} finished without an estimate for {", ".join(missing)} (rule 3)'
        return False, f'the default run of {tool} finished with an estimate for every end'
    return False, (f'the default run of {tool}: {v} (rule 2: did not finish; no remedy follows a cap, the time '
                   'limit or a run not made)')


def decide(inputs, runs, remedy):
    base, setting, seed = split(remedy)
    if base not in DEFAULT_OF:
        raise SystemExit(f'{remedy} is not a remedied run of rule 1 ({", ".join(DEFAULT_OF)})')
    tool = DEFAULT_OF[base] + setting + seed
    done = status(runs, remedy)
    if done is not None and not done.startswith('not started'):
        return False, f'the remedied run has been made ({done})'
    own = status(runs, tool)
    if own is None:
        return False, f'the default run of {tool} has no record'
    if own.startswith('not started'):
        return False, f'the default run of {tool} was not started'
    with open(os.path.join(inputs, 'manifest.json')) as fh:
        man = json.load(fh)
    need, why = rule1(runs, tool, list(man['ends']), int(man['cells']))
    return bool(need), why


if __name__ == '__main__':
    a = sys.argv[1:]
    if len(a) != 3:
        raise SystemExit('usage: remedy_real.py <inputs folder> <runs folder> <remedied tool>')
    need, why = decide(*a)
    print(('needed: ' if need else 'not made: ') + why.replace('"', "'"))
