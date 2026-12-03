"""The window's further part (notes/benchmark/DEVIATIONS.md, deviation 1 and correction C11; PROTOCOL.md, section 8.3):
its run list, results/benchmark/matrix/window_further.tsv, which benchmark/stagec/window.sh reads (BENCH_WINDOW=1 bash
benchmark/stagec/window.sh further, on the night the coordinating session plans), and its hours.

The rows come from five sources, in this order, each run once:
1-4. the stages' further lists as benchmark/staged/real.sh writes them when a stage's passes end
  (benchmark/staged/real_plan.py --further): tier 1's results/benchmark/staged/real_further.txt, then tier 2's, the
  grid's and the media's real_further_<stage>.txt, each line "<dataset id> <inputs folder> <runs folder> <tool>";
5. the rows of the window's timed part made again by a ruling (RULED): B6/cellrank_native_remedy_direct, whose record
  correction C10 set aside, with the timed part's own cap and command (results/benchmark/matrix/window_timed.tsv).
Each row is made alone on 8 cores by benchmark/staged/run_real.sh, and reads as one of four kinds:
- a run over its time limit while sharing the machine (its record's verdict 'exceeded ...' and its 'alone' 0;
  correction C11): made again alone under the cap it ran at (its record's scheduling cap), the window stepping it up
  where it is stopped at a cap below 32 GiB;
- a run that needs the 32 GiB cap (its record's verdict 'not started: a run under the 32 GiB cap'): made at 32 GiB;
- a row made again by a ruling: made under the timed part's cap for it;
- already made: a record that is a result by run_real.sh's own rule, as its "already made" branch applies it in a
  window (finished, failed, killed by the memory limit, or over the limit unless made while sharing): printed as made,
  no hours, not written, so that a later night's list may be made from the same lists.
A row whose record reads as none of these keeps the run list from being written, as does a stage's list missing.
Rule 1's remedied runs are not rows: where a run made again stops at the tool's own check, its remedy is made in a slot
after the window, by its stage's next pass (C11).
The hours (notes/benchmark/REPORT_NOTES.md, "the method for any further evening"): a run over its time limit while
sharing takes the full 30 minutes (its record came to the limit); a run that needs the 32 GiB cap takes the size
model's time at its input's cells (benchmark/stageb/matrix_size.py), or the full 30 minutes where the model or any of
its records comes to the limit; a row made again by a ruling takes its set-aside record's time, or the full 30 minutes
where that came to the limit; the time between rows is negligible. Each is one attempt: a row stopped at a cap below
32 GiB and stepped up by the window takes more, so the hours are a lower bound wherever that happens.
Usage  env/matrix/bin/python -I benchmark/staged/window_further.py [--write] [--max-hours H] [--root DIR]
       without --write the rows and their hours are printed and nothing is written; --write writes the run list;
       --max-hours H: only the rows to make, in order, whose hours add up to at most H, the rest left for another
       night (whether the part takes one night or two is the coordinating session's decision);
       --root DIR: the folder the lists and records are read from (a test's; the run list is written there too).
"""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import cap_for as CF  # noqa: E402
import matrix_size as M  # noqa: E402

STAGED = os.path.join('results', 'benchmark', 'staged')
LISTS = (('tier1', os.path.join(STAGED, 'real_further.txt')),
         ('tier2', os.path.join(STAGED, 'real_further_tier2.txt')),
         ('grid', os.path.join(STAGED, 'real_further_grid.txt')),
         ('media', os.path.join(STAGED, 'real_further_media.txt')))
TIMED = os.path.join('results', 'benchmark', 'matrix', 'window_timed.tsv')
RULED = {'B6/cellrank_native_remedy_direct':
         'correction C10 (2026-11-28): its solve finished and our reading by name stopped it; its record set aside as '
         'cellrank_native_remedy_direct_superseded_c10, the row made again alone in the further part'}
OUT = os.path.join('results', 'benchmark', 'matrix', 'window_further.tsv')
LIMIT_S = 1800                                  # the 30-minute limit (benchmark/stageb/run_capped.sh)
FURTHER = 'not started: a run under the 32 GiB cap'   # benchmark/staged/real_plan.py's FURTHER
OVER = 'over its time limit while sharing'
NEEDS_32 = 'needs the 32 GiB cap'
BY_RULING = 'made again by a ruling'
MADE = 'already made'


def seconds(elapsed):
    """'h:mm:ss' or 'm:ss.ss' as seconds; None where there is none."""
    if not elapsed:
        return None
    s = 0.0
    for p in str(elapsed).split(':'):
        s = s * 60 + float(p)
    return s


def read(path):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def records(run_dir):
    """The run's record, then its earlier attempts' (run_status.attempt_<time>.json, benchmark/staged/run_real.sh)."""
    paths = [os.path.join(run_dir, 'run_status.json')] + sorted(glob.glob(os.path.join(run_dir,
                                                                                       'run_status.attempt_*.json')))
    return [r for r in (read(p) for p in paths) if r is not None] if os.path.exists(paths[0]) else []


def made_in_window(rec):
    """run_real.sh's own rule for a run already made, as its "already made" branch applies it in a window
    (BENCH_WINDOW=1): finished, failed (exit ...), killed by the memory limit, or over its time limit unless its
    record's 'alone' reads 0 (made while sharing, made again alone)."""
    v = str(rec.get('verdict', ''))
    if v.startswith('exceeded'):
        return str(rec.get('alone', '')) != '0'
    return v == 'finished' or v.startswith('failed (exit ') or v.startswith('killed by the memory limit')


def model_seconds(tool, cells):
    """The size model's time and verdict for the tool at the input's cells (its base tool's model, as cap_for reads it);
    the limit where there is no model."""
    try:
        s, verdict, _ = M.predict_full(M.model(CF.base_tool(tool)), int(cells))
        return float(s), verdict
    except Exception:                                                     # no model for this tool: the full limit
        return float(LIMIT_S), 'no model'


def cells_of(root, folder):
    m = read(os.path.join(root, folder, 'manifest.json'))
    try:
        return int(m['cells']) if m is not None else None
    except (TypeError, KeyError, ValueError):
        return None


def base(stage, ds, folder, runs, tool, root) -> dict:
    return dict(stage=stage, dataset=ds, folder=folder, runs=runs, tool=tool, kind=None,
                run_id=f'{os.path.relpath(os.path.join(root, runs), os.path.join(root, STAGED))}/{tool}',
                command=f'bash benchmark/staged/run_real.sh {ds} {folder} {runs} {tool}')


def row(stage, ds, folder, runs, tool, root=ROOT):
    """One line of a stage's further list: its kind, cap, hours (seconds) and command; kind None where its record reads
    as none of the kinds (the list is then not written)."""
    rec = base(stage, ds, folder, runs, tool, root)
    recs = records(os.path.join(root, runs, tool))
    if not recs:
        rec['why'] = 'no record'
        return rec
    first = recs[0]
    verdict = str(first.get('verdict', ''))
    rec['verdict'] = verdict
    if made_in_window(first):
        rec.update(kind=MADE, seconds=0.0, basis=f'its record is a result: {verdict}')
        return rec
    cells = cells_of(root, folder)
    if cells is None:
        rec['why'] = f'no manifest at {folder}'
        return rec
    rec['cells'] = cells
    longest = max((s for s in (seconds(x.get('elapsed')) for x in recs) if s is not None), default=0.0)
    if verdict.startswith('exceeded') and str(first.get('alone', '')) == '0':
        rec.update(kind=OVER, cap=int(first.get('scheduling_cap_gib') or CF.cap(tool, cells)), seconds=float(LIMIT_S),
                   basis='its record came to the 30-minute limit while sharing')
    elif verdict.startswith(FURTHER):
        s, mv = model_seconds(tool, cells)
        full = mv in ('over 30 minutes', 'no model') or s >= LIMIT_S or longest >= LIMIT_S
        rec.update(kind=NEEDS_32, cap=32, seconds=float(LIMIT_S) if full else s,
                   basis=('the full 30 minutes: the model or a record comes to the limit' if full else
                          f"the size model's time at {cells} cells ({mv})"))
    else:
        rec['why'] = f'its record reads as none of the kinds: {verdict!r}, alone {first.get("alone")!r}'
    return rec


def timed_rows(root=ROOT):
    """{run_id: (cap, command)} of the window's timed part's run list."""
    out = {}
    try:
        with open(os.path.join(root, TIMED)) as fh:
            for line in fh:
                parts = line.rstrip('\n').split('\t')
                if len(parts) == 3 and not parts[0].startswith('#') and parts[0] != 'run_id':
                    out[parts[0]] = (parts[1], parts[2])
    except OSError:
        pass
    return out


def ruled_row(run_id, why, root=ROOT, timed=None):
    """A row of the timed part made again by a ruling: the timed part's own cap and command; already made where its
    record is a result by run_real.sh's rule; its hours its set-aside record's time (<tool>_superseded*)."""
    timed = timed_rows(root) if timed is None else timed
    if run_id not in timed:
        return dict(stage='timed (ruled)', run_id=run_id, kind=None, ruling=why,
                    why=f'not in the timed part\'s run list ({TIMED})')
    cap, command = timed[run_id]
    words = command.split()
    ds, folder, runs, tool = words[-4:]
    rec = dict(base('timed (ruled)', ds, folder, runs, tool, root), run_id=run_id, command=command, ruling=why)
    first = (records(os.path.join(root, runs, tool)) or [None])[0]
    if first is not None and made_in_window(first):
        rec.update(kind=MADE, seconds=0.0, verdict=str(first.get('verdict', '')),
                   basis=f"its record is a result: {first.get('verdict')}")
        return rec
    aside = [r for r in (read(p) for p in sorted(glob.glob(os.path.join(root, runs, f'{tool}_superseded*',
                                                                        'run_status.json')))) if r is not None]
    times = [s for s in (seconds(r.get('elapsed')) for r in aside) if s is not None]
    s = max(times) if times else float(LIMIT_S)
    full = s >= LIMIT_S
    rec.update(kind=BY_RULING, cap=int(cap), seconds=float(LIMIT_S) if full else s,
               verdict=str(first.get('verdict', '')) if first is not None else 'no record (set aside)',
               basis=('the full 30 minutes' if full else 'its set-aside record\'s time') if times else
               'the full 30 minutes: no set-aside record')
    return rec


def rows(root=ROOT):
    """Every source, in order; (rows, missing lists)."""
    out, missing, seen = [], [], set()
    for stage, path in LISTS:
        p = os.path.join(root, path)
        if not os.path.exists(p):
            missing.append(path)
            continue
        with open(p) as fh:
            for line in fh:
                parts = line.split()
                if len(parts) != 4 or parts[0].startswith('#') or tuple(parts) in seen:
                    continue
                seen.add(tuple(parts))
                out.append(row(stage, *parts, root=root))
    timed = timed_rows(root)
    for run_id, why in RULED.items():
        r = ruled_row(run_id, why, root, timed)
        key = (r.get('dataset'), r.get('folder'), r.get('runs'), r.get('tool'))
        if key not in seen:
            seen.add(key)
            out.append(r)
    return out, missing


def to_make(rs):
    return [r for r in rs if r['kind'] not in (None, MADE)]


def take(rs, max_hours=None):
    """The rows to make, in order, while their hours add up to at most max_hours (all of them without a bound)."""
    rs = to_make(rs)
    if max_hours is None:
        return rs
    out, total = [], 0.0
    for r in rs:
        if total + r['seconds'] > max_hours * 3600 + 1e-9:
            break
        out.append(r)
        total += r['seconds']
    return out


def summary(chosen, rs, missing):
    lines, by = [], {}
    for r in chosen:
        k = (r['stage'], r['kind'])
        by.setdefault(k, [0, 0.0])
        by[k][0] += 1
        by[k][1] += r['seconds']
    for (stage, kind), (n, s) in by.items():
        lines.append(f'{stage}: {n} rows {kind}, {s / 3600:.2f} h')
    total = sum(r['seconds'] for r in chosen)
    lines.append(f'{len(chosen)} rows to make, {total / 3600:.2f} h in all (one attempt each: a lower bound where a '
                 'row is stepped up from a cap below 32 GiB)')
    made = [r for r in rs if r['kind'] == MADE]
    if made:
        lines.append(f'{len(made)} rows already made (results by run_real.sh\'s rule): not written')
    for m in missing:
        lines.append(f'missing: {m} (its stage has not ended)')
    return lines, total


def write(rs, root=ROOT):
    path = os.path.join(root, OUT)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as fh:
        fh.write('# The window\'s further part (DEVIATIONS.md, deviation 1 and correction C11), written by '
                 'benchmark/staged/window_further.py: each run alone on 8 cores; a run over its time limit while sharing '
                 'made again under the cap it ran at, a run that needs the 32 GiB cap at 32 GiB, a row of the timed part '
                 'made again by a ruling under its own cap. Remedies are made in a slot after the window, by the stage\'s '
                 'next pass.\n')
        fh.write('run_id\tcap_gib\tcommand\n')
        for r in rs:
            fh.write(f"{r['run_id']}\t{r['cap']}\t{r['command']}\n")
    os.replace(tmp, path)
    return path


def main(argv):
    root = os.path.abspath(argv[argv.index('--root') + 1]) if '--root' in argv else ROOT
    max_hours = float(argv[argv.index('--max-hours') + 1]) if '--max-hours' in argv else None
    rs, missing = rows(root)
    bad = [r for r in rs if r['kind'] is None]
    chosen = take(rs, max_hours)
    for r in rs:
        if r['kind'] is None:
            note = f"  (none of the kinds: {r.get('why', '')})"
        elif r['kind'] == MADE:
            note = f"  ({r.get('basis')}: not written)"
        elif r not in chosen:
            note = '  (left for another night)'
        else:
            note = ''
        print(f"{r['run_id']}\t{r.get('cap', '-')} GiB\t{(r.get('seconds') or 0) / 60:.1f} min\t{r['kind']}{note}")
    lines, total = summary(chosen, rs, missing)
    for x in lines:
        print(x)
    if max_hours is not None:
        print(f'within {max_hours:g} h: {len(chosen)} rows; {len(to_make(rs)) - len(chosen)} left for another night')
    if '--write' not in argv:
        return 0
    if missing or bad:
        print('the run list is not written while a stage\'s further list is missing or a row reads as none of the kinds',
              file=sys.stderr)
        return 1
    print(f'{os.path.relpath(write(chosen, root), root)}: {len(chosen)} rows, {total / 3600:.2f} h')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
