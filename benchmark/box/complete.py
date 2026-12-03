"""Completeness check of a job: every planned run has a record, finished or with its recorded cause; with --strict, the
checks that must also hold before a destroy.

    python3 -I complete.py --root DIR [--tag matrix] [--json OUT.json] [--strict]
    python3 -I complete.py --laptop-shares         (laptop: writes benchmark/box/finish_share_laptop.json)
DIR holds capsule/ (with results/) and out/ (with out/job/<tag>/RUNLIST.tsv and receipts/): the box itself
(/root/bench) or the laptop's checked copy of it. The plan is the run list the job wrote at its start; its sha256
(RUNLIST.tsv.sha256) is checked first. Each planned run is
- finished: the wrapper's record says "finished";
- a result with its cause: another verdict of a run that ran (a cap, a failure, no estimate);
- recorded, not a result: not started, stopped at the light cap, given up, stopped by the guard;
- not run, with its cause: the receipt names why (environment, cross-check, GPU entrant, data);
- MISSING: neither a record nor a receipt with a cause.
A record counts only if the receipt names its sha256 and the file still has it, or (no receipt) if it was written after
the job started, so that a record copied in with the capsule never counts.
--strict (finish_and_destroy.sh, before any destroy) also requires:
- every planned run ran: a run not run on the box because a whole step failed (an environment not built, a cross-check
  that did not pass, a dataset not fetched, checked or built, a cap above the box's memory) makes the matrix
  incomplete, and so does a run recorded without a result (not started, stopped at the light cap, given up, stopped by
  the guard, or killed by the machine: an out-of-memory kill below the cap or a signal, run again once and killed
  again); the one planned exception is a GPU entrant left to the laptop with PRESCIENT_ON_BOX=0. The box is then
  stopped and reported, never destroyed;
- the return manifest (out/RETURN-SHA256.txt) is not empty, and lists the record of every run that ran;
- for each entrant with at least 10 runs that ran, the share that finished is at least the laptop's share for that
  entrant (finish_share_laptop.json: its stage B and C records) less 0.20, and over all entrants at least the laptop's
  less 0.10 (a broken environment or a full disk fails far more runs than the matrix's caps do); each share is read only
  over at least 10 runs (a job of a few runs, option B's, has none to read);
- no run's log shows a full disk (No space left on device, errno 28);
- every file left on the box (out/RETURN-EXCLUDED.tsv) is of a kind that is never a result: perturbed input, work or
  tmaps intermediate, h5ad input, true-size input; and no file was held back for holding a secret
  (out/RETURN-SECRETS.txt).
Exit 0 when complete (and, with --strict, every check holds), 1 otherwise.
"""
import argparse
import calendar
import csv
import glob
import hashlib
import json
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
NOT_RESULT = ('not started', 'stopped at the light cap', 'given up', 'stopped by the guard',
              'killed by an out-of-memory kill below the cap', 'killed by a signal')   # the last two: faults of the machine
NEVER_RESULTS = ('perturbed input', 'work intermediate', 'tmaps intermediate', 'h5ad input', 'true-size input')
TOOLS = ('cellrank', 'palantir', 'scrl', 'floors', 'statot', 'moscot', 'pba', 'wot', 'fatecompass', 'lineageot',
         'slingshot', 'stemnet', 'prescient')
SHARE_MARGIN, OVERALL_MARGIN, MIN_RUNS = 0.20, 0.10, 10
PLANNED_ELSEWHERE = ('PRESCIENT_ON_BOX=0',)          # the only "not run" that the plan itself foresees


def cause(why):
    w = (why or '').split(' (')[0]
    for p in ('not run on the box: ', 'not run: '):
        w = w[len(p):] if w.startswith(p) else w
    return w[:90]


def base_tool(t):
    t = t.split('_seed')[0]
    return next((k for k in sorted(TOOLS, key=len, reverse=True) if t == k or t.startswith(k + '_')), t)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def classify(run, cap, rec_dir, job_start):
    rp = os.path.join(rec_dir, run['run_id'] + '.json')
    receipt = json.load(open(rp)) if os.path.exists(rp) else None
    record, verdict = None, None
    if run['record'] != '-':
        p = os.path.join(cap, run['record'])
        if os.path.exists(p):
            try:
                record = json.load(open(p))
                verdict = record.get('verdict')
            except (OSError, ValueError):
                return 'MISSING', f'record unreadable: {run["record"]}', receipt
            if receipt and receipt.get('record_sha256') and receipt['record_sha256'] != sha256(p):
                return 'MISSING', 'record changed after the receipt was written', receipt
            if not receipt:
                started = record.get('started') or ''
                if started and job_start and started < job_start:
                    record, verdict = None, None          # copied in with the capsule, not this job's
    note = (receipt or {}).get('note') or ''
    if verdict == 'finished':
        return 'finished', verdict, receipt
    if verdict and verdict.startswith('not run'):
        return 'not run, cause recorded', verdict, receipt
    if verdict and any(x in verdict for x in NOT_RESULT):
        return 'recorded, not a result', verdict, receipt
    if verdict:
        return 'result with its cause', verdict, receipt
    if note:
        kind = 'recorded, not a result' if any(x in note for x in NOT_RESULT) else 'not run, cause recorded'
        return kind, note, receipt
    if receipt and run['record'] == '-':
        return ('finished' if receipt.get('exit_code') == 0 else 'result with its cause'), f"exit {receipt.get('exit_code')}", receipt
    return 'MISSING', 'no record and no receipt with a cause', receipt


def laptop_shares():
    """Each entrant's finished share in the laptop's stage B and C records (the dry run and its draws, the native arm)."""
    root = os.path.abspath(os.path.join(HERE, '..', '..', 'results', 'benchmark'))
    n, f = {}, {}
    for p in glob.glob(os.path.join(root, 'stageb', 'dryrun', '**', 'run_status.json'), recursive=True) + \
            glob.glob(os.path.join(root, 'stagec', 'native', '**', 'run_status.json'), recursive=True):
        folder = os.path.basename(os.path.dirname(p))
        if '_run' in folder and ('superseded' in folder or 'not_started' in folder):
            continue
        try:
            v = json.load(open(p)).get('verdict') or ''
        except (OSError, ValueError):
            continue
        if v.startswith('not started') or v.startswith('not run') or 'light cap' in v or \
                v.startswith(('killed by an out-of-memory kill below the cap', 'killed by a signal')):
            continue                                     # not a result (a fault of the machine among them)
        t = base_tool(folder)
        if t not in TOOLS:
            continue
        n[t] = n.get(t, 0) + 1
        f[t] = f.get(t, 0) + (v == 'finished')
    out = {t: dict(runs=n[t], finished=f[t], share=round(f[t] / n[t], 4)) for t in sorted(n)}
    out['_all'] = dict(runs=sum(n.values()), finished=sum(f.values()), share=round(sum(f.values()) / max(1, sum(n.values())), 4))
    out['_note'] = ('finished share of each entrant in the laptop records results/benchmark/stageb/dryrun/ and '
                    'stagec/native/ (superseded, not-started and light-cap runs left out), ' + time.strftime('%Y-%m-%d'))
    with open(os.path.join(HERE, 'finish_share_laptop.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    for t, v in out.items():
        if not t.startswith('_note'):
            print(t, v)
    return 0


def strict_checks(root, runs, out_rows):
    problems = []
    not_run = [(r['run_id'], o['why']) for r, o in zip(runs, out_rows)
               if o['kind'] == 'not run, cause recorded' and not any(x in (o['why'] or '') for x in PLANNED_ELSEWHERE)]
    if not_run:
        causes = {}
        for _, w in not_run:
            causes[cause(w)] = causes.get(cause(w), 0) + 1
        problems.append(f'{len(not_run)} planned run(s) did not run on the box (a whole step failed): '
                        + '; '.join(f'{n} x {c}' for c, n in sorted(causes.items(), key=lambda x: -x[1])[:4])
                        + f' (e.g. {[x[0] for x in not_run[:5]]})')
    unres = [(r['run_id'], o['why']) for r, o in zip(runs, out_rows) if o['kind'] == 'recorded, not a result']
    if unres:
        problems.append(f'{len(unres)} run(s) recorded without a result (not started, light cap, given up, stopped by '
                        f'the guard): e.g. ' + '; '.join(f'{i}: {cause(w)}' for i, w in unres[:4]))
    man = os.path.join(root, 'out', 'RETURN-SHA256.txt')
    listed = set()
    if os.path.exists(man):
        listed = {line[66:].rstrip('\n') for line in open(man) if not line.startswith('#') and len(line) > 66}
    if not listed:
        problems.append('the return manifest is empty or missing')
    ran = [(r, o) for r, o in zip(runs, out_rows) if o.get('ran')]
    missing_rec = [r['run_id'] for r, o in ran if r['record'] != '-' and 'capsule/' + r['record'] not in listed]
    if missing_rec:
        problems.append(f'{len(missing_rec)} run(s) that ran have no record in the manifest (e.g. {missing_rec[:5]})')
    lap = json.load(open(os.path.join(HERE, 'finish_share_laptop.json')))
    per = {}
    for r, o in ran:
        t = base_tool(r['tool'])
        per.setdefault(t, [0, 0])
        per[t][0] += 1
        per[t][1] += o['kind'] == 'finished'
    shares = {}
    for t, (n, f) in per.items():
        shares[t] = round(f / n, 4)
        if n >= MIN_RUNS and t in lap and f / n < lap[t]['share'] - SHARE_MARGIN:
            problems.append(f'{t}: {f} of {n} runs finished ({f / n:.0%}), below the laptop\'s {lap[t]["share"]:.0%} less '
                            f'{SHARE_MARGIN:.0%}')
    tot_n, tot_f = sum(v[0] for v in per.values()), sum(v[1] for v in per.values())
    # read only over MIN_RUNS runs or more, as each entrant's: a share of fewer runs (option B's job) says nothing
    if tot_n >= MIN_RUNS and tot_f / tot_n < lap['_all']['share'] - OVERALL_MARGIN:
        problems.append(f'{tot_f} of {tot_n} runs finished overall, below the laptop\'s {lap["_all"]["share"]:.0%} less '
                        f'{OVERALL_MARGIN:.0%}')
    full = [r['run_id'] for r, o in zip(runs, out_rows) if o.get('disk_full')]
    if full:
        problems.append(f'{len(full)} run(s) ended on a full disk (e.g. {full[:5]})')
    exc = os.path.join(root, 'out', 'RETURN-EXCLUDED.tsv')
    if os.path.exists(exc):
        bad = [row for row in csv.DictReader(open(exc), delimiter='\t') if row.get('kind') not in NEVER_RESULTS]
        if bad:
            problems.append(f'{len(bad)} file(s) left on the box are not of a kind that is never a result: '
                            + '; '.join(f"{b['path']} ({b['kind']})" for b in bad[:5]))
    else:
        problems.append('no list of the files left on the box (out/RETURN-EXCLUDED.tsv)')
    sec = os.path.join(root, 'out', 'RETURN-SECRETS.txt')
    if os.path.exists(sec) and not open(sec).read().startswith('0 '):
        problems.append('files held back for holding a secret: ' + open(sec).read().strip())
    return problems, shares


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root')
    ap.add_argument('--tag', default='matrix')
    ap.add_argument('--json')
    ap.add_argument('--strict', action='store_true')
    ap.add_argument('--laptop-shares', action='store_true')
    ap.add_argument('--tz', default='America/Los_Angeles', help="the box's TZ (box_env.sh), in which the wrapper writes times")
    a = ap.parse_args()
    if a.laptop_shares:
        return laptop_shares()
    os.environ['TZ'] = a.tz
    time.tzset()
    root = os.path.abspath(a.root)
    jdir = os.path.join(root, 'out', 'job', a.tag)
    plan = os.path.join(jdir, 'RUNLIST.tsv')
    if not os.path.exists(plan):
        print(f'INCOMPLETE: no run list at {plan} (the job never started)')
        return 1
    want = open(plan + '.sha256').read().split()[0] if os.path.exists(plan + '.sha256') else None
    if want != sha256(plan):
        print(f'INCOMPLETE: {plan} does not match RUNLIST.tsv.sha256')
        return 1
    with open(plan, newline='') as fh:
        rows = [r for r in csv.reader(fh, delimiter='\t') if r and not r[0].startswith('#')]
    runs = [dict(zip(rows[0], r)) for r in rows[1:]]
    st = os.path.join(jdir, 'STATUS.json')
    job_start = json.load(open(st)).get('started', '') if os.path.exists(st) else ''
    if job_start:            # the wrapper writes local times ("%F %T", the box's TZ); the job's start is UTC
        job_start = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(calendar.timegm(time.strptime(job_start, '%Y-%m-%dT%H:%M:%SZ'))))
    out, counts = [], {}
    for r in runs:
        kind, why, receipt = classify(r, os.path.join(root, 'capsule'), os.path.join(jdir, 'receipts'), job_start)
        counts[kind] = counts.get(kind, 0) + 1
        out.append(dict(run_id=r['run_id'], dataset=r['dataset'], tool=r['tool'], kind=kind, why=why,
                        ran=bool(receipt and receipt.get('started')), disk_full=bool(receipt and receipt.get('disk_full'))))
    missing = [o for o in out if o['kind'] == 'MISSING']
    summary = dict(tag=a.tag, planned=len(runs), counts=counts, complete=not missing, runlist_sha256=want,
                   missing=[m['run_id'] for m in missing][:200])
    problems = []
    if a.strict:
        problems, shares = strict_checks(root, runs, out)
        summary.update(strict_problems=problems, finished_share_by_entrant=shares)
    if a.json:
        with open(a.json, 'w') as fh:
            json.dump(dict(summary=summary, runs=out), fh, indent=1)
    print(json.dumps(summary, indent=1))
    ok = not missing and not problems
    print('COMPLETE' if ok else f'INCOMPLETE: {len(missing)} of {len(runs)} planned runs have no record'
          + (f'; {len(problems)} check(s) before a destroy failed' if problems else ''))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
