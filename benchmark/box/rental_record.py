"""Laptop: fills RENTAL.json and RENTAL.md for one rental from its records (rules, item 16), and keeps its one line in
the ledger of rentals (rules, item 17: notes/benchmark/VASTAI-LEDGER.md). create.sh, up.sh, the watchdog and
finish_and_destroy.sh run it at each change of state; it can be run by hand at any time (it only rewrites).
    python3 -I rental_record.py --record DIR --instance ID --status "destroyed" [--ledger PATH] [--credit-after X]
        [--stopped]      (only when the API has confirmed the stop: the time "stopped" is stamped then, never before)
Reads, in DIR (the rental's record folder, under the repository's results/): RENTAL.json (create.sh's fields: the
approved offer, its own price and the approved caps, the instance, the label, the approval words, the image, the code:
commit and capsule sha256, the credit before), times.json (up.sh's times), machine.json (the last instance record,
named fields only), spend.json, completeness.json, pull.json, ALERTS.log, INCIDENTS.txt, FINISH-FAILED, and from the
copy of the box's outputs (DIR/return/out/, whose files keep the box's times): machine.txt, setup/status.json,
xcheck/R-FIXED.json, xcheck/crosscheck.json, job/matrix/STATUS.json. Nothing secret is read or written: the records
hold no key (create.sh scrubs its copy of the create's answer).
The ledger holds one line per rental (by instance id), rewritten in place as the rental's state changes.
"""
import argparse
import json
import os
import re
import sys
import time

UTC = '%Y-%m-%dT%H:%M:%SZ'


def load(p, default=None):
    try:
        with open(p) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return default


def text(p):
    try:
        return open(p).read().strip()
    except OSError:
        return ''


def mtime_utc(p):
    return time.strftime(UTC, time.gmtime(os.path.getmtime(p))) if os.path.exists(p) else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--record', required=True)
    ap.add_argument('--instance', required=True)
    ap.add_argument('--status', required=True)
    ap.add_argument('--ledger')
    ap.add_argument('--credit-after', type=float)
    ap.add_argument('--stopped', action='store_true', help='the API has confirmed the stop')
    a = ap.parse_args()
    d = a.record
    here = os.path.dirname(os.path.abspath(__file__))
    r = load(os.path.join(d, 'RENTAL.json')) or load(os.path.join(here, 'RENTAL.json'), {})
    r.pop('_template', None)
    m = load(os.path.join(d, 'machine.json'), {}) or {}
    sp = load(os.path.join(d, 'spend.json'), {}) or {}
    co = (load(os.path.join(d, 'completeness.json'), {}) or {}).get('summary', {})
    ret = os.path.join(d, 'return', 'out')
    rf = load(os.path.join(ret, 'xcheck', 'R-FIXED.json'), {}) or {}
    xc = load(os.path.join(ret, 'xcheck', 'crosscheck.json'), {}) or {}
    st = load(os.path.join(ret, 'job', 'matrix', 'STATUS.json'), {}) or {}
    mt = text(os.path.join(ret, 'machine.txt'))
    pulls = [json.loads(x) for x in text(os.path.join(d, 'pull.json')).splitlines() if x.startswith('{')]
    r.update(status=a.status, instance_id=str(a.instance))
    t = r.setdefault('times_utc', {})
    t['created'] = t.get('created') or text(os.path.join(d, 'created_utc.txt')) or None
    for k, v in (load(os.path.join(d, 'times.json'), {}) or {}).items():      # up.sh: running, ssh_ok, capsule, guard
        t.setdefault(k, v)
    t['setup_done'] = t.get('setup_done') or mtime_utc(os.path.join(ret, 'setup', 'status.json'))
    if rf.get('measured_utc'):
        t['r_measured'] = rf['measured_utc']
    if st.get('started'):
        t['job_start'] = st['started']
    if st.get('all_done'):
        t['finished'] = st.get('updated')
    ok_pulls = [p for p in pulls if p.get('files') and p.get('matched') == p.get('files') and not p.get('secrets')]
    if ok_pulls:
        t['last_verified_pull'] = ok_pulls[-1].get('time')
    now = time.strftime(UTC, time.gmtime())
    if a.status == 'destroyed':
        t['destroyed'] = now
    if a.stopped:                                  # only a stop the API has confirmed
        t.setdefault('stopped', now)
    if a.credit_after is not None:
        r.setdefault('credit_usd', {})['after'] = a.credit_after
        r['credit_usd']['after_utc'] = now
    if m:
        r['cpu'] = dict(r.get('cpu') or {}, model=m.get('cpu_name'), cores_effective=m.get('cpu_cores_effective'))
        r['gpu'] = dict(r.get('gpu') or {}, model=m.get('gpu_name'), count=m.get('num_gpus'), vram_mb=m.get('gpu_ram'),
                        driver=m.get('driver_version'), cuda=m.get('cuda_max_good'))
        r.update(ram_gb=round((m.get('cpu_ram') or 0) / 1000, 1) or None, disk_gb=m.get('disk_space'),
                 location=m.get('geolocation'), reliability=m.get('reliability2'), inet_down_mbps=m.get('inet_down'),
                 machine_id=m.get('machine_id'), host_id=m.get('host_id'))
        r.setdefault('price_per_hour_usd', {})['dph_total_api'] = m.get('dph_total')
    if sp:
        r.setdefault('billing', {}).update(billed_hours=sp.get('hours'), own_cost_usd=sp.get('own_cost_usd'),
                                           cost_source=sp.get('source'))
    if rf:
        r.setdefault('crosscheck', {}).update(r=rf.get('r'), r_entrants=rf.get('entrants'), time_limit_s=rf.get('time_limit_s'))
    if xc:
        r.setdefault('crosscheck', {}).update(passed=xc.get('passed'), failed=xc.get('failed'),
                                              pba_memory_ratio=xc.get('pba_memory_ratio'))
    if co:
        r['completeness'] = dict(planned=co.get('planned'), counts=co.get('counts'), complete=co.get('complete'),
                                 strict_problems=co.get('strict_problems'))
    if pulls:
        last = pulls[-1]
        r.setdefault('checksums', {}).update(return_files=last.get('files'), return_bytes=last.get('bytes'),
                                             verified=bool(ok_pulls) and ok_pulls[-1] is last, secrets=last.get('secrets'))
    cpu_line = next((x for x in mt.splitlines() if x.startswith('cpu:')), '')
    if cpu_line:
        r.setdefault('cpu', {})['box_reported'] = cpu_line[4:].strip()
    inc = [x for x in (text(os.path.join(d, 'INCIDENTS.txt')) + '\n' + text(os.path.join(d, 'ALERTS.log')) + '\n' +
                       text(os.path.join(d, 'FINISH-FAILED'))).splitlines() if x.strip()]
    r['incidents'] = sorted(set((r.get('incidents') or []) + inc))
    with open(os.path.join(d, 'RENTAL.json'), 'w') as fh:
        json.dump(r, fh, indent=1)
    j = lambda k: json.dumps(r.get(k))
    md = [f"# vast.ai instance {a.instance} ({r.get('label')}): {a.status}", '',
          'Filled by benchmark/box/rental_record.py from the rental\'s records (rules, item 16). Ids, billing and logs '
          'stay local (item 18).', '',
          f"- **Offer and machine:** offer {r.get('offer_id')}, machine {r.get('machine_id')}, host {r.get('host_id')}, "
          f"label {r.get('label')}; {r.get('location')}; reliability {r.get('reliability')}; download {r.get('inet_down_mbps')} Mb/s.",
          f"- **Hardware:** {(r.get('cpu') or {}).get('model')}, {(r.get('cpu') or {}).get('cores_effective')} effective cores, "
          f"{r.get('ram_gb')} GB RAM, {r.get('disk_gb')} GB disk; GPU {(r.get('gpu') or {}).get('model')} x{(r.get('gpu') or {}).get('count')} "
          f"({(r.get('gpu') or {}).get('vram_mb')} MB, driver {(r.get('gpu') or {}).get('driver')}, CUDA {(r.get('gpu') or {}).get('cuda')}).",
          f"- **Image:** `{r.get('image')}`; **code:** {j('code')}.",
          f"- **Approval:** {j('auto_destroy')}.",
          f"- **Price and caps:** {j('price_per_hour_usd')} per hour (the approved offer's own); caps {j('caps')}.",
          f"- **Times (UTC):** {j('times_utc')}.",
          f"- **Cost:** {j('billing')}; credit {j('credit_usd')}.",
          f"- **Cross-check:** {j('crosscheck')}.",
          f"- **Return and completeness:** {j('checksums')}; {j('completeness')}.",
          '- **Incidents:**'] + [f'  - {x}' for x in r['incidents']] + (['  - none'] if not r['incidents'] else [])
    with open(os.path.join(d, 'RENTAL.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    if a.ledger:
        b = r.get('billing') or {}
        cr = r.get('credit_usd') or {}
        line = (f"| {(t.get('created') or now)[:10]} | {a.instance} | {r.get('label')} | {r.get('offer_id')} | "
                f"{(r.get('cpu') or {}).get('model')} | {b.get('billed_hours')} h | ${b.get('own_cost_usd')} | "
                f"${cr.get('before')} -> ${cr.get('after')} | {a.status} | {d} |")
        old = open(a.ledger).read().splitlines() if os.path.exists(a.ledger) else []
        if not old:
            old = ['# vast.ai rentals of the benchmark (rules, item 17): one line per rental, rewritten as it changes', '',
                   '| Created | Instance | Label | Offer | CPU | Hours | Own cost | Credit before -> after | Status | Record |',
                   '|---|---|---|---|---|---|---|---|---|---|']
        pat = re.compile(rf'^\| [^|]* \| {re.escape(str(a.instance))} \|')
        hit = [i for i, x in enumerate(old) if pat.match(x)]
        if hit:
            old[hit[0]] = line
            old = [x for i, x in enumerate(old) if i not in hit[1:]]
        else:
            old.append(line)
        with open(a.ledger, 'w') as fh:
            fh.write('\n'.join(old) + '\n')
    print(f'RENTAL.json and RENTAL.md filled in {d}' + (f'; ledger line in {a.ledger}' if a.ledger else ''))
    return 0


if __name__ == '__main__':
    sys.exit(main())
