#!/usr/bin/env python3
"""Tests only: a stand-in for the vastai CLI that replays a scrubbed instance record (scrub_record.py) and keeps the
instance's state in a folder, so the kit's laptop scripts run end to end with no network and no box.
    VASTAI_BIN=benchmark/box/tests/vastai_replay.py  REPLAY_DIR=<folder with record.json>  <script ...>
Commands: show instance ID --raw | show instances --raw | show user --raw | stop instance ID | destroy instance ID -y |
show invoices-v1 --charges --raw ... | logs ID --tail N | ssh-url ID | search offers QUERY --raw ... |
create instance OFFER ... --label L ... --raw (answers with a synthetic instance key, as the real CLI's answer holds one).
search offers runs the REAL CLI's own code for that command, offline: its argument parser, its query parser
(vastai.api.query.parse_query, with the unit multipliers: cpu_ram and gpu_ram x 1000) and its defaults, in the real
CLI's own interpreter, with the network client replaced by one that captures the request body. The body is written
to REPLAY_DIR/offers-query.json and applied to synthetic offers in the API's units (cpu_ram and gpu_ram in MB), with
dph_total = dph_base + the allocated storage x storage_cost / 720 h. Nothing reads the API key; nothing goes out.
The instance: the record's id until a create, then a new id (REPLAY_NEW_ID, default 31000017) with the create's label.
States, as the API reports them: running (all three running); stopped (intended and current "stopped", the container
exited); exited (the container exited while its intended state is still running: needs a stop).
As the real CLI 1.11.0 does: an HTTP error prints a JSON error to stderr, nothing to stdout, and exits 0; a stop or a
destroy that the API refuses prints its message and exits 0; `show instance ID --raw` for an instance that no longer
exists (or never did) prints {"instances": null} and exits 0.
Knobs: REPLAY_ELAPSED_H (the record's start moved to now - this many hours; default 1); REPLAY_CREDIT (default 20);
REPLAY_FAIL="instance:2,destroy:1" (the first n calls of a kind meet an HTTP error); REPLAY_STOP_REFUSE=n and
REPLAY_DESTROY_REFUSE=n (the first n requests answered success:false); REPLAY_STOP_LAG=n (after a stop, n readings still
show the instance running); REPLAY_EXITED=1 (the container has exited by itself); REPLAY_LABEL (the record's label
before any create);
REPLAY_CREATE_MODE=garbage|timeout|fail (the instance is created but the answer is unreadable or late; or nothing is
created). Every call is appended to REPLAY_DIR/calls.log (the command words), so a test can assert what happened.
The charge lines are synthetic (no real invoice was saved on this machine); their shape follows the CLI's code.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()


def real_cli_python():
    cli = os.environ.get('VASTAI_REAL_CLI', str(Path.home() / '.local/bin/vastai'))
    first = Path(cli).read_text().splitlines()[0]
    return first[2:].strip() if first.startswith('#!') else sys.executable


def parse_offers_with_real_cli(argv):
    """Inside the real CLI's interpreter: its parser and its `search offers` code; the request body is printed."""
    import vastai.cli.main as M
    import vastai.cli.commands.offers as O
    P = M.parser
    P.add_argument('--url', default='https://replay.invalid')
    P.add_argument('--retry', type=int, default=0)
    P.add_argument('--explain', action='store_true')
    P.add_argument('--raw', action='store_true')
    P.add_argument('--full', action='store_true')
    P.add_argument('--curl', action='store_true')
    P.add_argument('--api-key', default='replay-no-key')
    P.add_argument('--no-color', action='store_true')
    args = P.parse_args(argv)
    seen = {}

    class Resp:
        headers = {'Content-Type': 'application/json'}

        def raise_for_status(self):
            pass

        def json(self):
            return {'offers': []}

    class Client:
        def post(self, path, json_data=None, **kw):
            seen.update(path=path, body=json_data)
            return Resp()

        put = post

    O.get_client = lambda a: Client()
    args.func(args)
    print(json.dumps(seen.get('body')))


if len(sys.argv) > 1 and sys.argv[1] == '__parse_offers__':
    parse_offers_with_real_cli(sys.argv[2:])
    sys.exit(0)

D = Path(os.environ['REPLAY_DIR'])
args = [a for a in sys.argv[1:]]
with open(D / 'calls.log', 'a') as fh:
    fh.write(' '.join(args) + '\n')
state_p = D / 'state.json'
rec = json.loads((D / 'record.json').read_text())
state = json.loads(state_p.read_text()) if state_p.exists() else \
    {'status': 'exited' if os.environ.get('REPLAY_EXITED') == '1' else 'running', 'counts': {}, 'id': str(rec.get('id'))}


def save():
    state_p.write_text(json.dumps(state))


def count(kind):
    n = state['counts'].get(kind, 0)
    state['counts'][kind] = n + 1
    save()
    return n


def fail_now(kind):
    spec = dict(x.split(':') for x in os.environ.get('REPLAY_FAIL', '').split(',') if ':' in x)
    return count(kind) < int(spec.get(kind, 0))


def live():
    r = dict(rec)
    el = float(os.environ.get('REPLAY_ELAPSED_H', '1')) * 3600
    r['id'] = int(state['id'])
    r['start_date'] = time.time() - el
    r['duration'] = el
    st = state['status']
    if st == 'stopped' and state.get('lag', 0) > 0:
        state['lag'] -= 1
        save()
        st = 'running'
        r['intended_status'] = 'stopped'
        r['actual_status'] = r['cur_state'] = 'running'
    elif st == 'stopped':
        r['actual_status'], r['cur_state'], r['intended_status'] = 'exited', 'stopped', 'stopped'
    elif st == 'exited':
        r['actual_status'], r['cur_state'], r['intended_status'] = 'exited', 'running', 'running'
    else:
        r['actual_status'] = r['cur_state'] = r['intended_status'] = 'running'
    if state.get('label') or os.environ.get('REPLAY_LABEL'):
        r['label'] = state.get('label') or os.environ['REPLAY_LABEL']
    return r


def out(x):
    print(json.dumps(x))
    sys.exit(0)


def garbage(rc=0):
    """An HTTP error, as the real CLI reports it: a JSON error on stderr, nothing on stdout, exit 0."""
    print(json.dumps({'error': True, 'status_code': 502, 'msg': 'Bad Gateway'}), file=sys.stderr)
    sys.exit(rc)


def offers(body):
    base = dict(cpu_name='AMD EPYC (synthetic)', cpu_arch='amd64', cpu_cores_effective=64.0, cpu_ram=257800,
                disk_space=300.0, gpu_name='RTX (synthetic)', num_gpus=1, gpu_ram=16303, geolocation='Region, XX',
                reliability=0.995, reliability2=0.995, inet_down=2000.0, inet_up=1000.0, inet_down_cost=0.002,
                inet_up_cost=0.004, storage_cost=0.15, verified=True, verification='verified', rentable=True,
                rented=False, external=False, datacenter=True, hosting_type=1, cuda_max_good=13.0,
                driver_version='580.00', machine_id=40001)
    rows = [dict(base, id=70000001, dph_base=0.85),                                    # 252 GB, a 16 GB GPU
            dict(base, id=70000002, dph_base=1.40, cpu_ram=515735, cpu_cores_effective=128.0, gpu_ram=24564),
            dict(base, id=70000003, dph_base=1.05),
            dict(base, id=70000004, dph_base=0.40, cpu_ram=128900),                    # too little RAM
            dict(base, id=70000005, dph_base=0.30, cpu_arch='arm64'),                  # arm64
            dict(base, id=70000006, dph_base=0.35, datacenter=False),                  # not a datacenter
            dict(base, id=70000007, dph_base=0.36, reliability=0.95, reliability2=0.95),
            dict(base, id=70000008, dph_base=0.37, gpu_ram=12288),                     # a 12 GB GPU
            dict(base, id=70000009, dph_base=0.38, num_gpus=0, gpu_ram=0, gpu_name=None),  # no GPU
            dict(base, id=70000010, dph_base=0.39, verified=False, verification='unverified')]
    storage = float(body.get('allocated_storage') or 0)
    for r in rows:
        r['dph_total'] = round(r['dph_base'] + storage * r['storage_cost'] / 720, 4)

    def num(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    def holds(v, op, want):
        if op in ('in', 'notin'):
            inside = str(v) in [str(w) for w in want]
            return inside if op == 'in' else not inside
        if isinstance(want, bool) or want is None:
            return (v == want) if op == 'eq' else (v != want)
        a, b = num(v), num(want)
        if a is None or b is None:
            return (str(v) == str(want)) if op == 'eq' else (str(v) != str(want)) if op == 'neq' else False
        return dict(eq=a == b, neq=a != b, gt=a > b, gte=a >= b, lt=a < b, lte=a <= b)[op]

    skip = ('order', 'type', 'limit', 'allocated_storage', 'disable_bundling')
    keep = [r for r in rows if all(holds(r.get(f), op, w) for f, c in body.items() if f not in skip and isinstance(c, dict)
                                   for op, w in c.items())]
    return sorted(keep, key=lambda r: r['dph_total'])


iid = state['id']
if args[:2] == ['show', 'instance']:
    if fail_now('instance'):
        garbage()
    if state['status'] == 'destroyed' or str(args[2]) != iid:
        out({'instances': None})                           # the real CLI, for an instance that no longer exists
    out(live())
if args[:2] == ['show', 'instances']:
    if fail_now('instances'):
        garbage()
    other = dict(id=99999999, actual_status='running', label='another-session')
    out(([live()] if state['status'] != 'destroyed' else []) + [other])
if args[:2] == ['show', 'user']:
    if fail_now('user'):
        garbage()
    out({'credit': float(os.environ.get('REPLAY_CREDIT', '20')), 'email': 'scrubbed@example.invalid'})
if args[:2] == ['stop', 'instance']:
    if fail_now('stop'):
        garbage()
    if count('stop_refuse') < int(os.environ.get('REPLAY_STOP_REFUSE', '0')):
        print('Instance is in a state that cannot be stopped right now'); sys.exit(0)   # success:false, exit 0
    if state['status'] != 'stopped':            # the lag starts at the transition; a repeated request does not reset it
        state.update(status='stopped', lag=int(os.environ.get('REPLAY_STOP_LAG', '0')))
    save()
    print(f'stopping instance {args[2]}.'); sys.exit(0)
if args[:2] == ['destroy', 'instance']:
    if fail_now('destroy'):
        garbage()
    if count('destroy_refuse') < int(os.environ.get('REPLAY_DESTROY_REFUSE', '0')):
        print('Instance cannot be destroyed right now'); sys.exit(0)          # success:false, exit 0
    state['status'] = 'destroyed'; save(); print(f'destroying instance {args[2]}.'); sys.exit(0)
if args[:2] == ['show', 'invoices-v1']:
    if fail_now('charges'):
        garbage()
    el = float(os.environ.get('REPLAY_ELAPSED_H', '1'))
    out({'results': [{'type': 'instance', 'source': f'instance-{iid}', 'amount': round(el * float(rec.get('dph_total', 1)), 4),
                      'start': time.time() - el * 3600, 'end': time.time(), 'description': 'synthetic charge line', 'items': [],
                      'metadata': {}},
                     {'type': 'instance', 'source': 'instance-99999999', 'amount': 3.0, 'start': 0, 'end': 0,
                      'description': 'another session', 'items': [], 'metadata': {}}],
         'count': 2, 'total': 2, 'next_token': None})
if args[:1] == ['logs']:
    if fail_now('logs'):
        garbage()
    print(os.environ.get('REPLAY_LOGS', 'Starting container\nsshd: Server listening on 0.0.0.0 port 22.'))
    sys.exit(0)
if args[:2] == ['search', 'offers']:
    if fail_now('offers'):
        garbage()
    p = subprocess.run([real_cli_python(), str(HERE), '__parse_offers__'] + args, capture_output=True, text=True,
                       timeout=120, env=dict(os.environ, VASTAI_NO_UPDATE_CHECK='1'))
    try:
        body = json.loads(p.stdout.strip().splitlines()[-1])
    except (IndexError, ValueError):
        body = None
    if not isinstance(body, dict):           # the real CLI refused the query (its parser raised): no request was made
        print(p.stdout.strip()[-300:] or p.stderr.strip()[-300:]); sys.exit(1)
    (D / 'offers-query.json').write_text(json.dumps(body, indent=1))
    out(offers(body))
if args[:2] == ['create', 'instance']:
    if fail_now('create'):
        garbage()
    mode = os.environ.get('REPLAY_CREATE_MODE', '')
    if mode == 'fail':
        garbage()
    lab = args[args.index('--label') + 1] if '--label' in args else ''
    state.update(status='running', label=lab, id=os.environ.get('REPLAY_NEW_ID', '31000017'), counts={}); save()
    if mode == 'garbage':
        garbage(0)
    if mode == 'timeout':
        time.sleep(float(os.environ.get('REPLAY_CREATE_SLEEP', '5')))
    out({'success': True, 'new_contract': int(state['id']), 'instance_api_key': 'SYNTHETICKEY' + 'x' * 52})
if args[:1] == ['ssh-url']:
    print('ssh://root@192.0.2.10:40022'); sys.exit(0)
print(f'vastai_replay: unsupported command {args}', file=sys.stderr)
sys.exit(2)
