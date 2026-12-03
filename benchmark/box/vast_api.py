"""Laptop only: the vast.ai calls the kit makes, through the CLI (~/.local/bin/vastai, or $VASTAI_BIN, which the
dry runs point at tests/vastai_replay.py). The CLI's own output is never printed or logged: each call keeps only the
fields named below, and any string that looks like a key or token is masked. The API key stays in the CLI's own
config file; nothing here reads it.

    python3 -I vast_api.py instance ID          the whitelisted fields of `vastai show instance ID --raw`, as JSON
    python3 -I vast_api.py instances            [{id, actual_status, label}] of `vastai show instances --raw`
    python3 -I vast_api.py credit               the account credit (a number), or "unknown"
    python3 -I vast_api.py stop ID              `vastai stop instance ID`: exit 0 only if the CLI says "stopping instance"
                                                (the CLI exits 0 even when the API answers success: false)
    python3 -I vast_api.py stopped ID           {"stopped": bool, "needs_stop": bool, the three states}: exit 0 if stopped
    python3 -I vast_api.py stop-verified ID TIMEOUT_S
                                                asks for the stop until the API reports the instance stopped (polling
                                                every VAST_POLL_S, default 20 s; asked again every 2 minutes); exit 0
                                                when stopped, 1 if not within TIMEOUT_S
    python3 -I vast_api.py find-label LABEL     {id, actual_status, label} of the instance with this label, or "unknown"
    python3 -I vast_api.py gone ID              "gone" (exit 0) when `show instances` no longer lists ID, "listed" (1),
                                                "unknown" (3): the only confirmation of a destroy
    python3 -I vast_api.py destroy ID           `vastai destroy instance ID -y`; prints the exit status only
    python3 -I vast_api.py charges ID SINCE     this instance's charge lines since SINCE (epoch) from
                                                `vastai show invoices-v1 --charges --raw`: {"rows": n, "usd": x}
    python3 -I vast_api.py logs-flags ID        `vastai logs ID --tail 40` reduced to booleans for known failures
    python3 -I vast_api.py ssh ID               {"direct": [host, port] or null, "gateway": [host, port] or null}
    python3 -I vast_api.py offers QUERY STORAGE_GB
                                                the named fields of `vastai search offers QUERY --raw -o dph_total
                                                --storage STORAGE_GB` (dph_total then includes that much disk). QUERY is
                                                in the CLI's units: cpu_ram and gpu_ram in GB (its parser multiplies them
                                                by 1000 into the API's MB), disk_space in GB, inet_down in Mb/s
    python3 -I vast_api.py create OFFER IMAGE DISK_GB LABEL ONSTART SCRUBBED_COPY
                                                `vastai create instance ... --raw`: prints the new instance id only; the
                                                CLI's answer (which holds the instance's key) is never printed, and its
                                                copy is written with every key-like field removed (mode 600)
A failed call or unparsable output prints "unknown" (exit 3): callers count it as unknown, never as over a cap.
Stopped means the API's intended and current states are both "stopped" (or intended "stopped" and the container
exited). A container that exited while its intended state is "running" is not stopped: it needs a stop and an alert.
The real CLI (1.11.0) exits 0 even when the API refuses a stop or a destroy, or answers an HTTP error: a stop counts
only when the record says stopped, and a destroy only when `show instances` no longer lists the instance. For an
instance that no longer exists, `show instance ID --raw` prints {"instances": null} and exits 0: that is "gone"
({"gone": true}), not a record without states. VAST_CALL_TIMEOUT_S (default 90) bounds each call.
"""
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

VAST = os.environ.get('VASTAI_BIN', str(Path.home() / '.local/bin/vastai'))
KEEP = ('id', 'label', 'actual_status', 'cur_state', 'intended_status', 'next_state', 'status_msg', 'start_date',
        'duration', 'end_date', 'dph_total', 'dph_base', 'inet_down_billed', 'inet_up_billed', 'inet_down_cost',
        'inet_up_cost', 'storage_cost', 'ssh_host', 'ssh_port', 'public_ipaddr', 'cpu_name', 'cpu_cores',
        'cpu_cores_effective', 'cpu_ram', 'disk_space', 'geolocation', 'reliability2', 'inet_down', 'inet_up',
        'machine_id', 'host_id', 'image_uuid', 'driver_version', 'cuda_max_good', 'gpu_name', 'num_gpus', 'gpu_ram',
        'os_version', 'verification', 'has_avx')
SECRETISH = re.compile(r'[A-Za-z0-9_\-+/=]{32,}')
PATTERNS = {'bad_ownership_or_modes': 'bad ownership or modes', 'daemon_error': 'Error response from daemon',
            'manifest_unknown': 'manifest unknown', 'no_space': 'no space left on device'}


def mask(v):
    return SECRETISH.sub('<masked>', v) if isinstance(v, str) else v


def label(v):
    """A label of the form create.sh gives (scrl2-matrix-<UTC>-<hex>, 34 characters) is kept as it is: the lookup by
    label and the identity check need it whole. Any other label is masked like every other string."""
    return v if isinstance(v, str) and re.fullmatch(r'scrl2-matrix-[A-Za-z0-9-]{1,40}', v) else mask(v)


def call(args, timeout=None, parse=True):
    """(exit status, parsed JSON or None). Output is never printed."""
    timeout = timeout or float(os.environ.get('VAST_CALL_TIMEOUT_S', '90'))
    try:
        p = subprocess.run([VAST, *args], capture_output=True, text=True, timeout=timeout)
    except (subprocess.TimeoutExpired, OSError):
        return None, None
    if not parse:
        return p.returncode, p.stdout
    try:
        return p.returncode, json.loads(p.stdout) if p.returncode == 0 else None
    except json.JSONDecodeError:
        return p.returncode, None


def instance(iid):
    rc, d = call(['show', 'instance', str(iid), '--raw'])
    if isinstance(d, list):
        d = next((x for x in d if str(x.get('id')) == str(iid)), None)
    if isinstance(d, dict) and 'instances' in d:           # the CLI's answer for an instance that no longer exists
        if d['instances'] is None:
            return dict(gone=True, id=iid)
        d = d['instances'] if isinstance(d['instances'], dict) else None
    if not isinstance(d, dict):
        return None
    out = {k: (label(d.get(k)) if k == 'label' else mask(d.get(k))) for k in KEEP if k in d}
    if isinstance(out.get('status_msg'), str):
        out['status_msg'] = out['status_msg'][:200]
    ports = (d.get('ports') or {}).get('22/tcp') or []
    out['direct_ssh_port'] = next((p.get('HostPort') for p in ports if isinstance(p, dict)), None)
    return out


def instances():
    rc, d = call(['show', 'instances', '--raw'])
    if not isinstance(d, list):
        return None
    return [dict(id=x.get('id'), actual_status=x.get('actual_status'), label=label(x.get('label'))) for x in d]


def credit():
    rc, d = call(['show', 'user', '--raw'])
    try:
        return float(d.get('credit')) if isinstance(d, dict) else None
    except (TypeError, ValueError):
        return None


def stop(iid):
    """0 only if the CLI reports the request accepted: it prints "stopping instance N." on success:true, else the API's
    message, and exits 0 either way."""
    rc, text = call(['stop', 'instance', str(iid)], parse=False)
    return 0 if rc == 0 and 'stopping instance' in (text or '') else 1


def is_gone(rec):
    return isinstance(rec, dict) and rec.get('gone') is True


def is_stopped(rec):
    if not isinstance(rec, dict) or is_gone(rec) or rec.get('intended_status') != 'stopped':
        return False
    return rec.get('cur_state') == 'stopped' or rec.get('actual_status') in ('exited', 'stopped', 'offline')


def needs_stop(rec):
    """A container that exited (or went offline) while the API still means it to run: it may bill; stop it, alert."""
    return isinstance(rec, dict) and not is_gone(rec) and rec.get('actual_status') in ('exited', 'offline') and \
        rec.get('intended_status') != 'stopped'


def state(iid):
    rec = instance(iid)
    if rec is None:
        return None
    return dict(gone=is_gone(rec), stopped=is_stopped(rec), needs_stop=needs_stop(rec),
                actual_status=rec.get('actual_status'), cur_state=rec.get('cur_state'),
                intended_status=rec.get('intended_status'), label=rec.get('label'), id=rec.get('id'))


def stop_verified(iid, timeout_s):
    """Asks for the stop, then polls the record until the API reports the instance stopped; asks again every 2 minutes.
    True when stopped; False if not within timeout_s (the caller alerts; the watchdog keeps trying)."""
    poll = float(os.environ.get('VAST_POLL_S', '20'))
    t0, last_ask = time.time(), None
    while True:
        st = state(iid)
        if st and (st['stopped'] or st['gone']):            # gone: nothing left to stop (it no longer bills)
            return True
        if last_ask is None or time.time() - last_ask >= 120 or poll == 0:
            stop(iid)
            last_ask = time.time()
        if time.time() - t0 >= float(timeout_s):
            st = state(iid)
            return bool(st and (st['stopped'] or st['gone']))
        time.sleep(poll)


def find_label(label):
    lst = instances()
    if lst is None:
        return None
    return next((x for x in lst if x.get('label') == label), False)


def destroy(iid):
    """The request only: 0 if the CLI says "destroying instance N."; the real CLI exits 0 on any refusal or HTTP error,
    so callers confirm the destroy by `show instances` alone (gone_from_list)."""
    rc, text = call(['destroy', 'instance', str(iid), '-y'], parse=False)
    return 0 if rc == 0 and 'destroying instance' in (text or '') else 1


def gone_from_list(iid):
    """True when `show instances` answers and no longer lists the instance; None when the list is unknown."""
    lst = instances()
    if lst is None:
        return None
    return all(str(x.get('id')) != str(iid) for x in lst)


def charges(iid, since):
    """Sum of the charge lines whose source names this instance, from the v1 charges endpoint (paginated)."""
    start = time.strftime('%Y-%m-%d', time.gmtime(float(since) - 86400))
    token, rows, usd, pages = None, 0, 0.0, 0
    while pages < 30:
        args = ['show', 'invoices-v1', '--charges', '--raw', '-s', start, '-e', time.strftime('%Y-%m-%d', time.gmtime(time.time() + 86400)),
                '-l', '100'] + (['--next-token', token] if token else [])
        rc, d = call(args, timeout=120)
        if not isinstance(d, dict):
            return None
        for r in d.get('results', []):
            src = str(r.get('source') or '')
            if src.split('-')[-1] == str(iid) or str((r.get('metadata') or {}).get('instance_id')) == str(iid):
                try:
                    usd += float(r.get('amount') or 0)
                    rows += 1
                except (TypeError, ValueError):
                    return None
        token, pages = d.get('next_token'), pages + 1
        if not token:
            break
    return dict(rows=rows, usd=round(usd, 4))


OFFER_KEEP = ('id', 'machine_id', 'cpu_name', 'cpu_cores', 'cpu_cores_effective', 'cpu_ram', 'disk_space', 'gpu_name',
              'num_gpus', 'gpu_ram', 'geolocation', 'reliability2', 'reliability', 'inet_down', 'inet_up', 'dph_total',
              'inet_down_cost', 'inet_up_cost', 'verification', 'hosting_type', 'datacenter', 'cuda_max_good',
              'driver_version', 'direct_port_count', 'static_ip', 'disk_bw', 'has_avx')


def offers(query, storage_gb):
    rc, d = call(['search', 'offers', query, '--raw', '-o', 'dph_total', '--storage', str(storage_gb)], timeout=180)
    if not isinstance(d, list):
        return None
    return [{k: mask(x.get(k)) for k in OFFER_KEEP if k in x} for x in d]


def scrub(x):
    if isinstance(x, dict):
        return {k: scrub(v) for k, v in x.items() if not re.search(r'key|token|secret|pass', k, re.I)}
    if isinstance(x, list):
        return [scrub(v) for v in x]
    return mask(x)


def create(offer, image, disk, label, onstart, copy_path):
    rc, d = call(['create', 'instance', str(offer), '--image', image, '--disk', str(disk), '--ssh', '--direct',
                  '--label', label, '--onstart-cmd', onstart, '--cancel-unavail', '--raw'],
                 timeout=float(os.environ.get('VAST_CREATE_TIMEOUT_S', '300')))
    if not isinstance(d, dict) or not d.get('new_contract'):
        return None
    old = os.umask(0o077)
    try:
        with open(copy_path, 'w') as fh:
            json.dump(scrub(d), fh, indent=1)
    finally:
        os.umask(old)
    return int(d['new_contract'])


def logs_flags(iid):
    rc, text = call(['logs', str(iid), '--tail', '40'], parse=False)
    if text is None:
        return None
    return {k: (p in text) for k, p in PATTERNS.items()}


def ssh(iid):
    rc, text = call(['ssh-url', str(iid)], parse=False)
    m = re.search(r'ssh://[^@\s]+@([^:\s]+):(\d+)', text or '')
    d = instance(iid) or {}
    gw = [d['ssh_host'], d['ssh_port']] if d.get('ssh_host') and d.get('ssh_port') else None
    return dict(direct=[m.group(1), int(m.group(2))] if m else None, gateway=gw)


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    cmd, rest = sys.argv[1], sys.argv[2:]
    fn = {'instance': lambda: instance(rest[0]), 'instances': instances, 'credit': credit,
          'stop': lambda: stop(rest[0]), 'destroy': lambda: destroy(rest[0]), 'charges': lambda: charges(*rest[:2]),
          'logs-flags': lambda: logs_flags(rest[0]), 'ssh': lambda: ssh(rest[0]), 'offers': lambda: offers(*rest[:2]),
          'create': lambda: create(*rest[:6]), 'stopped': lambda: state(rest[0]),
          'stop-verified': lambda: stop_verified(rest[0], rest[1]), 'find-label': lambda: find_label(rest[0]),
          'gone': lambda: gone_from_list(rest[0])}.get(cmd)
    if fn is None:
        print(__doc__)
        return 2
    r = fn()
    if r is None:
        print('unknown')
        return 3
    if cmd == 'create':
        print(r)
        return 0
    if cmd == 'stop-verified':
        print('stopped' if r else 'NOT CONFIRMED STOPPED')
        return 0 if r else 1
    if cmd == 'find-label':
        print(json.dumps(r) if r else 'none')
        return 0 if r else 1
    if cmd == 'stopped':
        print(json.dumps(r))
        return 0 if r['stopped'] else 1
    if cmd == 'gone':
        print('gone' if r else 'listed')
        return 0 if r else 1
    print(json.dumps(r) if not isinstance(r, int) else f'exit {r}')
    return 0 if not isinstance(r, int) else (0 if r == 0 else 1)


if __name__ == '__main__':
    sys.exit(main())
