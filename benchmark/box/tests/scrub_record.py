"""Tests only: a scrubbed copy of a real `vastai show instance --raw` record saved from an earlier rental, for replaying
the kit's vast.ai calls. The record is read in place; the copy goes to a temporary folder outside the repository.
    python3 -I scrub_record.py REAL_RECORD.json OUT_DIR
Kept: every field name, nesting, type and unit (inet_*_billed in kilobytes, *_cost in $ per GB), statuses and hardware.
Replaced: identifiers (instance, machine, host, bundle, template, image, label, addresses, ports, location) with fixed
placeholders; every price, charge, credit and billed volume, and the rental's times (start, end, duration, run times),
with synthetic values. Fails if anything that looks
like a key, token or long secret remains. Prints field names only, never values.
"""
import json, math, re, sys
from pathlib import Path

IDS = {'id': 10000001, 'machine_id': 20001, 'host_id': 30001, 'bundle_id': None, 'template_id': None,
       'template_hash_id': None, 'template_name': None, 'label': 'scrubbed-test', 'ssh_host': 'ssh0.example.invalid',
       'ssh_port': 10022, 'public_ipaddr': '192.0.2.10', 'local_ipaddrs': '10.0.0.2', 'image_uuid': 'ubuntu:scrubbed',
       'ssh_idx': '0', 'machine_dir_ssh_port': 10023, 'webpage': None, 'logo': '', 'geolocation': 'Region, XX'}
TIMES = {'start_date': 1.7e9, 'end_date': 1.7e9 + 7200, 'duration': 7200.0, 'client_run_time': 2.0,
         'host_run_time': 2.0, 'uptime_mins': 120.0}
BILLING = {'dph_total': 1.0, 'dph_base': 0.95, 'storage_cost': 0.1, 'storage_total_cost': 0.0, 'inet_down_cost': 0.002,
           'inet_up_cost': 0.002, 'internet_down_cost_per_tb': 2.0, 'internet_up_cost_per_tb': 2.0, 'credit_balance': None,
           'credit_discount': None, 'credit_discount_max': 0.0, 'min_bid': 0.5, 'vram_costperhour': 0.0,
           'dlperf_per_dphtotal': 0.0, 'flops_per_dphtotal': 0.0, 'inet_down_billed': 1.2e6, 'inet_up_billed': 0.3e6}
PRICE_DICTS = ('instance', 'search')


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    if str(out.resolve()).startswith(str(Path(__file__).resolve().parents[3])):
        sys.exit('scrub_record: the scrubbed copy must go outside the repository')
    d = json.loads(src.read_text())
    replaced = []
    for k, v in IDS.items():
        if k in d:
            d[k] = v; replaced.append(k)
    for k, v in BILLING.items():
        if k in d:
            d[k] = v; replaced.append(k)
    for k, v in TIMES.items():
        if k in d:
            d[k] = v; replaced.append(k)
    for k in PRICE_DICTS:
        if isinstance(d.get(k), dict):
            d[k] = {kk: (1.0 if isinstance(vv, (int, float)) else vv) for kk, vv in d[k].items()}; replaced.append(k)
    if isinstance(d.get('ports'), dict):
        d['ports'] = {p: [{'HostIp': '0.0.0.0', 'HostPort': '40022'} for _ in v] for p, v in d['ports'].items()}
        replaced.append('ports')
    text = json.dumps(d)
    bad = [k for k in d if re.search(r'key|token|secret|pass', k, re.I) and d[k]]
    long = re.findall(r'"([A-Za-z0-9_\-+/=]{32,})"', text)
    if bad or long:
        sys.exit(f'scrub_record: key-like content remains: fields {bad}, {len(long)} long strings')
    out.mkdir(parents=True, exist_ok=True)
    (out / 'record.json').write_text(json.dumps(d, indent=1))
    print(f'scrubbed record: {len(d)} fields kept with their types; replaced: {", ".join(sorted(replaced))}')


if __name__ == '__main__':
    main()
