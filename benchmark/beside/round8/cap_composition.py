"""Round 8, the 12,000-cell cap: snapshot make-up before and after, and the paired changes of the time-series methods in
larger snapshots (post hoc, records only; plan in results/benchmark/beside/round8/cap_composition/PLAN.md, written
before this code). No run, no truth rebuilt, no reserved clone read.

  python3 benchmark/beside/round8/cap_composition.py
Writes results/benchmark/beside/round8/cap_composition/{analysis.json,REPORT.md}.
"""
import json
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
RB = os.path.join(ROOT, 'results', 'benchmark')
OUT = os.path.join(RB, 'beside', 'round8', 'cap_composition')
COHORTS = {'C2': 'cytokine', 'C3': 'LSK', 'C4': 'iEP', 'C5': 'CREST', 'C8': 'cord blood'}
TIME_SERIES = ('moscot', 'wot', 'prescient')
SNAPSHOT = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot', 'stemnet', 'slingshot', 'scrl')
LARGER = {  # (manifest folder, paired-change record, kind)
    'C2_49116': ('confirm/inputs/C2_49116', ('beside/sizes/C2.json', None), '49,116 of 65,075'),
    'C2_65075': ('beside/truesize/inputs/C2_65075', ('beside/truesize/scores/C2.json', None), 'full'),
    'C3_49116': ('confirm/inputs/C3_49116', ('beside/sizes/C3.json', None), '49,116 of 61,695'),
    'C4_49116': ('beside/round7/fills/memory_200g/inputs/C4_49116',
                 ('beside/round7/fills/memory_200g/analysis.json', 'C4_49116_'), '49,116 of 226,614 (post hoc)'),
    'C5_47893': ('confirm/inputs/C5_49116', ('beside/sizes/C5.json', None), 'full'),
    'C8_24885': ('beside/truesize/inputs/C8_24885', ('beside/truesize/scores/C8.json', None), 'full'),
}


def load(rel):
    with open(os.path.join(RB, rel)) as fh:
        return json.load(fh)


def makeup(man, full_days):
    days = man['cells_by_day']
    n = sum(days.values())
    early = [str(float(d)) for d in man['early_days']]
    e_snap = sum(days.get(d, 0) for d in early) / n
    nf = sum(full_days.values())
    e_full = sum(full_days.get(d, 0) for d in early) / nf
    ends = {k: v for k, v in man['end_counts_as_drawn'].items() if k in man['ends']}
    tot = sum(ends.values())
    return dict(cells=n, cells_by_day=days, early_days=man['early_days'], early_share_snapshot=e_snap,
                early_share_full=e_full, early_share_factor=e_snap / e_full,
                scored_share_of_time_point=man.get('scored_share_of_time_point'),
                end_shares={k: v / tot for k, v in ends.items()})


def change_rows(rel, prefix):
    d = load(rel)
    out = {}
    if prefix is None:
        for tl, r in d['entrants'].items():
            lm = r.get('larger_minus_L')
            out[tl] = None if not lm else dict(difference=lm['difference'], ci95=lm.get('ci95'),
                                                above_zero=lm['above_zero'], below_zero=lm['below_zero'],
                                                machine=r.get('machine_larger'))
    else:
        for key, r in d['runs'].items():
            if not key.startswith(prefix):
                continue
            lm = r.get('larger_minus_L')
            out[r['tool']] = None if not lm else dict(difference=lm['difference'], ci95=lm.get('ci95'),
                                                      above_zero=lm['above_zero'], below_zero=lm['below_zero'],
                                                      machine='server (post hoc)')
    return out


def tally(rows, tools):
    vals = [rows.get(t) for t in tools]
    vals = [v for v in vals if v]
    return dict(scored=len(vals), gain=sum(v['above_zero'] for v in vals), loss=sum(v['below_zero'] for v in vals),
                neither=sum(not v['above_zero'] and not v['below_zero'] for v in vals))


def main():
    loaders = {r['id']: r for r in load('confirm/check_loaders_12000.json')}
    recs = {}
    for ds, name in COHORTS.items():
        full_days = loaders[ds]['checks']['cells per time point']['loader']
        m12 = makeup(load(f'confirm/inputs/{ds}_12000/manifest.json'), full_days)
        larger = {}
        for key, (folder, (rel, prefix), kind) in LARGER.items():
            if not key.startswith(ds):
                continue
            ml = makeup(load(f'{folder}/manifest.json'), full_days)
            common = set(m12['end_shares']) & set(ml['end_shares'])
            s12 = sum(m12['end_shares'][k] for k in common)
            sl = sum(ml['end_shares'][k] for k in common)
            ml['max_end_share_change_vs_12000'] = max(abs(m12['end_shares'][k] / s12 - ml['end_shares'][k] / sl)
                                                      for k in common)
            rows = change_rows(rel, prefix)
            larger[key] = dict(kind=kind, makeup=ml, changes=rows, time_series=tally(rows, TIME_SERIES),
                               snapshot_methods=tally(rows, SNAPSHOT))
        recs[ds] = dict(name=name, full_cells=sum(full_days.values()), full_cells_by_day=full_days,
                        at_12000=m12, larger=larger)
    def total(kind_filter, fam):
        t = dict(scored=0, gain=0, loss=0, neither=0)
        for r in recs.values():
            for key, l in r['larger'].items():
                if kind_filter(l['kind']):
                    for k in t:
                        t[k] += l[fam][k]
        return t
    summary = dict(
        full_size=dict(time_series=total(lambda k: k == 'full', 'time_series'),
                       snapshot_methods=total(lambda k: k == 'full', 'snapshot_methods')),
        all_larger=dict(time_series=total(lambda k: True, 'time_series'),
                        snapshot_methods=total(lambda k: True, 'snapshot_methods')),
        scored_share_factor={ds: r['at_12000']['scored_share_of_time_point']['after'] /
                             r['at_12000']['scored_share_of_time_point']['before'] for ds, r in recs.items()},
        early_share_factor={ds: r['at_12000']['early_share_factor'] for ds, r in recs.items()},
        max_end_share_change={ds: max(l['makeup']['max_end_share_change_vs_12000'] for l in r['larger'].values())
                              for ds, r in recs.items()})
    out = dict(generated=time.strftime('%Y-%m-%d %H:%M:%S'), post_hoc_outside_protocol=True, records_only=True,
               reserved_clones_read=False, plan='PLAN.md', summary=summary, cohorts=recs)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'analysis.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
        fh.write('\n')
    md = ['# Round 8: the 12,000-cell cap, snapshot make-up and the time-series methods in larger snapshots '
          '(post hoc, records only)', '', f'Generated {out["generated"]}; plan in `PLAN.md`.', '',
          '## Make-up at the cap', '',
          '| cohort | full cells | early share, full | early share, 12,000 | factor | scored share of early time point, '
          'before → after | factor |', '|---|---|---|---|---|---|---|']
    for ds, r in recs.items():
        m = r['at_12000']
        sh = m['scored_share_of_time_point']
        md.append(f"| {ds} {r['name']} | {r['full_cells']:,} | {m['early_share_full']:.3f} | "
                  f"{m['early_share_snapshot']:.3f} | {m['early_share_factor']:.2f} | {sh['before']:.3f} → "
                  f"{sh['after']:.3f} | {sh['after'] / sh['before']:.1f} |")
    md += ['', '## Paired changes in larger snapshots (larger − 12,000 cells; * interval above 0, − below, · spans)', '',
           '| snapshot | kind | early share | scored share after | max end-share change | ' +
           ' | '.join(TIME_SERIES) + ' | snapshot methods: gain / loss / neither |', '|---' * 9 + '|']
    for ds, r in recs.items():
        for key, l in r['larger'].items():
            def cell(t):
                v = l['changes'].get(t)
                if not v:
                    return '—'
                mark = '*' if v['above_zero'] else '−' if v['below_zero'] else '·'
                return f"{v['difference']:+.3f}{mark}"
            sm = l['snapshot_methods']
            ss = l['makeup']['scored_share_of_time_point']
            md.append(f"| {key} | {l['kind']} | {l['makeup']['early_share_snapshot']:.3f} | "
                      f"{ss['after']:.3f} | {l['makeup']['max_end_share_change_vs_12000']:.3f} | "
                      + ' | '.join(cell(t) for t in TIME_SERIES) + f" | {sm['gain']} / {sm['loss']} / {sm['neither']} |")
    md += ['', '## Summary', '', '```', json.dumps(summary, indent=1), '```']
    with open(os.path.join(OUT, 'REPORT.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
