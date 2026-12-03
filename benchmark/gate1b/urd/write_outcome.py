"""Gate 1b, URD: writes results/benchmark/gate1b/urd/outcome.json from the run's own files (run_status.json, time.txt,
run.log, shares.csv when present) and the install record. No score against any truth is computed.

Usage  python3 -I benchmark/gate1b/urd/write_outcome.py
"""
import csv
import json
import os
import re

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
OUT = os.path.join(ROOT, 'results', 'benchmark', 'gate1b', 'urd')


def main():
    st = json.load(open(os.path.join(OUT, 'run_status.json')))
    log = open(os.path.join(OUT, 'run.log'), errors='replace').read()
    stamps = re.findall(r'^\[\s*([\d.]+) s\] (.*)$', log, flags=re.M)
    floods = re.findall(r'Starting flood number (\d+)', log)
    walks = re.findall(r'Starting random walks from tip (\S+)', log)
    shares_path = os.path.join(OUT, 'shares.csv')
    shape, no_est = None, None
    if os.path.exists(shares_path):
        with open(shares_path) as fh:
            rows = list(csv.DictReader(fh))
        shape = [len(rows), 2]
        no_est = sum(1 for r in rows if r['Reprogrammed'] in ('NA', ''))
    else:
        no_est = 18803  # no output: no cell has an estimate
    rc = st['exit_code']
    if rc == 0 and shape:
        verdict, kind = 'pass: installs and runs; per-cell shares over both fates', None
    elif rc == 124:
        verdict, kind = 'fail: exceeds 30 minutes', 'exceeds 30 minutes'
    elif rc == 137:
        verdict, kind = 'fail: killed (memory cap or signal)', 'exceeds 32 GB'
    else:
        verdict, kind = 'fail: installs but fails to run (exit %s)' % rc, 'installs but fails to run'
    out = {
        'tool': 'URD',
        'source': {'url': 'https://github.com/farrellja/URD', 'commit': '0fed8b824644288ba4ec405ddf82a36960e2d4f9',
                   'commit_date': '2020-06-10', 'version': '1.1.1 (tag v1.1.1 = d465abc, 2020-04-28; the two later '
                   'commits change INSTALL.md only)', 'clone': 'env/bench-src/urd/src'},
        'r': {'version': 'R 4.5.2 (system, /usr/bin/R), Bioconductor 3.22', 'R_home': '/usr/lib/R',
              'library': 'env/bench-r/library/urd',
              'lock_files': ['benchmark/gate1b/urd/library_lock.tsv',
                             'benchmark/gate1b/urd/library_lock_sessionInfo.txt']},
        'install_attempts': 2,
        'install_minutes': 37,
        'install_minutes_detail': '18:47-19:24 (37 min): clone and reading the source 11 min; attempt 1 (18:58-19:13) '
                                  'failed; attempt 2 (19:15-19:24) built 108 packages and URD. Then 3 min of checks '
                                  '(synthetic install check, dry check of the inputs) before the run',
        'install_attempt_1': 'failed: igraph 2.3.4 compiled against the user\'s conda base libxml2 (its configure found '
                             '~/miniconda3/bin/xml2-config on the shell PATH) and failed its load test (libxml2.so.2 '
                             'not found), so igraph and its dependants (ggraph, tidygraph, URD) did not install',
        'fixes': [
            {'file': 'benchmark/gate1b/urd/fixes/01-smoother-cran-archive.txt',
             'reason': 'pin: smoother 1.3 (last CRAN release) from CRAN\'s archive; destiny imports it and CRAN '
                       'archived it on 2025-12-19'},
            {'file': 'benchmark/gate1b/urd/fixes/02-clean-build-environment.txt',
             'reason': 'build environment, not a package change: attempt 2 ran under env -i with a system-only PATH, '
                       'so igraph built without the optional libxml2'}],
        'patches_to_source': [],
        'run_verdict': verdict,
        'failure_kind': kind,
        'run_status': st['verdict'], 'exit_code': rc,
        'elapsed': st['elapsed'],
        'peak_rss_gb': round(st['max_rss_kb'] * 1024 / 1e9, 2) if st.get('max_rss_kb') else None,
        'max_rss_kb': st.get('max_rss_kb'),
        'output': 'results/benchmark/gate1b/urd/shares.csv' if shape else None,
        'output_shape': shape,
        'cells_without_estimate': no_est,
        'progress_when_stopped': {'last_step_stamps': [f'{t} s: {m}' for t, m in stamps][-4:],
                                  'floods_started': int(floods[-1]) if floods else 0, 'floods_planned': 50,
                                  'walk_tips_started': walks},
        'time_breakdown_s': {'inputs': 6, 'createURD': 11, 'calcDM': 1462, 'floods_1_to_10': 321,
                             'floods_planned': 50, 'random_walks': 'not reached'},
        'notes': [
            'Steps of URD\'s QuickStart tutorial at the installed commit, with the gate\'s inputs in place of its '
            'data-specific choices: createURD(min.cells=3, min.counts=3) on X_hvg_stored (dense, genes x cells) kept '
            '1,717 of the 2,000 genes and all 18,803 cells; calcDM() at its function defaults (destiny chose k = 100 '
            'and a global sigma of 34.75; the tutorial\'s knn=100, sigma=16 were tuned to its own data); '
            'floodPseudotime(n=50, minimum.cells.flooded=2) from the 1,700 start cells; then the logistic, the biased '
            'matrix and 2 x 25,000 walks (max.steps 5000) from the end cells by fate. PCA, tSNE, clustering and '
            'URD\'s own variable-gene step were not run (the shared 2,000 genes are the genes).',
            'One argument departs from the tutorial\'s calls: createURD(min.genes=0). Its default of 500 detected '
            'genes is a whole-transcriptome cell filter; on this 2,000-gene input (median 305 detected) it would have '
            'kept 284 of 18,803 cells and 9 of the 1,700 start cells. No cell was filtered.',
            'Where the 30 minutes went: calcDM 1,462 s. destiny 3.24 builds the k-NN graph with a cover tree on all '
            '1,717 genes, because n_pcs = NULL no longer means a PCA (it warns: \"Consider passing e.g. n_pcs = 50 '
            'to speed up computation\"). In the last 321 s, 10 of the 50 floods finished and the 11th started (about '
            '32 s per flood). The random walks never started, so there are no visit frequencies and no shares.',
            'Why no allowed fix would cure it: even with a diffusion map that costs nothing (for instance destiny '
            'pinned to its 2020 version, if that one reduced to PCs), the 50 floods need about 26 min at the measured '
            'rate, and the 50,000 walks come on top: one walk step costs 0.63 ms on a dense 18,803 x 18,803 matrix '
            '(timed on synthetic numbers, benchmark/gate1b/urd/walk_step_bench.R), and a walk needs tens of steps (a flood takes about 30 iterations to reach '
            '97% of the cells), so the walks alone take at least about 10 min. So the timeout stands, and no third '
            'install attempt was made.',
            'Peak memory at the kill was 5.7 GB; the dense biased transition matrix (2.8 GB) had not been built yet.',
            'Install: attempt 1 failed (igraph built against the conda base libxml2 found on the shell PATH; see '
            'install_attempt_1). Attempt 2, in a clean environment, built 108 packages and URD from the same CRAN and '
            'Bioconductor 3.22 tarballs that attempt 1 had downloaded minutes earlier (served from a local copy, '
            'to save the slow download). The first launch of attempt 2 stopped after 1.4 s on an error in install.R '
            'itself, before any package was built; it is logged in benchmark/gate1b/urd/install_log.txt and not '
            'counted as an attempt. No patch to URD\'s source was needed.',
            'Checks before the single run, neither on the gate data nor writing to the gate output: the install was '
            'checked with every tutorial function on 800 synthetic cells (benchmark/gate1b/urd/check_synthetic.R; passes; only a Matrix deprecation warning '
            'for as(<dgeMatrix>, \"dgCMatrix\")), and the runner\'s input handling with GATE1B_DRYRUN=1 (stops '
            'before URD is called). The clone column is never read; no score was computed.'],
    }
    json.dump(out, open(os.path.join(OUT, 'outcome.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
