"""The size of the benchmark's matrix in hours, at the protocol's counts (notes/benchmark/PROTOCOL.md, section 8), from
the time and memory measured per run on the two discovery datasets (benchmark/stageb/matrix_size.py's model: each
entrant's time and peak memory extended from its CellTag and LARRY runs to a dataset's size, a run predicted over 32 GB
or 30 minutes charged as stopped there).

The inventory follows the protocol:
- every snapshot, of every tier, limited to L cells (section 2.7; plan, section 25: 18,803 or 15,000, fixed by the
  laptop's window and read from results/benchmark/stagec/limit_decision.json, or given as --limit), plus one full-size
  run, on the two largest datasets, of each entrant predicted to finish there;
- the scale beside the limit (plan, section 25): every entrant once at the defaults, in the matched-input arm, at
  49,116 cells, on each tier-1 confirmation dataset larger than L;
- rule 2 (section 8.3): an entrant predicted not to finish on a dataset at L gets no perturbed runs there (the extra run
  at 18,803 cells is dropped: it was a run at L);
- the matched-input arm at the defaults, the settings grid (section 3.4; SETTINGS gives each tool's number of settings,
  the default included), and the native arm where it differs from the matched one;
- tier 1b: the matched-input arm at the defaults and the native arm, one run each, for the snapshot entrants;
- claim 1's four entrants (CellRank, Palantir, PBA, StationaryOT; FateCompass, whose own call computes principal
  components from the expression, reads no space and is not run for claim 1 alone: plan, section 35) on the two UMAP
  spaces: the draws at 90% and the run on all cells in each, and the other UMAP seeds; the principal components' draws
  are the stability draws;
- stability for every entrant but Slingshot and PRESCIENT (accuracy only): the draws at 90%, 50% and 20% on the
  principal components, the method's own seed (the entrants with a random component), the root cell (the entrants that
  read the root or its pseudotime) and the pseudotime (CellRank);
- tier 2 (no clones): each entrant's run on all cells, and the same perturbations as tier 1 except the settings, the
  native arm and the mixing ratio;
- claim 3's entrants (the snapshot entrants other than Slingshot): two forms of depletion of three end populations at
  two fractions, the mixing ratio's four ratios (the in vivo dataset), and the cytokine experiment's five media (every
  entrant, each medium's cells);
- simulations: three generators (Wright-Fisher, the diffusion, LineageSim), at about 6,000 cells: accuracy on the
  triplets' base members at the calibrated level (seeds 1001-1030), every entrant, each run made once for both uses;
  claim 3's triplets as plan sections 31 and 32 fix them (45 seeds at the calibrated level in each generator, 45 at
  the hidden level in Wright-Fisher and 10 in the diffusion, and on 10 seeds the higher level, LineageSim at beta = 0
  and moscot and Waddington-OT); and for claim 1's four entrants, on Wright-Fisher seeds 1001-1010 and LineageSim
  seeds 1001-1030 (plan, section 35), per seed one draw at 90% in each of three spaces and the two UMAP runs on all
  cells.
COUNTS holds the numbers of draws: the derived counts of results/benchmark/stagec/counts.json where it gives them, the
inherited ones otherwise (the output says which).
Writes results/benchmark/stagec/hours.json and prints the summary.
Usage  env/matrix/bin/python -I benchmark/stagec/hours.py [--claim3-seeds N] [--variant a,b]
  --claim3-seeds N: claim 3's calibrated level at N seeds (written beside, hours_claim3_<N>seeds.json);
  --variant: the steps of the decomposition of the total, any of old_widths (every width its reference
  CPU share's, no check, no slowdown), fluid (a perfect packing on 20 cores), model_sims (the size model's
  times on simulated data), old_claim3 (the triplets before plan section 31), claim3_31 (the triplets of section 31,
  the hidden level at 30 seeds in Wright-Fisher and the diffusion), no_sim_2cores, separate_accuracy (a simulated
  dataset of its own per seed for accuracy, before plan section 33), claim1_34 (claim 1 before plan section 35: five
  entrants, FateCompass among them, and 30 seeds in each of the three generators).
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark', 'stageb'))
import matrix_size as M  # noqa: E402

SCALE = 49116                                 # the runs beside the limit (plan, section 25)
SNAPSHOT = M.SNAPSHOT
ENTRANTS = M.ENTRANTS
CLAIM1 = ('cellrank', 'palantir', 'pba', 'statot')       # plan, section 35: FateCompass reads no space
CLAIM1_34 = ('cellrank', 'palantir', 'pba', 'fatecompass', 'statot')   # variant claim1_34: before section 35
CLAIM3 = tuple(t for t in SNAPSHOT if t != 'slingshot')
SEEDED = ('palantir', 'scrl', 'stemnet', 'fatecompass')
RERUN = tuple(t for t in ENTRANTS if t not in ('slingshot', 'prescient'))   # accuracy only: not rerun on perturbations
TIER2 = {'setty': 5780, 'pancreas': 2531, 'dentate': 18213, 'lung': 24882, 'hemato': 22602}
ROOTED = ('cellrank', 'palantir', 'fatecompass')
NATIVE_DIFFERS = tuple(t for t in ENTRANTS if t not in ('slingshot', 'moscot', 'wot', 'prescient'))
# Each tool's number of settings, the default included (notes/benchmark/SETTINGS_GRID.md, with its reading A: the
# arguments without a default, set for the documentation's example, also at half and twice that value).
SETTINGS = dict(cellrank=5, palantir=5, pba=3, fatecompass=2, statot=5, stemnet=3, slingshot=9, scrl=5, moscot=8, wot=5,
                prescient=3)
INHERITED = {'fraction_0.9': 10, 'fraction_0.5': 10, 'fraction_0.2': 10, 'embedding_seed': 5, 'depletion': 3,
             'own_seed': 4, 'root': 4}            # embedding_seed: seeds in all, seed 0 included
SIM_SEEDS, SIM_CELLS, SIM_GENERATORS = 30, 6000, 3     # Wright-Fisher, the diffusion, LineageSim
C3_SEEDS, C3_HIDDEN_SEEDS, C3_BESIDE_SEEDS = 45, 45, 10  # claim 3's triplets (plan, sections 31 and 32)
C1_SIM_SEEDS = {'wf': 10, 'lineagesim': 30}             # claim 1's simulations (plan, section 35): 1001-1010, 1001-1030
LARGEST = ('C1', 'C4')
AVAILABLE_GIB = 36                            # memory available beside the desktop and the other study (main, packing)
DISCOVERY = {'celltag': 18803, 'larry': 49116}
SETTINGS_DATASETS = ('celltag', 'larry', 'C2', 'C5', 'C3')   # plan, section 28: cytokine, CREST, CellTag-multi LSK
# The runs whose time is a result (plan, section 28): the accuracy runs at the defaults, both arms, alone on 8 cores.
ALONE = ('accuracy: matched-input arm at the defaults', 'accuracy: native arm',
         'tier 1b: matched-input and native, one run each',
         # the runs under the 32 GiB cap, in the same window, one at a time
         'beside the limit: one run at 49,116 cells (four datasets)')


def counts():
    """The counts of plan section 23: results/benchmark/stagec/counts.json's, never above the inherited ones; a kind
    the draws could not decide keeps its inherited count."""
    path = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'counts.json')
    got = {}
    if os.path.exists(path):
        with open(path) as fh:
            s = json.load(fh)['summary']
        for kind in ('fraction_0.9', 'fraction_0.5', 'fraction_0.2', 'own_seed', 'root'):
            if kind in s:
                got[kind] = s[kind]['count']
        if 'embedding_seed' in s:                    # counts.json counts the seeds besides seed 0
            got['embedding_seed'] = s['embedding_seed']['count'] + 1
        if 'c1_ratio' in s:
            got['fraction_0.9'] = max(got.get('fraction_0.9', 3), s['c1_ratio']['count'])
        dep = [v['count'] for k, v in s.items() if k.startswith('depletion') or k == 'mixing']
        if dep:
            got['depletion'] = max(dep)
    out = {k: min(v, got.get(k, v)) for k, v in INHERITED.items()}
    return out, sorted(got)


def core_width(m):
    """Plan, section 28: the cores a run is pinned to, from the share of a core its tool used in the reference run the
    model reads (GNU time's 'Percent of CPU', at most 800% at 8 threads)."""
    import re
    try:
        text = open(os.path.join(ROOT, m['celltag']['source'], 'time.txt')).read()
        pct = min(800, int(re.search(r'Percent of CPU this job got: (\d+)%', text).group(1)))
    except (OSError, AttributeError, KeyError):
        return 8
    return 2 if pct <= 150 else (4 if pct <= 450 else 8)


def widths(models):
    """The width each tool's runs outside the window are made at, and their time there as a multiple of the time at 8
    cores. A tool keeps the narrower width that its reference run gives (core_width) only where its run at that width
    agreed with the run at 8 cores (benchmark/stagec/width_check.py, results/benchmark/stagec/width_check.json); its
    runs then take the measured ratio of the two runs' times, never less than 1 (a ratio below 1 is the machine's
    noise). A tool that differed, or that has no check, keeps 8 cores at its time there."""
    path = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'width_check.json')
    checked = {}
    if os.path.exists(path):
        with open(path) as fh:
            checked = json.load(fh)['tools']
    width, slow = {}, {}
    for t in ENTRANTS:
        w, r = core_width(models[t]), checked.get(t, {})
        if w < 8 and r.get('agrees') and r.get('cores') == w and r.get('slowdown'):
            width[t], slow[t] = w, max(1.0, float(r['slowdown']))
        else:
            width[t], slow[t] = 8, 1.0
    return width, slow


def sim_seconds():
    """Each entrant's median time on one simulated dataset (about 6,000 cells, 8 cores), measured: the development
    triplets' runs (benchmark/stagec/dev_triplets.sh), else the earlier single triplet's
    (results/benchmark/stagec/sims_runs/); an entrant with fewer than three finished runs in either keeps the size
    model's prediction. The size model, fitted on the discovery data, misjudges some tools on simulated data
    (StationaryOT ran in a third of its predicted time, scRL in three and a half times its)."""
    import glob
    out = {}
    for base in ('dev_triplets/runs', 'sims_runs'):
        for t in ENTRANTS:
            if t in out:
                continue
            secs = []
            for f in glob.glob(os.path.join(ROOT, 'results', 'benchmark', 'stagec', base, '*', t, 'run_status.json')):
                with open(f) as fh:
                    r = json.load(fh)
                if r.get('verdict') == 'finished':
                    h, m, sec = ([0] + [float(x) for x in r['elapsed'].split(':')])[-3:]
                    secs.append(3600 * h + 60 * m + sec)
            if len(secs) >= 3:
                secs.sort()
                mid = len(secs) // 2
                out[t] = dict(seconds=secs[mid] if len(secs) % 2 else (secs[mid - 1] + secs[mid]) / 2,
                              runs=len(secs), source=base)
    return out


def sim_widths():
    """The tools on 8 cores that run on 2 in the simulations: those whose run on one simulated member took at most 1.5
    times as long on 2 cores as on 8 (results/benchmark/stagec/sim_widths.json); {tool: the ratio of the times}."""
    path = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'sim_widths.json')
    if not os.path.exists(path):
        return {}
    with open(path) as fh:
        d = json.load(fh)
    return {t: float(v['ratio']) for t, v in d['tools'].items() if v.get('ratio') and v['ratio'] <= 1.5}


def limit(given=None):
    """L: --limit, else results/benchmark/stagec/limit_decision.json's, else none."""
    if given:
        return int(given), 'given'
    path = os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'limit_decision.json')
    if os.path.exists(path):
        with open(path) as fh:
            L = json.load(fh).get('limit')
        if L:
            return int(L), 'limit_decision.json'
    sys.exit('hours: L is not fixed yet (results/benchmark/stagec/limit_decision.json): give it with --limit N')


def main(cap=None, given_limit=None, claim3_seeds=None, variant=frozenset()):
    LIMIT, limit_source = limit(given_limit)
    c, derived = counts()
    if cap:                                         # a cap on every count, for the table of alternatives
        c = {k: min(v, cap) for k, v in c.items()}
    models = {t: M.model(t) for t in ENTRANTS}
    runs = []                                      # (component, dataset, tool, number, cells)
    c1set = CLAIM1_34 if 'claim1_34' in variant else CLAIM1

    def add(comp, ds, tools, k, n):
        for t in tools:
            if k > 0:
                runs.append((comp, ds, t, k, n))

    # Plan, section 28: the matrix on the laptop. What a verdict reads stays (accuracy in both arms, claim 1's draws on
    # the principal components and the 2-D UMAP, the simulations, the counts); runs that feed no verdict are trimmed.
    n90, n50, n3d = c['fraction_0.9'], 5, 3          # 90% as the counts; 50% with 5 draws; 20% dropped; 3-D UMAP 3 draws
    seeds2d = c['embedding_seed'] - 1                # the 2-D UMAP's other seeds
    dep = 2 * 3 * c['depletion']                     # depletion: two forms, three ends, one fraction (50%), the draws
    real = {**M.TIER1, **M.BESIDE}
    for ds, n_full in {**real, **DISCOVERY}.items():
        n = min(n_full, LIMIT)
        add('accuracy: matched-input arm at the defaults', ds, ENTRANTS, 1, n)
        if ds in SETTINGS_DATASETS:
            for t in ENTRANTS:
                add('accuracy: the settings grid (5 datasets)', ds, [t], SETTINGS[t] - 1, n)
        if ds in DISCOVERY:
            continue                                 # on the discovery data: the defaults and the grid, at L
        fin = {t: M.predict(models[t], n)[1] == 'finishes' for t in ENTRANTS}
        add('accuracy: native arm', ds, NATIVE_DIFFERS, 1, n)
        ok = [t for t in RERUN if fin[t]]
        c1 = [t for t in c1set if fin[t]]
        add('claim 1: the 2-D UMAP, draws at 90%, all cells, other seeds', ds, c1, n90, 0.9 * n)
        add('claim 1: the 2-D UMAP, draws at 90%, all cells, other seeds', ds, c1, 1 + seeds2d, n)
        add('claim 1: the 3-D UMAP, 3 draws at 90% and all cells', ds, c1, n3d, 0.9 * n)
        add('claim 1: the 3-D UMAP, 3 draws at 90% and all cells', ds, c1, 1, n)
        add('stability: 90% (10 draws, claim 1 on the principal components), 50% (5)', ds, ok, n90, 0.9 * n)
        add('stability: 90% (10 draws, claim 1 on the principal components), 50% (5)', ds, ok, n50, 0.5 * n)
        add('stability: own seed, root, pseudotime', ds, [t for t in SEEDED if fin[t]], c['own_seed'], n)
        add('stability: own seed, root, pseudotime', ds, [t for t in ROOTED if fin[t]], c['root'], n)
        add('stability: own seed, root, pseudotime', ds, ['cellrank'] if fin['cellrank'] else [], 1, n)
        c3 = [t for t in CLAIM3 if fin[t]]
        add('claim 3: depletion at 50%, two forms x three ends', ds, c3, dep, 0.9 * n)
        if ds == 'C1':
            add('claim 3: the mixing ratio, four ratios', ds, c3, 4 * c['depletion'], 0.95 * n)
        if ds == 'C2':
            add('claim 3: the cytokine experiment, five media', ds, c3, 5, min(0.4 * n_full, LIMIT))
    # Beside the limit (plan, sections 25, 28 and 29): every entrant once, at the defaults in the matched-input arm, at
    # 49,116 cells on four datasets (the culture, the cytokine experiment, CellTag-multi LSK, and CREST at its full
    # 47,893); no full-size runs. With the timed runs, the one window.
    for ds, n_full in {'culture': DISCOVERY['larry'], 'C2': M.TIER1['C2'], 'C3': M.TIER1['C3'],
                       'C5': M.TIER1['C5']}.items():
        add('beside the limit: one run at 49,116 cells (four datasets)', ds, ENTRANTS, 1, min(n_full, SCALE))
    for ds, n_full in TIER2.items():              # tier 2: claim 1's runs and the depletion of the end cluster only
        n = min(n_full, LIMIT)
        fin = {t: M.predict(models[t], n)[1] == 'finishes' for t in ENTRANTS}
        add('tier 2: the run on all cells', ds, RERUN, 1, n)
        c1 = [t for t in c1set if fin[t]]
        add('tier 2: claim 1 (90% draws on the principal components and the 2-D UMAP)', ds, c1, 2 * n90, 0.9 * n)
        add('tier 2: claim 1 (90% draws on the principal components and the 2-D UMAP)', ds, c1, 1, n)
        add('tier 2: depletion of the end cluster at 50%, three ends', ds, [t for t in CLAIM3 if fin[t]],
            3 * c['depletion'], 0.9 * n)
    for ds, n_full in M.TIER1B.items():
        n = min(n_full, LIMIT)
        add('tier 1b: matched-input and native, one run each', ds, SNAPSHOT, 1, n)
        add('tier 1b: matched-input and native, one run each', ds, [t for t in SNAPSHOT if t in NATIVE_DIFFERS], 1, n)
    # Simulations (3 generators x 30 seeds): one dataset for accuracy, every entrant; claim 3's triplets (three members at
    # three visibility levels) for its entrants, with the time tier beside; claim 1's runs. Slingshot and PRESCIENT are
    # accuracy only (plan, section 29).
    # The simulated accuracy dataset of seed s (1001-1030) is the triplet's base member at the calibrated level (plan,
    # section 33): each run is made once and serves both, so the claim entrants' runs there are the triplets', and
    # moscot's and Waddington-OT's on seeds 1001-1010 the time tier's; the other runs are made for accuracy alone
    # (variant separate_accuracy: a dataset of its own per seed, as before).
    ACC = 'simulations: accuracy, on the triplets\' base members'
    separate = bool({'separate_accuracy', 'old_claim3', 'claim3_31'} & set(variant))   # the designs before section 33
    if separate:
        add('simulations: accuracy, one dataset per seed', 'sim', ENTRANTS, SIM_GENERATORS * SIM_SEEDS, SIM_CELLS)
    else:
        rest = [t for t in ENTRANTS if t not in CLAIM3]
        add(ACC, 'sim', [t for t in rest if t not in ('moscot', 'wot')], SIM_GENERATORS * SIM_SEEDS, SIM_CELLS)
        add(ACC, 'sim', ('moscot', 'wot'), SIM_GENERATORS * (SIM_SEEDS - C3_BESIDE_SEEDS), SIM_CELLS)
    T3 = "simulations: claim 3's triplets"
    if 'old_claim3' in variant:                       # the design before plan section 31: 30 seeds, three levels
        add(T3, 'sim', CLAIM3 + ('moscot', 'wot'), SIM_GENERATORS * SIM_SEEDS * 9, SIM_CELLS)
        n_sets = SIM_GENERATORS * SIM_SEEDS * 10
    else:
        # Plan, sections 31 and 32: three members each; at the calibrated level 45 seeds (1001-1045) in each
        # generator, the seven claim entrants; at the hidden level 45 seeds in Wright-Fisher (the check) and 10 in the
        # diffusion (beside; section 31: 30 in each, variant claim3_31); beside, on seeds 1001-1010, the higher level in
        # each generator, LineageSim at beta = 0, and moscot and Waddington-OT at the calibrated level.
        cal = claim3_seeds or C3_SEEDS
        hid_wf, hid_diff = (30, 30) if 'claim3_31' in variant else (C3_HIDDEN_SEEDS, C3_BESIDE_SEEDS)
        add(T3, 'sim', CLAIM3, 3 * SIM_GENERATORS * cal, SIM_CELLS)
        add(T3, 'sim', CLAIM3, 3 * (hid_wf + hid_diff), SIM_CELLS)
        add(T3, 'sim', CLAIM3, 3 * SIM_GENERATORS * C3_BESIDE_SEEDS, SIM_CELLS)
        add(T3, 'sim', CLAIM3, 3 * 1 * C3_BESIDE_SEEDS, SIM_CELLS)
        add(T3, 'sim', ('moscot', 'wot'), 3 * SIM_GENERATORS * C3_BESIDE_SEEDS, SIM_CELLS)
        # the datasets generated: the triplets' members (the accuracy datasets, claim 1's too, being base members)
        n_sets = 3 * (SIM_GENERATORS * cal + hid_wf + hid_diff + SIM_GENERATORS * C3_BESIDE_SEEDS + C3_BESIDE_SEEDS)
        if separate:
            n_sets += SIM_GENERATORS * SIM_SEEDS
    c1_seeds = SIM_GENERATORS * SIM_SEEDS if 'claim1_34' in variant else sum(C1_SIM_SEEDS.values())
    add('simulations: claim 1, three spaces and two UMAP runs', 'sim', c1set, c1_seeds * 5, SIM_CELLS)

    width, slow = widths(models)
    if 'old_widths' in variant:                       # before the check of the widths: every width its CPU share's
        width = {t: core_width(models[t]) for t in ENTRANTS}
        slow = {t: 1.0 for t in ENTRANTS}
    simsec = {} if 'model_sims' in variant else sim_seconds()
    # On simulated data a tool on 8 cores runs on 2 where that costs at most 1.5 times its time (plan, section 31;
    # results/benchmark/stagec/sim_widths.json, each tool timed on one simulated member at both widths).
    sim2 = {} if ('no_sim_2cores' in variant or 'old_widths' in variant) else sim_widths()

    def run_width(t, ds):
        return 2 if ds == 'sim' and t in sim2 else width[t]

    def run_slow(t, ds):
        return sim2[t] if ds == 'sim' and t in sim2 else slow[t]

    def predict(t, ds, n):
        """(seconds at 8 cores, verdict, peak GiB): the measured median on simulated data, else the size model."""
        sec, verdict, gb = M.predict_full(models[t], n)
        if ds == 'sim' and t in simsec:
            return simsec[t]['seconds'], 'finishes', gb
        return sec, verdict, gb
    # Besides the runs, the steps (measured on the workstation), each on an 8-core slot, since the inputs are built on
    # 8 cores (section 8.3): each perturbed snapshot's inputs are built once for every entrant
    # (benchmark/stageb/data/prepare.py: 33 to 38 s at 15,000 cells; 35 s taken), and each simulated dataset is
    # generated once (about 15 s). Claim 1's inputs on a simulated dataset (the two UMAPs on all cells and the three
    # draws, five per seed) are built once each, about 11 s apiece (benchmark/sims/claim1_inputs.py: 33 s for three, on
    # one development member). The wrapper adds about 0.2 s to every run (systemd-run, the journal, the record:
    # measured 0.07 s around a 0.16 s run), spent in the run's own slot at its width.
    inputs = set()                                 # one input per draw of a part on a dataset, shared by its entrants
    for comp, ds, t, k, n in runs:
        if ds == 'sim' or comp in ALONE or comp.startswith(('accuracy', 'tier 2: the run on all')):
            continue
        inputs.add((comp, ds, round(n), k))
    overhead = {'inputs: the perturbed snapshots, built once for every entrant': (sum(k for *_, k in inputs), 35.0),
                'simulations: generating the datasets': (n_sets, 15.0),
                "simulations: claim 1's inputs, the UMAPs and the draws": (c1_seeds * 5, 11.0),
                "the wrapper's own time, every run": (sum(k for *_, k, _ in runs), 0.2)}
    comps, total_s, heavy_s, heavy_n, total_n, capped_n = {}, 0.0, 0.0, 0, 0, 0
    for comp, ds, t, k, n in runs:
        sec, verdict, gb = predict(t, ds, n)
        r = comps.setdefault(comp, dict(runs=0, hours=0.0, core_hours=0.0, heavy_runs=0, heavy_hours=0.0, over_a_cap=0,
                                        window=comp in ALONE))
        r['runs'] += k
        h = k * sec * (1.0 if comp in ALONE else run_slow(t, ds)) / 3600   # one at a time, each at its own width
        r['hours'] += h
        r['core_hours'] += h * (8 if comp in ALONE else run_width(t, ds))
        total_s += k * sec
        total_n += k
        if gb > M.HEAVY_GIB:
            r['heavy_runs'] += k
            r['heavy_hours'] += k * sec / 3600
            heavy_s += k * sec
            heavy_n += k
        if verdict != 'finishes':
            r['over_a_cap'] += k
            capped_n += k
    sources = {t: dict(celltag=models[t]['celltag']['source'], larry=models[t]['larry']['source'])
               for t in ENTRANTS if 'celltag' in models[t]}
    # The workstation's wall clock (PROTOCOL.md, section 8.3). The window holds the runs whose time is a result and the
    # runs under the 32 GiB cap, one at a time on 8 cores, in two parts. Every other run takes one of three slots
    # (benchmark/stageb/slots.sh): two of 8 cores, which take the runs on 8 cores and the steps that build inputs and
    # generate simulated datasets (built on 8 cores, since the principal components change with the number of cores),
    # and one of 4 cores, which takes runs on 2 or 4 cores first; four cores are left to other work. A run holds its
    # slot for its time at its own width. So the time outside the window is at least the larger of: the 8-core slots'
    # hours over 2; every slot's hours over 3; and the memory caps' hours (each run's cap times its time) over the
    # memory the runs may share, the available memory less 8 GiB. AVAILABLE_GIB is the memory available with the
    # desktop session and the other study's jobs on the machine and no run of the benchmark (34 GiB with one PRESCIENT
    # run going, measured 2026-11-25; 36 taken).
    def cap_of(gib):
        return next((c for c in (4, 8, 12, 32) if c >= 1.2 * gib), 32)
    side = [(ds, t, k, n) for comp, ds, t, k, n in runs if comp not in ALONE]
    alone_h = sum(k * predict(t, ds, n)[0] for comp, ds, t, k, n in runs if comp in ALONE) / 3600
    r8 = sum(k * predict(t, ds, n)[0] * run_slow(t, ds) for ds, t, k, n in side if run_width(t, ds) == 8) / 3600
    rn = sum(k * predict(t, ds, n)[0] * run_slow(t, ds) for ds, t, k, n in side if run_width(t, ds) < 8) / 3600
    core_h = sum(k * predict(t, ds, n)[0] * run_slow(t, ds) * run_width(t, ds) for ds, t, k, n in side) / 3600
    WRAP = "the wrapper's own time, every run"
    wrap_s = overhead[WRAP][1]
    for name, (k, sec) in overhead.items():
        core = (wrap_s * sum(k_ * (8 if comp in ALONE else run_width(t, ds)) for comp, ds, t, k_, n in runs) / 3600
                if name == WRAP else 8 * k * sec / 3600)
        comps[name] = dict(runs=k, hours=k * sec / 3600, core_hours=core, heavy_runs=0, heavy_hours=0.0,
                           over_a_cap=0, window=False, steps_not_runs=True)
    # the steps on the 8-core slots; the wrapper's time in each run's slot (outside the window), at the run's width
    steps_h = sum(k * sec for name, (k, sec) in overhead.items() if name != WRAP) / 3600
    r8 += wrap_s * sum(k for ds, t, k, n in side if run_width(t, ds) == 8) / 3600
    rn += wrap_s * sum(k for ds, t, k, n in side if run_width(t, ds) < 8) / 3600
    core_h += wrap_s * sum(k * run_width(t, ds) for ds, t, k, n in side) / 3600
    cap_h = sum(k * predict(t, ds, n)[0] * run_slow(t, ds) * cap_of(predict(t, ds, n)[2])
                for ds, t, k, n in side) / 3600
    bounds = {"the 8-core slots: the runs on 8 cores and the steps, over 2": (r8 + steps_h) / 2,
              'every slot: all runs and steps outside the window, over 3': (r8 + rn + steps_h) / 3,
              f'memory: the caps\' hours over {AVAILABLE_GIB - 8} GiB': cap_h / (AVAILABLE_GIB - 8)}
    binding = max(bounds, key=lambda b: bounds[b])
    wall_out = bounds[binding]
    all20 = (core_h + 8 * steps_h) / 20             # a perfect packing of every run and step on all 20 cores
    if 'fluid' in variant:
        binding, wall_out = 'all 20 cores (a perfect packing)', all20
    packing = dict(slots='two of 8 cores and one of 4 (runs on 2 or 4 cores); 4 cores left to other work',
                   hours_on_8_cores=r8, hours_on_2_or_4_cores=rn, steps_hours=steps_h, cap_gib_hours=cap_h,
                   available_gib=AVAILABLE_GIB, bounds=bounds, binding=binding, wall_outside_window=wall_out,
                   all_20_cores=all20, simulations_on_2_cores=sim2)
    wall = dict(window=alone_h, outside_window=wall_out, total=alone_h + wall_out)
    out = dict(limit=LIMIT, limit_source=limit_source, model_sources=sources, counts=c, derived=derived,
               core_width=width, time_at_width=slow, simulated_seconds=simsec, packing=packing, alone_hours=alone_h, side_core_hours=core_h,
               wall_clock_hours=wall,
               inherited=[k for k in INHERITED if k not in derived], settings=SETTINGS, cap=cap, components=comps, total_runs=total_n, total_hours=total_s / 3600, heavy_runs=heavy_n,
               heavy_hours=heavy_s / 3600, runs_over_a_cap=capped_n)
    # hours.json only for the protocol's L and counts; a given L or a cap is a sizing of an alternative
    name = ('hours.json' if limit_source == 'limit_decision.json' else f'hours_L{LIMIT}.json') if not cap else \
        f'hours_L{LIMIT}_cap{cap}.json'
    if claim3_seeds:                                # claim 3's triplets at another number of seeds: an alternative
        name = name.replace('.json', f'_claim3_{claim3_seeds}seeds.json')
    if variant:                                     # a step of the decomposition of the total (plan, section 31)
        name = name.replace('.json', '_variant_' + '+'.join(sorted(variant)) + '.json')
    path = os.path.join(ROOT, 'results', 'benchmark', 'stagec', name)
    with open(path, 'w') as fh:
        json.dump(out, fh, indent=1)
    print('limit:', LIMIT, f'({limit_source}); counts:', c, '; derived:', derived or 'none', '; cap:', cap)
    ref = os.path.relpath(M.celltag_reference()[0], ROOT)
    old = sorted(t for t, v in sources.items() if not v['celltag'].startswith(ref))
    if old:
        print(f'CellTag times not from the reference runs at L ({ref}):', ', '.join(old))
    print('| Part | Runs | Hours, one at a time | Core-hours | In the window |')
    print('|---|---|---|---|---|')
    for comp, r in comps.items():
        print(f"| {comp} | {r['runs']:,} | {r['hours']:.1f} | {r['core_hours']:.0f} | {'yes' if r['window'] else 'no'} |")
    win = sum(r['hours'] for r in comps.values() if r['window'])
    print(f'the window: {win:.1f} h, one run at a time')
    print('outside the window, the limits:', {k: round(v, 1) for k, v in bounds.items()},
          f'-> {wall_out:.1f} h ({binding}); in all {win + wall_out:.1f} h')
    print('core width by tool (its reference run, where the check at that width agreed):', width)
    print('time at that width, as a multiple of the time at 8 cores:', {t: round(v, 2) for t, v in slow.items()})
    print(f'total: {total_n} runs, {total_s / 3600:.0f} h one at a time; heavy {heavy_n} runs, {heavy_s / 3600:.0f} h; '
          f'{capped_n} runs predicted over a cap')
    return out


if __name__ == '__main__':
    a = sys.argv[1:]
    main(int(a[a.index('--cap') + 1]) if '--cap' in a else None,
         a[a.index('--limit') + 1] if '--limit' in a else None,
         int(a[a.index('--claim3-seeds') + 1]) if '--claim3-seeds' in a else None,
         frozenset(a[a.index('--variant') + 1].split(',')) if '--variant' in a else frozenset())
