# Clonal fate-probability benchmark

Code and protocol of an independent benchmark of single-cell fate-probability methods.

A fate-probability method gives each cell of a single-cell RNA-sequencing snapshot a probability for each fate the cell could take. This benchmark compares those probabilities with what the cells' clones went on to do in public lineage-tracing datasets, and with the true probabilities in simulations. The protocol was fixed before any method was scored on the confirmation data.

## Code structure

The main contributions are in bold.

| Path | What it is |
|---|---|
| `notes/benchmark/PROTOCOL.md` | **The prespecified protocol**: datasets, methods, truth, scores, statistics and the decision rules of the three claims (the embedding, commitment, and abundance and propensity). `PROTOCOL.sha256` records its hash and commit; `DEVIATIONS.md` lists each departure from it |
| `benchmark/truth.py` | **Clonal truth**: for each scored cell, the fates reached by its clone's later cells |
| `benchmark/scores.py` | **Scores**: the Brier score corrected for the sampling noise of small clones, skill against the terminal-abundance floor (which needs no method), calibration and the response to abundance |
| `benchmark/decide.py`, `benchmark/stats.py`, `benchmark/reference_condition.py` | **Decision code**: each claim's verdict from the methods' scores, the statistics across datasets, and the condition a dataset must meet before it counts |
| `benchmark/sims/` | **Simulators**: clones in a Wright–Fisher model and in a diffusion on a branching potential, both with exact true fate probabilities, and an adapter for the published LineageSim simulator. `check_run.py` compares one method's run with a simulation's truth |
| `benchmark/stageb/include/`, `benchmark/stageb/entrants/` | **One runner per method**, all given the same inputs: `cellrank`, `cospar`, `fateid`, `lineageot`, `moscot`, `palantir`, `scrl`, `slingshot`, `statot`, `via`; `fatecompass`, `pba`, `prescient`, `stemnet`, `wot` |
| `benchmark/tests/` | **Known-answer tests** of the scores, statistics, decision code and simulators. `planted_faults.py` plants faults one at a time in a copy of the decision code; each must make a test fail |
| `benchmark/stageb/install/` | Lock files and install scripts of each environment |
| `benchmark/data/` | Download list (`manifest_stageA.tsv`) and download script (`fetch.sh`) |
| `benchmark/checks/` | Numerical checks of the protocol's derivations |
| `benchmark/gate1b/` | Inclusion checks of the downloaded datasets (`structure_check.py`) and the candidate methods' trial runs |
| `benchmark/stagec/` | Development runs on the discovery data |
| `benchmark/staged/` | Runs on the confirmation data and the simulations |
| `benchmark/confirm/` | Confirmation snapshots, scoring (`score.py`) and verdicts (`decision.py`) |
| `benchmark/beside/` | Analyses reported beside the three claims |
| `notes/benchmark/RESERVED_TEST_PROTOCOL.md` | The one-time test on reserved clones, with the hash list of those clones (`RESERVED_TEST.sha256`) and the frozen coefficients |
| `notes/benchmark/TOOLS_NOT_ENTERED.tsv` | Methods screened and not entered, with the reason |
| `DATA_RECORD.md` | Accession of every dataset |

## Quick check (no data needed, a few minutes)

Runs the known-answer tests of the scores, statistics, decision code and simulators:

```bash
git clone https://github.com/PeterPonyu/scrl2-clonal-benchmark.git
cd scrl2-clonal-benchmark
python3 -m venv test-env
test-env/bin/pip install numpy scipy pandas anndata scanpy leidenalg pytest
test-env/bin/python -m pytest benchmark/tests/test_scores.py benchmark/tests/test_stats.py benchmark/tests/test_decide.py benchmark/tests/test_sims.py
```

Some other files in `benchmark/tests/` read the downloaded data, the method environments or the run outputs in `results/`; those tests fail until the data and the runs exist.

## Full installation

Linux x86-64 with conda. Run every command from the repository's top folder: the scripts use paths relative to it. The lock files in `benchmark/stageb/install/<environment>/` give the exact versions used.

```bash
# 0. Analysis environment (simulators, scoring, decisions, tables and tests)
conda create -y -p env/matrix python=3.13 pip
env/matrix/bin/python -I -m pip install -r benchmark/stageb/install/matrix/requirements.txt

# 1. Main environment (CellRank, Palantir, scRL, LineageSim, scanpy)
conda create -y -p env/bench-main --file benchmark/stageb/install/main/conda-explicit.txt
grep -v "@ file:" benchmark/stageb/install/main/pip-freeze.txt > main-requirements.txt
env/bench-main/bin/python -I -m pip install --extra-index-url https://download.pytorch.org/whl/cpu -r main-requirements.txt

# 2. Environments of the methods that need their own
for e in moscot cospar via lineageot statot; do
  conda create -y -p env/bench-$e --file benchmark/stageb/install/$e/conda-explicit.txt
  grep -v "@ file:" benchmark/stageb/install/$e/pip-freeze.txt > $e-requirements.txt
  env/bench-$e/bin/python -I -m pip install -r $e-requirements.txt
done

# 3. R 4.6 with FateID and Slingshot (CRAN as of 2026-11-24, Bioconductor 3.23; versions in library_lock.tsv)
conda create -y -p env/bench-r-conda/include --file benchmark/stageb/install/r_include/conda-explicit.txt
PATH=$PWD/env/bench-r-conda/include/bin:/usr/local/bin:/usr/bin:/bin \
PKG_CONFIG_PATH=$PWD/env/bench-r-conda/include/lib/pkgconfig \
Rscript --vanilla benchmark/stageb/install/r_include/install.R 3

# 4. Public datasets (35 files, about 13 GB): download, then check
bash benchmark/data/fetch.sh fetch
bash benchmark/data/fetch.sh verify
```

`-I` keeps packages installed in your home folder (`~/.local`) out of the environments.

`via_outside` is VIA's environment with one more fix, used only for a run reported apart; build it as in step 2 if needed.

The five methods in `benchmark/stageb/entrants/` (FateCompass, PBA, PRESCIENT, STEMNET, WOT) were installed when they were first run, at gate 1b. Their lock files are in `benchmark/gate1b/<method>/`; each patch file there (for PBA, PRESCIENT and WOT) begins with its reason and the folder it applies to.

The datasets go to `~/Desktop/data/datasets/LineageTraced`, the folder the code reads. To keep them elsewhere, link that folder to yours before step 4:

```bash
mkdir -p ~/Desktop/data/datasets
ln -s /path/to/your/data ~/Desktop/data/datasets/LineageTraced
```

## Test on a small simulated dataset (a few minutes, after steps 0 and 1)

No download is needed. The simulator makes about 6,000 cells (7.5 MB) and records the exact fate probabilities of every cell; a method is run on them and compared with that truth.

```bash
# Make the dataset (under a minute)
env/matrix/bin/python -I benchmark/sims/wf_clones.py --seed 1001 --members base --visibility 0.39 --out sim_test --name wf

# Point the runners at it
D=$PWD/sim_test/wf
export BENCH_DATASET=sim BENCH_INPUTS_DIR=$D BENCH_INPUTS=$D BENCH_PARTITION=$D/partition.csv \
       BENCH_OUT=$PWD/sim_test/runs BENCH_RUN_DIR=$PWD/sim_test/runs

# Run CellRank, then compare it with the truth
env/bench-main/bin/python -I benchmark/stageb/include/cellrank/run.py
env/matrix/bin/python -I benchmark/sims/check_run.py $D sim_test/runs/cellrank
```

The last command prints `"cells": 5953, "with_estimate": 5953`, row sums of 1, `"brier_vs_truth": 0.1801` and `"brier_abundance_floor": 0.2544` (lower is better; the floor ignores the cell and uses only how many cells reach each fate).

Other methods run the same way, each in its own environment:

| Methods | Command |
|---|---|
| Palantir, scRL | `env/bench-main/bin/python -I benchmark/stageb/include/<method>/run.py` |
| StationaryOT, moscot | `env/bench-<statot or moscot>/bin/python -I benchmark/stageb/include/<method>/run.py` |
| Slingshot (R; output in `BENCH_OUT_DIR`) | `BENCH_OUT_DIR=$PWD/sim_test/runs/slingshot env PATH=$PWD/env/bench-r-conda/include/bin:/usr/bin:/bin Rscript --vanilla benchmark/stageb/include/slingshot/run.R` |
| FateCompass, PBA, WOT, STEMNET | the runners in `benchmark/stageb/entrants/`, in the environments of `benchmark/gate1b/<method>/` |

moscot, WOT and FateCompass give probabilities for only some cells (moscot: the cells of the first day). CoSpar and LineageOT need clones of a real dataset and are not run on simulations.

## Running the benchmark

The benchmark runs in stages. Each script starts with a comment that gives its command line and its outputs, which go to `results/benchmark/` (not part of this repository).

| Stage | Entry points | What it does |
|---|---|---|
| A | `benchmark/data/fetch.sh`, `benchmark/checks/` | Download the data; check the protocol's derivations numerically |
| Gate 1b | `benchmark/gate1b/structure_check.py` | Check each downloaded dataset against the inclusion rules |
| B | `benchmark/stageb/dryrun.sh`, `benchmark/stageb/run_capped.sh` | Run each method at its defaults on a discovery dataset, under the time and memory caps |
| C | `benchmark/stagec/native.sh`, `benchmark/stagec/dev_triplets.sh` | Development runs on the discovery data and the development simulations |
| D | `benchmark/staged/build_inputs.sh`, `run_real.sh`, `real.sh`, `sims.sh` | Inputs and runs on the confirmation data; the simulations |
| E | `benchmark/confirm/score.py`, `benchmark/confirm/decision.py` | Score the runs and decide the three claims |

## Data and results

`DATA_RECORD.md` gives the accession of every dataset; expression files are not stored here. The result tables of the study are on Figshare: [doi:10.6084/m9.figshare.35203654](https://doi.org/10.6084/m9.figshare.35203654).

## Declared interest

The author develops one of the methods, scRL. It enters as released (v2.0.0; [github.com/PeterPonyu/scRL](https://github.com/PeterPonyu/scRL), [doi:10.5281/zenodo.24485926](https://doi.org/10.5281/zenodo.24485926)) and is run by the same rules as every other method.

## Citation

Please cite the archived release: Fu Z. *scrl2-clonal-benchmark* v1.0.0. Zenodo, [doi:10.5281/zenodo.24773995](https://doi.org/10.5281/zenodo.24773995). GitHub's "Cite this repository" button gives the same entry.

## License

MIT. See [`LICENSE`](LICENSE).
