# Clonal Fate-Probability Benchmark

Code, locked protocol, verification scripts, figures, and LaTeX manuscript sources for:

> **Single-cell fate-probability methods rarely predict clonal output better than terminal-cell abundance**  
> Zeyu Fu (ORCID: 0009-0001-8329-0108), Army Medical University

## Summary

Eleven fate-probability methods were evaluated against sampled clonal output across sixteen public single-cell datasets and three simulators under a protocol locked before confirmation scoring (12,000-cell snapshots). Across the eight methods scored in all five eligible longitudinal cohorts, median noise-corrected Brier skill fell below a terminal-abundance baseline in four cohorts and was compatible with it in cytokine. Outside-snapshot outcomes and rank bounds on larger snapshots (up to 65,075 cells) kept medians negative on LSK, CREST, and cord blood. Under 90% subsampling, spread-scaled prediction changes were 2.8-fold larger on 2-D UMAP than on 50 principal components (`P = 1.2e-4`), and no evaluable snapshot method at default settings separated terminal thinning from progenitor propensity in simulation. Predictions nonetheless ranked cells by clonal output in 40 of 52 method-cohort pairs, and recalibration on labelled clones outperformed an equally trained clone constant in 39 pairs (14 with held-out intervals above zero).

## Repositories and archives

Raw single-cell expression files (`*.h5ad`) and full precomputed result archives are stored outside Git to keep this repository lightweight:

- GitHub (code, protocol, figures, and LaTeX sources): https://github.com/PeterPonyu/scrl2-clonal-benchmark
- Zenodo (archived code release): https://doi.org/10.5281/zenodo.24773995
- Figshare (`scRL2-source-tables.zip` and `Supplementary_Source_Data.xlsx`): https://doi.org/10.6084/m9.figshare.35203654
- Benchmarked `scRL` software (v2.0.0): https://github.com/PeterPonyu/scRL (https://doi.org/10.5281/zenodo.24485926)

## Layout

- `benchmark/`: Benchmark harness, method adapters, simulation generators, scoring code, post-hoc evaluations, and unit tests.
- `notes/benchmark/`: Locked protocol (`PROTOCOL.md`, `PROTOCOL.sha256`), deviation record (`DEVIATIONS.md`), and external dataset eligibility records.
- `manuscript_benchmark/`: LaTeX sources (`latex/`), supplement builder (`build_supplement.py`), numerical verifier (`verify_numbers.py`), figure SVGs and HTML viewer (`figures/`), and manuscript builder (`build_latex.py`).
- `DATA_RECORD.md`: Public accessions (GEO, Figshare, scLTdb) for all sixteen single-cell datasets.

## Verification and build

After unpacking `scRL2-source-tables.zip` (from Figshare) or running with the local `results/benchmark/` directory in place:

```sh
python3 manuscript_benchmark/verify_numbers.py
python3 manuscript_benchmark/build_latex.py
```

## License

MIT License (`LICENSE`).
