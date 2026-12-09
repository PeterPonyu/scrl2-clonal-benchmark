# Clonal Fate-Probability Benchmark

Benchmark harness, method adapters, simulation code, and evaluation protocol for:

> **Single-cell fate-probability methods rarely predict clonal output better than terminal-cell abundance**  
> Zeyu Fu (ORCID: 0009-0001-8329-0108), Army Medical University

## Summary

Eleven fate-probability methods were evaluated against sampled clonal output across sixteen public single-cell datasets and three simulators under a protocol locked before confirmation scoring (12,000-cell snapshots). Under the prespecified all-available rule, median noise-corrected Brier skill fell below a terminal-abundance baseline in all five eligible longitudinal cohorts (−0.086 to −1.107; all 95% intervals below zero) and across all 25 cohort–background draws; in post hoc common-eight and common-nine panels, four cohorts stayed below abundance and cytokine was compatible with it (+0.014, −0.055 to +0.078). Outside-snapshot outcomes and rank bounds on larger snapshots kept medians negative on LSK, CREST, and cord blood. Under 90% subsampling, spread-scaled prediction changes were 2.8-fold larger on 2-D UMAP than on 50 principal components (`P = 3.99e-5`, Holm `1.20e-4`), and no evaluable snapshot method at default settings separated terminal thinning from progenitor propensity in simulation (`P = 4.03e-5`, Holm `1.20e-4`). Predictions nonetheless ranked cells by clonal output in 37 of 45 fully covered method–cohort pairs (40 of 52 overall), and recalibration on labelled clones outperformed an equally trained clone constant in 39 pairs (14 with held-out intervals above zero).

## Repositories and archives

Raw single-cell expression files (`*.h5ad`) and processed result tables are stored outside Git:

- GitHub (benchmark software and protocol): https://github.com/PeterPonyu/scrl2-clonal-benchmark
- Zenodo (archived software release): https://doi.org/10.5281/zenodo.24773995
- Figshare (processed result tables `Supplementary_Source_Data.xlsx` and `scRL2-source-tables.zip`): https://doi.org/10.6084/m9.figshare.35203654
- Benchmarked `scRL` software (v2.0.0): https://github.com/PeterPonyu/scRL (https://doi.org/10.5281/zenodo.24485926)

## Layout

- `benchmark/`: Benchmark harness, method adapters, simulation generators, scoring code, extended evaluations, and unit tests.
- `notes/benchmark/`: Evaluation protocol (`PROTOCOL.md`, `PROTOCOL.sha256`), logged protocol deviations (`DEVIATIONS.md`), and candidate method screen (`TOOLS_NOT_ENTERED.tsv`).
- `DATA_RECORD.md`: Public accessions (GEO, Figshare, scLTdb) for all sixteen single-cell datasets.

## License

MIT License (`LICENSE`).
