# scRL2 Clonal Fate-Probability Benchmark

Reproducible code, frozen protocols, independent verification scripts, vector figures, and LaTeX manuscript sources for:

> **Predicting sampled clonal output from single-cell snapshots of up to 12,000 cells with eleven fate-probability methods**  
> Zeyu Fu (ORCID: 0009-0001-8329-0108), Army Medical University

## Overview

Across five longitudinal lineage-traced cohorts capped at 12,000 cells, eight methods scored in every cohort show negative median Brier skill relative to the terminal-abundance baseline in four cohorts (and compatibility with abundance in cytokine); missing methods cannot reverse negative medians on larger snapshots (up to 65,075 cells) in three cohorts. Subsampling predictions change nearly threefold more on 2-D UMAP than on 50 principal components (`P = 1.2e-4`), none of six evaluable snapshot methods satisfies both simulation criteria for invariance to terminal thinning and sensitivity to progenitor propensity, and clone-held-out calibration improves forecasts within cohorts across most method-cohort pairs.

## Archives & DOIs

To keep this code repository compact and fast to clone, raw single-cell datasets (`*.h5ad`) and large precomputed result tables live outside Git:

- **GitHub (code, verification & LaTeX sources):** https://github.com/PeterPonyu/scrl2-clonal-benchmark
- **Zenodo (versioned code & interactive figure archive):** https://doi.org/10.5281/zenodo.24773995
- **Figshare (source data archive `scRL2-source-tables.zip` & workbook `Supplementary_Source_Data.xlsx`):** https://doi.org/10.6084/m9.figshare.35203654
- **scRL software (v2.0.0):** https://github.com/PeterPonyu/scRL (Zenodo: https://doi.org/10.5281/zenodo.24485926)

## Repository structure

- `benchmark/` — Benchmark harness, method adapters, simulation generators, scoring rules, post-hoc evaluations, and unit tests.
- `notes/benchmark/` — Frozen confirmation protocol (`PROTOCOL.md`, `PROTOCOL.sha256`), deviation ledger (`DEVIATIONS.md`), and external dataset eligibility records.
- `manuscript_benchmark/` — Manuscript text (`DRAFT_v1.md`), LaTeX sources (`latex/`), concise supplement builder (`build_supplement.py`, Notes `1–2`, `Figs S1–S3`, `Tables S1–S7`), numerical verifier (`verify_numbers.py`), standalone vector SVGs and interactive HTML viewer (`figures/*.svg`, `figures/scRL2-figures.html`, `latex/figures/Fig1_schematic.html`), and canonical LaTeX builder (`build_latex.py`).
- `DATA_RECORD.md` — Public accessions (GEO, Figshare, scLTdb) for all 16 single-cell cohorts.

## Quick verification

```sh
python3 manuscript_benchmark/verify_numbers.py
python3 manuscript_benchmark/build_latex.py
```

## License

Code is released under the MIT License (`LICENSE`).
