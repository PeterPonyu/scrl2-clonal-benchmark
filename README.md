# scRL2 Clonal Fate-Probability Benchmark

Code, protocols, analysis scripts, and LaTeX manuscript sources for:

> **Predicting sampled clonal output from single-cell snapshots of up to 12,000 cells with eleven fate-probability methods**  
> Zeyu Fu (ORCID: 0009-0001-8329-0108), Army Medical University

## Repository scope (code only)

To keep this code repository lightweight and reproducible, raw single-cell datasets (`*.h5ad`) and large precomputed result archives are **not** stored here:

- **GitHub (code & LaTeX sources):** https://github.com/PeterPonyu/scrl2-clonal-benchmark
- **Zenodo (archived code & analysis scripts):** https://doi.org/10.5281/zenodo.24773995
- **Figshare (source data, numerical result tables & supplementary workbook):** https://doi.org/10.6084/m9.figshare.35203654
- **scRL software (v2.0.0):** https://github.com/PeterPonyu/scRL (Zenodo: https://doi.org/10.5281/zenodo.24485926)

## Contents

- `benchmark/` — Benchmark harness, method entrants, simulation runners, scoring, and unit tests.
- `notes/benchmark/` — Frozen confirmation protocol (`PROTOCOL.md`, `PROTOCOL.sha256`), deviation ledger (`DEVIATIONS.md`), and external eligibility screens.
- `manuscript_benchmark/` — Manuscript text (`DRAFT_v1.md`), supplement generator (`build_supplement.py`), LaTeX sources (`latex/`), Figure 1 vector schematic (`latex/figures/Fig1_schematic.svg`, `Fig1_schematic.html`), and canonical LaTeX builder (`build_latex.py`).
- `DATA_RECORD.md` — Public accession list (GEO, Figshare, scLTdb) for all 16 benchmark datasets.

## License

Code is released under the MIT License (`LICENSE`).
