# Supplement to the scRL2 clonal benchmark

## Supplementary Note 1. Prespecified protocol and deviations

All confirmation rules were locked before confirmation scoring on 26 November. The protocol fixes cohort inclusion, the 25% reserved clone split, shared 12,000-cell inputs, noise-corrected Brier skill, simulator checks, and Holm adjustment across the three formal claims. Two minor implementation deviations left all hypotheses, rules, and primary cohorts unchanged; full records live in `Protocol/` inside `scRL2-source-tables.zip`.

## Supplementary Note 2. Post hoc and sensitivity analyses

All post hoc evaluations—the common-eight summary, clone-mean constant, equal-training LineageOT comparison, forecast horizons, matched larger snapshots, rank bounds, clone-held-out calibration, and 2-D PCA/20-draw embedding checks—used analysed clones or simulations outside the reserved quarter. They are descriptive sensitivities and do not alter the locked claim tests.

## Supplementary figures

| Figure | Scope | Provenance file (in archive) |
|---|---|---|
| S1 | Per-method 95% intervals at 12,000 cells, matched-versus-native preprocessing, and clone-depth sensitivity (≥2 vs ≥5 descendants). | `manuscript_benchmark/figures/FigS1_accuracy_sensitivities.provenance.tsv` |
| S2 | Scaled probability changes across all eight perturbations, eleven cohorts, and evaluable methods. | `manuscript_benchmark/figures/FigS2_perturbation_heatmaps.provenance.tsv` |
| S3 | Commitment-timing simulation seeds (D and E) and cytokine paired-medium response slopes and coverage. | `manuscript_benchmark/figures/FigS3_commitment_cytokine_detail.provenance.tsv` |

Complete vector SVGs for Figures 1–6 and S1–S3 are bundled in the self-contained HTML viewer `scRL2-figures.html` (GitHub and Zenodo code archive).

### Figure S1. Per-method 95% intervals at 12,000 cells, matched-versus-native preprocessing, and clone-depth sensitivity (≥2 vs ≥5 descendants).

![Figure S1](figures/FigS1_accuracy_sensitivities.png)

### Figure S2. Scaled probability changes across all eight perturbations, eleven cohorts, and evaluable methods.

![Figure S2](figures/FigS2_perturbation_heatmaps.png)

### Figure S3. Commitment-timing simulation seeds (D and E) and cytokine paired-medium response slopes and coverage.

![Figure S3](figures/FigS3_commitment_cytokine_detail.png)

## Supplementary Table S1. Candidate tools excluded before scoring

Twelve public methods failed the fixed installation or resource screen prior to confirmation scoring (`S1/results/benchmark/confirm/tables/T14.tsv`). Included tools appear in main Table 2.

| Tool | Stage stopped | Recorded reason |
| --- | --- | --- |
| VIA 0.2.4 | run, after three install attempts | fails to run: it passes a Python `zip` to a scipy constructor that rejects it since scipy 1.13.0, before VIA's release |
| FateID 0.2.2 | run, at the 30-minute cap | over 30 minutes at its default of five trees per feature |
| URD 1.1.1 | run, at the 30-minute cap | over 30 minutes |
| MultistageOT | run, at the 32 GB cap | over 32 GB |
| MARGARET | install, within the effort | does not install within the effort: its builds need an executable stack that the system refuses |
| scDiffEq 1.1.5 | run, at the 30-minute cap | over 30 minutes |
| CoSpar 0.6.0 as a reference | run, at the 30-minute cap (install attempt 2) | over 30 minutes |
| LIFT | not installed | no release or declared requirements |
| MuTrans and STT | Assessed on paper and excluded by the inclusion rule | membership of attractors, not fates |
| GPfates | Assessed on paper and excluded by the inclusion rule | assignment to pseudotime trends, not fates; unmaintained dependencies |
| TIGON, MIOFlow, TrajectoryNet and scNODE | Assessed on paper and excluded by the inclusion rule | deterministic: each cell gets one end, not shares |
| DestinyNet and Deep Lineage | assessed as references and not installed | which use clone labels, were assessed as references and not installed (reasons in the entrant table) |

## Supplementary Table S2. Cohort median skill across method panels and larger snapshots

Panel medians compare Common-8, All-available, and ≥90%-coverage sets at 12,000 cells (2,000 paired clone resamples). Full four-arm per-method tables (`T1.tsv`–`T4.tsv`, `T11.tsv`) and per-method size rows (`S-sizes.tsv`) are archived in `scRL2-source-tables.zip` on Figshare and plotted in main Figs 2–3.

| Cohort (12k cap) | Common-8 median [95% CI] | All available: median [95% CI] | ≥90% cov.: median |
| --- | --- | --- | --- |
| Cytokine (C2) | +0.014 [−0.055, +0.078] | 11: −0.086 [−0.126, −0.014] | 10: −0.041 |
| CellTag LSK (C3) | −0.475 [−0.741, −0.266] | 11: −0.557 [−0.976, −0.331] | 10: −0.547 |
| CellTag iEP (C4) | −0.266 [−0.418, −0.078] | 11: −0.115 [−0.298, −0.032] | 10: −0.088 |
| CREST (C5) | −1.107 [−1.298, −0.967] | 8: −1.107 [−1.298, −0.967] | 7: −0.479 |
| Cord blood (C8) | −0.488 [−0.605, −0.236] | 11: −0.306 [−0.471, −0.204] | 10: −0.296 |

Dropping any single available method kept every cohort median negative; placing the three missing CREST methods at extreme ranks bounded CREST’s 11-method median between −1.986 and −0.409.

| Larger snapshot | Cells | Paired | Cap median | Larger median | Eight-method rank bounds | 95% UL on UB |
| --- | --- | --- | --- | --- | --- | --- |
| Cytokine (C2) | 49,116 | 6/8 | −0.031 | −0.031 | −0.102 to +0.050 | +0.102 |
| Cytokine (C2) | 65,075 | 4/8 | −0.031 | −0.002 | Unbounded | — |
| CellTag LSK (C3) | 49,116 | 5/8 | −0.557 | −0.751 | −1.796 to −0.387 | −0.231 |
| CREST (C5) | 47,893 | 6/8 | −1.860 | −1.745 | −2.055 to −1.466 | −1.322 |
| Cord blood (C8) | 24,885 | 6/8 | −0.719 | −0.539 | −0.892 to −0.363 | −0.147 |

Rank bounds place all missing common-8 methods worst then best; the last column gives the one-sided 95% clone-bootstrap upper limit on the best-case bound (2,000 draws). CellTag iEP has no larger matched snapshot.

## Supplementary Table S3. Claim verdicts and study-level embedding sensitivity

Across the three Holm-adjusted protocol claims: (1) 90% subsampling increased scaled change 2.8-fold on 2-D UMAP versus 50 PCs (mean L = 1.04, 95% CI 0.77–1.30; Holm P = 1.2×10⁻⁴); (2) commitment timing was unresolved because the early clone reference failed the simulation check (7/30 usable seeds); (3) 0 of 6 snapshot methods satisfied both simulator criteria (Holm P = 1.2×10⁻⁴). Weighting the six studies equally gives fold change 2.87 (95% t interval 2.11–3.90, df = 5).

| Study source | Mean log ratio (L) | Fold change (exp L) | Fold change without study |
| --- | --- | --- | --- |
| Weinreb (C2) | 0.603 | 1.83 | 3.14 |
| Jindal (C3, C4) | 0.930 | 2.54 | 2.94 |
| Gao & Barile (C8) | 1.266 | 3.55 | 2.75 |
| Setty (T1) | 0.921 | 2.51 | 2.95 |
| Strunz (T4) | 1.416 | 4.12 | 2.67 |
| Poscablo (T5) | 1.188 | 3.28 | 2.79 |

## Supplementary Table S4. Equal-training LineageOT comparator, forecast horizons, and output flags

LineageOT and an equal-training 15-kNN model were fitted on identical development clones and evaluated on the remaining non-reserved test clones. Across all 12k-cap runs, 22 had row sums differing from one and four PBA runs contained negative values; FateCompass covered 6% of scored cells on cytokine.

| Cohort | Train clones | Test clones | LineageOT | Equal-train kNN | LineageOT − equal kNN [95% CI] | Cross-fit kNN |
| --- | --- | --- | --- | --- | --- | --- |
| Cytokine (C2) | 324 | 298 | +0.190 | +0.388 | −0.198 [−0.250, −0.148] | +0.390 |
| CellTag LSK (C3) | 160 | 177 | −0.126 | +0.141 | −0.267 [−0.383, −0.166] | +0.175 |
| CellTag iEP (C4) | 123 | 117 | −0.224 | +0.571 | −0.795 [−1.060, −0.534] | +0.561 |
| CREST (C5) | 192 | 198 | +0.035 | +0.271 | −0.236 [−0.303, −0.170] | +0.254 |
| Cord blood (C8) | 32 | 34 | −0.181 | +0.630 | −0.811 [−1.210, −0.344] | +0.786 |

| moscot horizon comparison | Paired clones | Pooled skill | Last-time skill | Gain [95% CI] |
| --- | --- | --- | --- | --- |
| Cytokine (C2) | 457 | −0.788 | −0.748 | +0.040 [+0.005, +0.074] |
| CellTag iEP (C4) | 171 | −0.618 | −0.521 | +0.097 [+0.031, +0.175] |
| Cord blood (C8) | 49 | −0.829 | −0.826 | +0.002 [−0.024, +0.028] |

## Supplementary Table S5. Worked cytokine example and clone-held-out calibration

Each cytokine medium uses its own snapshot, abundance floor, and five-fold clone constant. Epo (47 clones) and SCF (33 clones) fell below the 50-clone minimum; full per-method values live in `S9/results/benchmark/beside/round2/cytokine/table.tsv`.

| Medium | Cells / clones | Neu obs. -> CellRank (floor) | CellRank skill [95% CI] | Clone constant [95% CI] | Slope |
| --- | --- | --- | --- | --- | --- |
| full cocktail | 292 / 203 | 0.158 -> 0.155 (floor 0.174) | −0.214 [−0.327, −0.110] | +0.044 [+0.007, +0.087] | 0.603 |
| G-csf | 211 / 142 | 0.540 -> 0.392 (floor 0.429) | +0.066 [−0.074, +0.204] | +0.031 [−0.008, +0.077] | 0.665 |
| M-csf | 391 / 241 | 0.031 -> 0.305 (floor 0.101) | −2.426 [−3.548, −1.630] | +0.332 [+0.178, +0.545] | 0.223 |

Calibration mixes each method’s prediction linearly toward the training clones’ mean composition to minimise raw Brier error (`S11/reviews/round3_2026_12_02/calibration.json`). Overall, 50/52 pairs beat the uncalibrated prediction, 39/52 beat the clone constant (33 across all 21 fold assignments), 8 tied, and 5 worsened. Replacing covered forecasts with training-fold mean forecasts beat that control in 40/52 pairs (seed 0) and 39/52 on all assignments.

| Cohort | Pairs | Beat raw | Beat constant | Tied | Median gain over constant | Beat on all 21 splits |
| --- | --- | --- | --- | --- | --- | --- |
| Cytokine (C2) | 11 | 11 | 10 | 1 | 0.05332 | 10 |
| CellTag LSK (C3) | 11 | 11 | 9 | 2 | 0.00339 | 7 |
| CellTag iEP (C4) | 11 | 11 | 8 | 2 | 0.04734 | 8 |
| CREST (C5) | 8 | 8 | 5 | 2 | 0.00002 | 2 |
| Cord blood (C8) | 11 | 9 | 7 | 1 | 0.00775 | 6 |

## Supplementary Table S6. Settings range, perturbation medians, and 12k resource summary

Isolated 12,000-cell median wall time (s) and max peak memory (GiB) come from `T13.tsv`; settings skill ranges come from `T10.tsv`; cohort perturbation medians come from `T5.tsv`.

| Method | 12k runs | Time (s) | Max GiB | Settings skill range (C2/C3/C5) | Environment |
| --- | --- | --- | --- | --- | --- |
| CellRank | 18 | 11.4 | 3.11 | 0.262 / 0.298 / 0.231 | env/bench-main |
| Palantir | 39 | 18.9 | 2.31 | 0.748 / 2.97 / — | env/bench-main |
| PBA | 22 | 278.8 | 28.31 | 0.312 / 0.0128 / 0.294 | env/bench-pba |
| FateCompass | 22 | 67.8 | 1.02 | 0.0708 / 0.446 / — | env/bench-fatecompass |
| StationaryOT | 22 | 27.3 | 5.99 | 0.544 / 0.661 / 0.0191 | env/bench-statot |
| STEMNET | 20 | 188.9 | 10.95 | 0.0983 / 0.134 / 0.426 | env/bench-r-conda/stemnet |
| Slingshot | 9 | 242.8 | 1.01 | 0 / 0 / — | env/bench-r-conda/include |
| scRL | 21 | 46.6 | 5.50 | 0.136 / 0.526 / 0 | env/bench-main |
| moscot | 7 | 43.6 | 1.41 | 1.64 / 2.27 / 1.73 | env/bench-moscot |
| Waddington-OT | 7 | 14.9 | 2.02 | 0.136 / 0.678 / 0.0494 | env/bench-wot |
| PRESCIENT | 7 | 257.5 | 3.08 | 0.244 / 0.492 / 0.24 | env/bench-prescient |

| Perturbation (all-method median) | C2 | C3 | C4 | C5 | C8 |
| --- | --- | --- | --- | --- | --- |
| UMAP seeds @umap2 | 0.278 | 0.243 | 3.65 | 2.19 | 0.513 |
| keep 0.5 @pca | 0.37 | 0.427 | 0.597 | 0.794 | 0.53 |
| keep 0.9 @pca | 0.274 | 0.205 | 0.266 | 0.451 | 0.44 |
| keep 0.9 @umap2 | 0.446 | 0.575 | 0.822 | 2.61 | 1.57 |
| keep 0.9 @umap3 | 0.562 | 0.482 | 1.28 | 2.11 | 0.854 |
| method seeds | 0.321 | 0.0776 | 0.616 | 0.23 | 0.45 |
| pseudotime_palantir | 0.994 | 0.731 | 0.764 | 18.7 | 0.857 |
| root | 0.75 | 0.0576 | 0.734 | 1.69 | 1.7 |

## Supplementary Table S7. Source-data archive index (`scRL2-source-tables.zip`)

All raw multi-page tables, frozen protocol logs, and exact figure-panel values are archived inside `scRL2-source-tables.zip` (embedded in this PDF and deposited on Figshare with `Supplementary_Source_Data.xlsx` at [doi:10.6084/m9.figshare.35203654](https://doi.org/10.6084/m9.figshare.35203654)) alongside SHA-256 checksums in `CONTENTS.tsv`.

| Archive folder | Contents archived for source verification | Corresponding figure or table |
| --- | --- | --- |
| `S1/`, `S5/`, `S6/` | Excluded tool screen (`T14.tsv`), full settings grid (`T10.tsv`), per-run runtime/memory logs (`T13*.tsv`) | Table S1, Table S6, Fig. 6a–b |
| `S2/` | Full 12-cohort × 11-method matched & native accuracy tables (`T1–T4.tsv`, `T11.tsv`) | Fig. 2a, Fig. S1a–c, Table S2 |
| `S3/` | Full perturbation shifts by method and dataset (`T5.tsv`, `T5b.tsv`) | Fig. 4a–d, Fig. S2, Table S6 |
| `S4/` | Per-draw embedding, timing & simulation claims (`T6–T9*.tsv`, `decision.json`) | Fig. 4c, Fig. 5a–d, Table S3 |
| `S7/`, `S8/`, `S9/` | LineageOT, horizons, validity flags, 40+ matched-size rows (`S-sizes.tsv`), and full cytokine `table.tsv` | Fig. 3a–b, Fig. 6c–d, Tables S2–S5 |
| `S10/`, `S11/` | Sensitivity panel medians (`median_sensitivity.json`), rank bounds (`size_medians.json`), 21-split `calibration.json` | Fig. 2b, Fig. 3b–c, Tables S2, S5 |
| `Protocol/`, `Provenance/` | Locked `PROTOCOL.md`, `DEVIATIONS.md`, post hoc plans, and mark-level `*.provenance.tsv` for Figs 2–6 & S1–S3 | Note 1–2, Figs 2–6, S1–S3 |

## Reproduction

Run the commands below from the repository root (`scrl2-clonal-benchmark`) to verify byte-identical reproduction of `SUPPLEMENT.md`, the review JSONs, and `scRL2-source-tables.zip`:

```sh
python3 manuscript_benchmark/verify_numbers.py
python3 manuscript_benchmark/build_supplement.py > /tmp/scrl2-supplement.md && cmp manuscript_benchmark/SUPPLEMENT.md /tmp/scrl2-supplement.md
python3 manuscript_benchmark/build_supplement.py --companion /tmp/scRL2-source-tables.zip
python3 manuscript_benchmark/build_latex.py
```
