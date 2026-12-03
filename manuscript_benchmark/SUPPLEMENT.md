# Supplement to the scRL2 clonal benchmark

## Supplementary Note 1. Prespecified analysis

The protocol specifies cohort eligibility, reserved clones, preprocessing, scores, simulator checks and the three decision rules. The deviation record dates changes relative to scoring. [Protocol](../notes/benchmark/PROTOCOL.md) · [Deviations](../notes/benchmark/DEVIATIONS.md) · [Decision record](../results/benchmark/confirm/decision.json)

## Supplementary Note 2. Post hoc analyses

The additional references, horizons, cost and size studies, matched embedding draws and state-only controls use the analysed clones or simulations. Tables S9–S11 report the worked example and within-cohort sensitivity analyses. The reserved quarter of clones was excluded before selection of the LineageOT training half, median estimation and the calibration folds. [First additions](../notes/benchmark/BESIDE_2026-12-01.md) · [Second additions](../notes/benchmark/BESIDE_ROUND2_2026-12-01.md)

## Supplementary figures

| Figure | Reading | Figure and mark-level provenance |
|---|---|---|
| S1 | Embedding sensitivity. (a) Two-dimensional PCA and UMAP on the same subsamples relative to 50 components. (b) Ten versus twenty draws. | [Figure](../results/benchmark/beside/report/F2b.pdf) · [Marks](../results/benchmark/beside/report/F2b.provenance.tsv) |
| S2 | Cytokine. (a) Paired response slopes. Dotted ends indicate unbounded intervals. (b–e) Per-medium coverage, skill, calibration slope and differences between predicted and observed shares. Grey media fell below the clone minimum. | [Figure](../results/benchmark/beside/round2/cytokine/F-cytokine.pdf) · [Marks](../results/benchmark/beside/round2/cytokine/F-cytokine.provenance.tsv) |
| S3 | Commitment timing. Matched and native estimates of D and E appear above the simulation results. Crosses indicate undefined seeds. The early reference failed the simulation check. | [Figure](../results/benchmark/confirm/figures/F3.pdf) · [Marks](../results/benchmark/confirm/figures/F3.provenance.tsv) |
| S4 | Sources of instability. The heat map gives scaled changes by perturbation, cohort and entrant. | [Figure](../results/benchmark/confirm/figures/F5.pdf) · [Marks](../results/benchmark/confirm/figures/F5.provenance.tsv) |
| S5 | Computational cost. Elapsed time and peak memory by cell count. Crosses indicate unsuccessful attempts. Colour gives the recorded isolation status. | [Figure](../results/benchmark/confirm/figures/F6.pdf) · [Marks](../results/benchmark/confirm/figures/F6.provenance.tsv) |
| S6 | Snapshot size. Open and filled points compare 12,000 cells with a larger snapshot on the same scored cells and fates. Rings indicate coverage below half. Crosses indicate missing scores. | [Figure](../results/benchmark/beside/report/FS-sizes.pdf) · [Marks](../results/benchmark/beside/report/FS-sizes.provenance.tsv) |

The review copy includes Figures S1–S6. The numbered tables below contain the data needed to read each comparison. The full source columns and rows, protocols and mark provenance accompany the review PDF in an attached ZIP. Its contents index gives every file’s size and SHA-256 hash.


### Figure S1. Two-dimensional PCA, UMAP and the effect of additional draws.

![Figure S1](../results/benchmark/beside/report/F2b.png)

### Figure S2. Cytokine responses and calibration within each medium.

![Figure S2](../results/benchmark/beside/round2/cytokine/F-cytokine.png)

### Figure S3. Commitment timing and its simulation check.

![Figure S3](../results/benchmark/confirm/figures/F3.png)

### Figure S4. Scaled changes under each perturbation.

![Figure S4](../results/benchmark/confirm/figures/F5.png)

### Figure S5. Wall time and memory across the tested sizes.

![Figure S5](../results/benchmark/confirm/figures/F6.png)

### Figure S6. Paired skill at the benchmark cap and larger sizes.

![Figure S6](../results/benchmark/beside/report/FS-sizes.png)

## Supplementary Table S1. Method eligibility

Twelve exclusion entries from the method screen. The eleven included entrants appear in main Table 2.

| Tool | Stage | Recorded reason |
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

## Supplementary Table S2. Accuracy of the eleven entrants

Corrected skill relative to abundance. The reviewed columns below give every entrant for the five eligible longitudinal cohorts at both clone-depth minima. Seven entrants had separate native runs. A dash means the scorer returned no skill. The companion includes all cohorts, intervals, coverage and reference rows, including same-harvest results.

### Matched inputs, two descendants

| Method | C2 | C3 | C4 | C5 | C8 |
| --- | --- | --- | --- | --- | --- |
| CellRank | -0.0863 | -0.537 | -0.417 | -0.479 | -0.67 |
| Palantir | -0.675 | -2.64 | -0.0611 | — | 0.428 |
| PBA | 0.00351 | -0.228 | -1.14 | -0.409 | 0.547 |
| FateCompass | -0.0875 | -1.12 | -0.6 | — | -0.958 |
| StationaryOT | 0.109 | -0.346 | 0.205 | 0.0258 | 0.443 |
| STEMNET | 0.0235 | -0.109 | 0.525 | -1.99 | -1.32 |
| Slingshot | -0.612 | -2.09 | -0.00697 | — | -0.286 |
| scRL | 0.0996 | -0.687 | 0.397 | -2.98 | -1.48 |
| moscot | -0.62 | -2.22 | -0.623 | -1.73 | -0.768 |
| Waddington-OT | 0.169 | -0.412 | -0.115 | 0.0308 | -0.306 |
| PRESCIENT | -0.316 | -0.557 | -0.441 | -2.58 | 0.07 |

### Matched inputs, five descendants

| Method | C2 | C3 | C4 | C5 | C8 |
| --- | --- | --- | --- | --- | --- |
| CellRank | -0.061 | -1.28 | -0.545 | -0.546 | -1.03 |
| Palantir | -0.718 | -4.56 | -0.294 | — | 0.334 |
| PBA | 0.105 | -0.155 | -1.09 | -0.538 | 0.367 |
| FateCompass | -0.0918 | -1.65 | -0.655 | — | -1.15 |
| StationaryOT | 0.148 | -0.767 | 0.145 | 0.073 | 0.285 |
| STEMNET | 0.0333 | -0.449 | 0.51 | -2.5 | -1.42 |
| Slingshot | -0.641 | -3.68 | -0.00466 | — | -0.219 |
| scRL | 0.0862 | -1.39 | 0.389 | -3.41 | -1.55 |
| moscot | -0.648 | -3.81 | -1.09 | -2.11 | -0.737 |
| Waddington-OT | 0.164 | -0.821 | -0.317 | 0.0682 | -0.337 |
| PRESCIENT | -0.288 | -1.17 | -0.695 | -3.39 | -0.0911 |

### Distinct native workflows, two descendants

Slingshot, moscot, Waddington-OT and PRESCIENT used the same inputs in both arms and were run once. Their values are in the matched table.

| Method | C2 | C3 | C4 | C5 | C8 |
| --- | --- | --- | --- | --- | --- |
| CellRank | -0.119 | -0.284 | -0.406 | -0.384 | -0.946 |
| Palantir | -1.14 | -2.4 | -0.431 | -0.627 | -0.386 |
| PBA | -0.879 | -0.457 | -0.581 | -0.0104 | -0.183 |
| FateCompass | -0.241 | -0.599 | -0.621 | — | -1.44 |
| StationaryOT | 0.127 | -0.377 | 0.104 | 0.0154 | 0.471 |
| STEMNET | -0.121 | -0.15 | 0.511 | -1.23 | -1.08 |
| scRL | -1 | -1.15 | -2.09 | -2.98 | -0.544 |

### Distinct native workflows, five descendants

| Method | C2 | C3 | C4 | C5 | C8 |
| --- | --- | --- | --- | --- | --- |
| CellRank | -0.0997 | -0.753 | -0.538 | -0.433 | -1.34 |
| Palantir | -1.18 | -4.25 | -0.565 | -1.02 | -0.408 |
| PBA | -0.869 | -0.607 | -0.476 | -0.0193 | -0.246 |
| FateCompass | -0.262 | -0.986 | -0.681 | — | -1.42 |
| StationaryOT | 0.146 | -0.823 | 0.0541 | 0.06 | 0.378 |
| STEMNET | -0.138 | -0.521 | 0.484 | -1.5 | -1.16 |
| scRL | -1.11 | -2.02 | -1.85 | -3.41 | -0.333 |

## Supplementary Table S3. Stability by perturbation

Median scaled change across entrants for each longitudinal cohort. Higher values mean a larger change in the prediction. An unreported median is shown as a dash.

| Perturbation | C2 | C3 | C4 | C5 | C8 |
| --- | --- | --- | --- | --- | --- |
| UMAP seeds @umap2 | 0.278 | 0.243 | 3.65 | 2.19 | 0.513 |
| keep 0.5 @pca | 0.37 | 0.427 | 0.597 | 0.794 | 0.53 |
| keep 0.9 @pca | 0.274 | 0.205 | 0.266 | 0.451 | 0.44 |
| keep 0.9 @umap2 | 0.446 | 0.575 | 0.822 | 2.61 | 1.57 |
| keep 0.9 @umap3 | 0.562 | 0.482 | 1.28 | 2.11 | 0.854 |
| method seeds | 0.321 | 0.0776 | 0.616 | 0.23 | 0.45 |
| pseudotime_palantir | 0.994 | 0.731 | 0.764 | 18.7 | 0.857 |
| root | 0.75 | 0.0576 | 0.734 | 1.69 | 1.7 |

## Supplementary Table S4. Decisions and study-level embedding sensitivity

The locked three-claim family used Holm adjustment. The seven-cohort embedding effect was 2.8-fold (95% interval 2.2–3.7). Commitment timing had no verdict because the early reference failed the simulation requirement. None of six evaluable snapshot methods met both simulation criteria for abundance and propensity. Embedding and the simulation result each had adjusted P = 1.2 × 10⁻⁴. The source-by-source table averages the eligible log ratios within studies. The last column gives the geometric mean across the five remaining studies. The two Jindal cohorts contribute one study mean.

| Study source | Mean log ratio | Fold change | Fold change with study omitted |
| --- | --- | --- | --- |
| Weinreb (C2) | 0.603 | 1.83 | 3.14 |
| Jindal (C3 and C4) | 0.930 | 2.54 | 2.94 |
| Gao and Barile (C8) | 1.266 | 3.55 | 2.75 |
| Setty (T1) | 0.921 | 2.51 | 2.95 |
| Strunz (T4) | 1.416 | 4.12 | 2.67 |
| Poscablo (T5) | 1.188 | 3.28 | 2.79 |

The six equally weighted sources give a fold change of 2.87 (two-sided 95% t interval 2.11–3.90, df = 5). Study omissions assess sensitivity to each source. The machine-readable S4 records supply the per-cohort, per-entrant, per-generator and per-seed estimates.

## Supplementary Table S5. Settings sensitivity

Range of skill across the tested settings on each confirmation cohort with a grid. Tuning was performed on development data. A dash means that no tested setting returned a skill. The complete grid includes the settings, scores and run outcomes.

| Entrant | C2 range | C3 range | C5 range |
| --- | --- | --- | --- |
| CellRank | 0.262 | 0.298 | 0.231 |
| Palantir | 0.748 | 2.97 | — |
| PBA | 0.312 | 0.0128 | 0.294 |
| FateCompass | 0.0708 | 0.446 | — |
| StationaryOT | 0.544 | 0.661 | 0.0191 |
| STEMNET | 0.0983 | 0.134 | 0.426 |
| Slingshot | 0 | 0 | — |
| scRL | 0.136 | 0.526 | 0 |
| moscot | 1.64 | 2.27 | 1.73 |
| Waddington-OT | 0.136 | 0.678 | 0.0494 |
| PRESCIENT | 0.244 | 0.492 | 0.24 |

## Supplementary Table S6. Cost and environments

Isolated, finished runs at exactly 12,000 cells, pooled across input arms and recorded remedies in the default-run series. Time is median wall-clock seconds. Here the peak is the largest recorded process RSS in GiB across the included runs. Failed, shared and larger runs retain their individual receipts in the companion.

| Method | Isolated runs | Median time, s | Max RSS, GiB | Environment |
| --- | --- | --- | --- | --- |
| CellRank | 18 | 11.4 | 3.11 | env/bench-main |
| Palantir | 39 | 18.9 | 2.31 | env/bench-main |
| PBA | 22 | 278.8 | 28.31 | env/bench-pba |
| FateCompass | 22 | 67.8 | 1.02 | env/bench-fatecompass |
| StationaryOT | 22 | 27.3 | 5.99 | env/bench-statot |
| STEMNET | 20 | 188.9 | 10.95 | env/bench-r-conda/stemnet |
| Slingshot | 9 | 242.8 | 1.01 | env/bench-r-conda/include |
| scRL | 21 | 46.6 | 5.50 | env/bench-main |
| moscot | 7 | 43.6 | 1.41 | env/bench-moscot |
| Waddington-OT | 7 | 14.9 | 2.02 | env/bench-wot |
| PRESCIENT | 7 | 257.5 | 3.08 | env/bench-prescient |

## Supplementary Table S7. Fair comparator and forecast horizon

All three estimates below use identical test cells within each cohort. The green star in main Figure 1 represents kNN trained on the same clones as LineageOT. The final column restricts the original cross-fitted reference to these test cells.

| Cohort | Train clones | Test clones | LineageOT | Equal-training kNN | Paired difference [95%] | Cross-fitted kNN |
| --- | --- | --- | --- | --- | --- | --- |
| C2 | 324 | 298 | +0.190 | +0.388 | −0.198 [−0.250, −0.148] | +0.390 |
| C3 | 160 | 177 | −0.126 | +0.141 | −0.267 [−0.383, −0.166] | +0.175 |
| C4 | 123 | 117 | −0.224 | +0.571 | −0.795 [−1.060, −0.534] | +0.561 |
| C5 | 192 | 198 | +0.035 | +0.271 | −0.236 [−0.303, −0.170] | +0.254 |
| C8 | 32 | 34 | −0.181 | +0.630 | −0.811 [−1.210, −0.344] | +0.786 |

For moscot the pooled and last-time targets use the same clones within each row.

| Cohort | Paired clones | Pooled skill | Last time | Gain [95%] |
| --- | --- | --- | --- | --- |
| C2 | 457 | −0.788 | −0.748 | +0.040 [+0.005, +0.074] |
| C4 | 171 | −0.618 | −0.521 | +0.097 [+0.031, +0.175] |
| C8 | 49 | −0.829 | −0.826 | +0.002 [−0.024, +0.028] |

Across reported runs, 22 had probability rows whose sums differed from one and four PBA runs had negative entries. Their individual flags, coverage and baseline comparisons are in S7.

## Supplementary Table S8. Matched size comparisons

**Eight-method panel.** For each size pair, the two medians use only the methods that returned a score at both sizes. The target panel comprises the same eight methods as main Table 3. Its bounds average ranks four and five after placing every missing larger-size score first at the bottom, then at the top. A wholly missing method occupies an unknown rank. A missing cell prediction within a scorable method receives its abundance baseline under the original scoring rule.

| Cohort | Larger cells | Paired methods | Paired median at cap | Paired median at size | Eight-method rank bounds | Upper bound, 95% limit |
| --- | --- | --- | --- | --- | --- | --- |
| C2 | 49,116 | 6/8 | −0.031 | −0.031 | −0.102 to +0.050 | +0.102 |
| C2 | 65,075 | 4/8 | −0.031 | −0.002 | −∞ to +∞ | — |
| C3 | 49,116 | 5/8 | −0.557 | −0.751 | −1.796 to −0.387 | −0.231 |
| C5 | 47,893 | 6/8 | −1.860 | −1.745 | −2.055 to −1.466 | −1.322 |
| C8 | 24,885 | 6/8 | −0.719 | −0.539 | −0.892 to −0.363 | −0.147 |

Rank bounds describe missing scores at the observed point estimates. For the last column we resampled clones 2,000 times within each cohort, carrying the same draws through every available method and the common denominator. The entry is the one-sided 95th percentile of the upper rank bound, conditional on the snapshots and methods available in that comparison. It is pointwise. With four of eight methods missing in full-size C2, ranks alone give no finite endpoint. C4 (iEP) has no matched larger-size record. The two C2 rows use the same scored clones. [Panel membership, missing methods and full-precision bounds](reviews/round3_2026_12_02/size_medians.json)

**Individual methods.** Each row compares the same scored cells and capped fates. Blank scores denote unavailable estimates. The source files give run status, cell coverage and changes in fate support.

| Cohort | Larger cell count | Method | Capped skill | Larger skill | Paired gain | 95% interval |
| --- | --- | --- | --- | --- | --- | --- |
| C2 | 49,116 | CellRank | -0.0863 | 0.0242 | 0.111 | 0.0893 to 0.133 |
| C2 | 49,116 | Palantir | -0.679 | -0.573 | 0.106 | 0.0515 to 0.161 |
| C2 | 49,116 | PBA | 0.00351 | — | — | — |
| C2 | 49,116 | FateCompass | -0.0875 | -0.0905 | -0.003 | -0.0544 to 0.0473 |
| C2 | 49,116 | StationaryOT | 0.109 | — | — | — |
| C2 | 49,116 | STEMNET | 0.0235 | -0.119 | -0.142 | -0.179 to -0.11 |
| C2 | 49,116 | Slingshot | -0.612 | — | — | — |
| C2 | 49,116 | scRL | 0.0996 | 0.0755 | -0.0242 | -0.0637 to 0.0155 |
| C2 | 49,116 | moscot | -0.62 | -0.636 | -0.0167 | -0.119 to 0.0841 |
| C2 | 49,116 | Waddington-OT | 0.169 | 0.202 | 0.0326 | 0.0145 to 0.0503 |
| C2 | 49,116 | PRESCIENT | -0.316 | -0.0854 | 0.23 | 0.157 to 0.304 |
| C3 | 49,116 | CellRank | -0.537 | -0.289 | 0.248 | 0.152 to 0.378 |
| C3 | 49,116 | Palantir | -2.64 | -4.83 | -2.19 | -2.93 to -1.69 |
| C3 | 49,116 | PBA | -0.228 | — | — | — |
| C3 | 49,116 | FateCompass | -1.12 | -0.0871 | 1.03 | 0.673 to 1.5 |
| C3 | 49,116 | StationaryOT | -0.346 | — | — | — |
| C3 | 49,116 | STEMNET | -0.109 | — | — | — |
| C3 | 49,116 | Slingshot | -2.09 | — | — | — |
| C3 | 49,116 | scRL | -0.687 | -1.17 | -0.48 | -0.815 to -0.213 |
| C3 | 49,116 | moscot | -2.22 | -2.43 | -0.201 | -0.509 to 0.101 |
| C3 | 49,116 | Waddington-OT | -0.412 | -0.485 | -0.0727 | -0.113 to -0.0418 |
| C3 | 49,116 | PRESCIENT | -0.557 | -0.751 | -0.194 | -0.459 to 0.0495 |
| C5 | 47,893 | CellRank | -0.479 | -3.17 | -2.69 | -3.02 to -2.43 |
| C5 | 47,893 | Palantir | — | — | — | — |
| C5 | 47,893 | PBA | -0.409 | — | — | — |
| C5 | 47,893 | FateCompass | — | — | — | — |
| C5 | 47,893 | StationaryOT | 0.0258 | — | — | — |
| C5 | 47,893 | STEMNET | -1.99 | -2.29 | -0.306 | -0.367 to -0.253 |
| C5 | 47,893 | Slingshot | — | — | — | — |
| C5 | 47,893 | scRL | -2.98 | -1.26 | 1.72 | 1.36 to 2.15 |
| C5 | 47,893 | moscot | -1.73 | -1.67 | 0.0618 | -0.0658 to 0.198 |
| C5 | 47,893 | Waddington-OT | 0.0308 | 0.0308 | 8.29e-06 | -0.00312 to 0.00286 |
| C5 | 47,893 | PRESCIENT | -2.58 | -1.82 | 0.76 | 0.551 to 0.993 |
| C8 | 24,885 | CellRank | -0.67 | -0.695 | -0.0244 | -0.0856 to 0.0263 |
| C8 | 24,885 | Palantir | 0.428 | 0.266 | -0.161 | -0.349 to -0.00814 |
| C8 | 24,885 | PBA | 0.547 | — | — | — |
| C8 | 24,885 | FateCompass | -0.958 | -0.849 | 0.109 | -0.298 to 0.557 |
| C8 | 24,885 | StationaryOT | 0.443 | — | — | — |
| C8 | 24,885 | STEMNET | -1.32 | -1.33 | -0.00734 | -0.0162 to 0.000481 |
| C8 | 24,885 | Slingshot | -0.286 | -0.286 | 0 | 0 to 0 |
| C8 | 24,885 | scRL | -1.48 | -1.09 | 0.393 | 0.199 to 0.635 |
| C8 | 24,885 | moscot | -0.768 | -0.384 | 0.384 | 0.065 to 0.698 |
| C8 | 24,885 | Waddington-OT | -0.306 | -0.342 | -0.0358 | -0.0448 to -0.0261 |
| C8 | 24,885 | PRESCIENT | 0.07 | -0.0597 | -0.13 | -0.357 to 0.0647 |
| C2 | 65,075 | CellRank | -0.0863 | -0.00686 | 0.0795 | 0.0587 to 0.102 |
| C2 | 65,075 | Palantir | -0.679 | -0.143 | 0.536 | 0.491 to 0.583 |
| C2 | 65,075 | PBA | 0.00351 | — | — | — |
| C2 | 65,075 | FateCompass | -0.0875 | -0.0706 | 0.0168 | -0.0388 to 0.07 |
| C2 | 65,075 | StationaryOT | 0.109 | — | — | — |
| C2 | 65,075 | STEMNET | 0.0235 | 0.00344 | -0.0201 | -0.0436 to 5.76e-05 |
| C2 | 65,075 | Slingshot | -0.612 | — | — | — |
| C2 | 65,075 | scRL | 0.0996 | 0.0466 | -0.053 | -0.0987 to -0.00749 |
| C2 | 65,075 | moscot | -0.62 | — | — | — |
| C2 | 65,075 | Waddington-OT | 0.169 | — | — | — |
| C2 | 65,075 | PRESCIENT | -0.316 | -0.131 | 0.185 | 0.104 to 0.267 |

## Supplementary Table S9. Read a cytokine comparison

CellRank illustrates the calculation. Each medium has its own snapshot, abundance baseline, scored clones and clone-weighted observed composition. The constant predicts the mean composition of the training clones in that medium using five-fold cross-fitting (seed 0). Both skills use that medium’s abundance baseline as zero. Calibration slopes pool fates within medium. [All entrants, media, fates and paired slopes](../results/benchmark/beside/round2/cytokine/table.tsv) · [Medium records](../results/benchmark/beside/round2/cytokine/C2.json) · [Constant fit](../benchmark/beside/constant.py)

| Medium | Scored cells / clones | CellRank coverage | Observed Neu | Predicted Neu | Abundance Neu | CellRank skill [95% interval] | Constant skill [95% interval] | Pooled slope |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| full cocktail | 292 / 203 | 100% | 0.158 | 0.155 | 0.174 | −0.214 [−0.327, −0.110] | +0.044 [+0.007, +0.087] | 0.603 |
| G-csf | 211 / 142 | 100% | 0.540 | 0.392 | 0.429 | +0.066 [−0.074, +0.204] | +0.031 [−0.008, +0.077] | 0.665 |
| M-csf | 391 / 241 | 100% | 0.031 | 0.305 | 0.101 | −2.426 [−3.548, −1.630] | +0.332 [+0.178, +0.545] | 0.223 |

Full cocktail and G-CSF share 21 eligible early cells from 12 clones. The paired CellRank response slope is 0.046. A bootstrap draw with a nonpositive corrected denominator contributes to both infinite tails. Fifty of 2,000 draws lacked a slope for CellRank. All seven entrant intervals for this pair were unbounded. Epo and SCF had 47 and 33 analysed clones, respectively, below the minimum of 50. The per-medium summaries and paired slopes use different cells. [Pair definitions and estimates](../results/benchmark/beside/round2/cytokine/summary.md)

## Supplementary Table S10. Median skill by method panel

The common-eight panel is the main descriptive accuracy comparison at the 12,000-cell cap. It was selected after completion status was known. All available entrants and methods covering at least 90% of scored cells give sensitivity panels. Positive skill means lower corrected Brier error than abundance. Each method and the denominator use the same 2,000 clone resamples (seed 0). Intervals are pointwise and conditional on the cohort, snapshot and selected panel. The common eight are CellRank, moscot, PBA, PRESCIENT, scRL, StationaryOT, STEMNET and Waddington-OT. [Analysis](reviews/round3_2026_12_02/median_sensitivity.py) · [Full estimates and hashes](reviews/round3_2026_12_02/median_sensitivity.json)

| Cohort | Common-eight median [95% interval] | Available | Available median [95% interval] | ≥90% coverage, n | ≥90% median |
|---|---:|---:|---:|---:|---:|
| Cytokine | +0.014 [−0.055, +0.078] | 11 | −0.086 [−0.126, −0.014] | 10 | −0.041 |
| CellTag LSK | −0.475 [−0.741, −0.266] | 11 | −0.557 [−0.976, −0.331] | 10 | −0.547 |
| CellTag iEP | −0.266 [−0.418, −0.078] | 11 | −0.115 [−0.298, −0.032] | 10 | −0.088 |
| CREST | −1.107 [−1.298, −0.967] | 8 | −1.107 [−1.298, −0.967] | 7 | −0.479 |
| Cord blood | −0.488 [−0.605, −0.236] | 11 | −0.306 [−0.471, −0.204] | 10 | −0.296 |

Dropping any one available method left each median negative. Allowing the three missing CREST methods any ranks bounded its eleven-method median between −1.986 and −0.409.

## Supplementary Table S11. Clone-held-out calibration

Each training fold fitted a coefficient in [0, 1] to mix the released forecast with the training clones’ mean composition. The coefficient minimised raw multivariate Brier error with equal clone weights. An uncovered cell received the original abundance fill before fitting and scoring. Gains are the comparator’s error minus the calibrated prediction’s error. Absolute differences at most 10⁻¹² count as ties. Counts in columns 3–6 use seed 0. The final column requires a gain over the constant in every one of 21 overlapping five-fold assignments. Each test clone is absent from its training fold. [Analysis](reviews/round3_2026_12_02/calibration.py) · [Method estimates, fold coefficients and seed results](reviews/round3_2026_12_02/calibration.json)

| Cohort | Pairs | Improved over original | Improved over constant | Tied with constant | Median gain over constant | Improved on all 21 |
|---|---:|---:|---:|---:|---:|---:|
| Cytokine | 11 | 11 | 10 | 1 | 0.05332 | 10 |
| CellTag LSK | 11 | 11 | 9 | 2 | 0.00339 | 7 |
| CellTag iEP | 11 | 11 | 8 | 2 | 0.04734 | 8 |
| CREST | 8 | 8 | 5 | 2 | 0.00002 | 2 |
| Cord blood | 11 | 9 | 7 | 1 | 0.00775 | 6 |

In total, 50/52 pairs improved over the original forecast. Against the equally trained constant, 39 improved, eight tied and five worsened. Thirty-three improved on all assignments. A further control retained coverage and the fitted coefficient while replacing covered cells’ forecasts with the training-fold mean emitted forecast. Individual forecasts improved on this control in 40/52 pairs on seed 0 and 39/52 on every assignment. Independent cohorts with comparable outcomes are needed to test transfer.

## Reproduction

From the project root, run the following commands. The companion archive contains every source table used by S1–S11 and each figure’s numerical provenance. The review scripts reproduce the capped medians, calibration contrasts and matched-size analysis. The supplement also computes the within-medium constant from the original scored rows. Figure 1 is F1b in the figure manifest. [Figure 1 provenance](../results/benchmark/beside/report/F1b.provenance.tsv) · [Figure source manifests](../results/benchmark/beside/report/manifest.json)

```sh
env/matrix/bin/python -B manuscript_benchmark/reviews/round3_2026_12_02/median_sensitivity.py > /tmp/scrl2-medians.json
env/matrix/bin/python -B manuscript_benchmark/reviews/round3_2026_12_02/calibration.py > /tmp/scrl2-calibration.json
env/matrix/bin/python -B manuscript_benchmark/reviews/round3_2026_12_02/size_medians.py > /tmp/scrl2-size-medians.json
cmp manuscript_benchmark/reviews/round3_2026_12_02/size_medians.json /tmp/scrl2-size-medians.json
env/matrix/bin/python -I manuscript_benchmark/build_supplement.py > /tmp/scrl2-supplement.md
cmp manuscript_benchmark/SUPPLEMENT.md /tmp/scrl2-supplement.md
env/matrix/bin/python -I manuscript_benchmark/build_supplement.py --companion /tmp/scRL2-source-tables.zip
```
