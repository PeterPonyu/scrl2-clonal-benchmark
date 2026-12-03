<!-- Internal evidence draft for the researchers’ BiB manuscript. The author guide records the remaining submission and high-memory work. -->

# Predicting sampled clonal output from single-cell snapshots of up to 12,000 cells with eleven fate-probability methods

**Author:** Zeyu Fu (ORCID: 0009-0001-8329-0108)  
**Affiliation:** State Key Laboratory of Trauma and Chemical Poisoning, Institute of Combined Injury, Chongqing Engineering Research Center for Nanomedicine, College of Preventive Medicine, Army Medical University, No. 30 Gaotanyan Street, Shapingba District, 400038, Chongqing, China  
**Correspondence:** fuzeyu09@gmail.com, tel. +86-18523909106  
**Biography:** Zeyu Fu is a doctoral student at Army Medical University, working on AI for science and science for AI: methods, research systems and open software (https://peterponyu.github.io).

---

## Abstract

Single-cell fate-probability methods estimate each progenitor’s probability of reaching terminal states from a transcriptomic snapshot, yet their accuracy against heritable clonal outcomes remains poorly bounded. We benchmarked eleven methods across sixteen public datasets and two clonal simulators under a protocol locked before confirmation scoring, evaluating snapshots capped at 12,000 cells against sampled clonal output, which reflects fate choice alongside expansion, survival and capture. Five longitudinal cohorts passed the prespecified clonal-reference criterion. Among the eight methods scored in all five cohorts, median noise-corrected Brier skill fell below the terminal-abundance baseline in four cohorts and was compatible with abundance in cytokine culture (+0.014, 95% clone-bootstrap interval −0.055 to +0.078); all available methods yielded negative medians in all five. Only 11 of 52 method–cohort pairs exceeded abundance and six exceeded a clone-trained constant. Post hoc rank bounds on larger snapshots (up to 49,116 cells) showed that missing methods cannot reverse the negative eight-method median on LSK (upper bound −0.387; one-sided 95% limit −0.231), full-size CREST (−1.466; −1.322) or cord blood (−0.363; −0.147), whereas cytokine remained ambiguous. Across seven datasets, 90% subsampling shifted predictions 2.8-fold more on two-dimensional UMAP than on principal components (Holm-adjusted P = 1.2 × 10⁻⁴; six-study ratio 2.87, 95% interval 2.11–3.90). None of six evaluable snapshot methods met both thinning and propensity simulation criteria, and commitment timing was unresolved. Within-cohort clone-held-out calibration beat a clone constant in 39 of 52 pairs; cross-laboratory transfer remains untested.

## Key Points

- The benchmark evaluates eleven fate-probability methods against sampled clonal output on snapshots capped at 12,000 cells, with larger snapshots up to 65,075 cells evaluated separately.
- Eight methods scored in every eligible longitudinal cohort; their median fell below terminal abundance in four cohorts (compatible with abundance in cytokine), and missing methods cannot reverse the negative median on three larger snapshots (LSK, CREST and cord blood).
- Across six equally weighted study sources, 90% subsampling changed predictions 2.87-fold more on two-dimensional UMAP than on 50 principal components.
- None of six evaluable snapshot methods met both prespecified simulation criteria for insensitivity to terminal thinning and sensitivity to true propensity shifts.
- Clone-held-out calibration improved forecasts over a clone constant in 39 of 52 pairs within cohorts, whereas cross-laboratory transfer remains untested.

---

## Introduction

Single-cell RNA sequencing captures cells at one moment, yet many questions about differentiation concern where cells
are going. A family of methods answers this by assigning every cell a probability for each fate: absorption
probabilities of random walks on a cell graph [Setty 2019; Lange 2022; Weiler 2024], population balance analysis
[Weinreb 2018], optimal transport between or within snapshots [Schiebinger 2019; Zhang 2021; Klein 2025], classifiers
trained on end states [Velten 2017], principal curves [Street 2018], generative models [Yeo 2021] and others
[Jiménez 2023; Fu 2025]. These *fate probabilities* are used to order cells along differentiation, to compare
conditions, and to nominate genes that drive fate choice.

Their accuracy is hard to judge because the true fate of a cell in a snapshot is not observed. Lineage tracing provides
a check. When cells carry heritable barcodes, the cells sharing a barcode form a clone, and the fates reached later by
a clone's members show the output of an earlier member's clone [Weinreb 2020; Jindal 2024]. Such clonal outcomes have been
used to evaluate individual methods. Huang compared 18 methods with an undirected walk on three lineage-traced
datasets [Huang 2026]. Here we test calibration and stability across systems under decision rules fixed before
confirmation scoring.

Three questions matter for users beyond overall accuracy. First, fate probabilities are often computed on, or
visualised with, two-dimensional embeddings, which distort distances; it is unclear how much this costs. Second, the
abundance of a lineage in a sample depends on sampling and sorting as much as on biology; a method that follows
abundance cannot tell an under-sampled lineage from a less favoured one. Third, it is often claimed that methods
detect commitment earlier, or later, than the clones themselves.

Here we benchmark eleven methods for prediction of sampled clonal output on snapshots capped at 12,000 cells. The protocol was fixed on two development datasets before
the confirmation datasets were scored. It defines the data, inputs, scores, three claims with decision rules, and their
statistics. We score accuracy against a baseline that needs no method, a constant fitted to the clones and a model
trained on the clones. We also measure stability under perturbations, test the three claims on real and simulated
data, and record cost. Cell state carries information about clonal output that most methods do not recover.
Two-dimensional embeddings make fate probabilities markedly less stable. And the snapshot methods we could test in
simulation do not separate abundance from propensity.

## Results

### A clonal benchmark specified before confirmation scoring

The benchmark scores each method's fate probabilities for early, progenitor-state cells against the composition of
their clone's later end-state cells (Table 1). This target is
the clone's sampled output, which sister cells share and which expansion, survival and capture shape as well as fate
choice. Six tier-1
confirmation datasets have clones observed across time points (Table 1): the in vivo and cytokine experiments of
Weinreb et al. [Weinreb 2020], the LSK culture and fibroblast-to-iEP reprogramming of CellTag-multi [Jindal 2024],
CREST in the mouse ventral midbrain [Xie 2023] and a human cord-blood culture [Gao 2025]. A further dataset with
sorted end states [Oren 2021] is evaluated separately. Five tier-1b datasets provide clone-mates at a single harvest for separate accuracy and calibration analyses, and their runs contribute timing measurements [Rodriguez-Fraticelli 2020; Li 2023; Raj 2018; Ratz 2022; He 2022]. Four datasets
without clones [Setty 2019; Bastidas-Ponce 2019; Strunz 2020; Poscablo 2024] supply stability and depletion analyses. Each dataset is
analysed as a snapshot of at most 12,000 cells.

Eleven methods entered (Table 2): CellRank, Palantir, population balance analysis (PBA), FateCompass, StationaryOT,
STEMNET, Slingshot and scRL use one snapshot; moscot, Waddington-OT and PRESCIENT also use sampling times. Every
method received the same shared inputs (expression on 2,000 variable genes, 50 principal components, a neighbour
graph, a diffusion pseudotime, two- and three-dimensional UMAPs, and the start and end populations), so that
differences reflect the methods rather than preprocessing; each method's own default preprocessing was evaluated alongside it.

Accuracy is measured by the Brier score against the clonal composition, corrected for the sampling noise of the
clone readout, and expressed as *skill* relative to an *abundance baseline* that gives every cell the end populations'
relative sizes (skill 0) [Brier 1950]. This baseline weights end cells, whereas scores weight clones equally, so a
constant fitted to the clones' mean composition is reported alongside it. A *reference model* trained on the clones
themselves is a cross-fitted nearest-neighbour regression from principal components to clonal composition. It shows
how much information cell state carries about the target under this reference model. The protocol requires a positive lower interval bound for longitudinal cohorts to enter a verdict. On the in vivo experiment, the reference scored 0.039 (95% interval −0.11 to 0.19). We report this cohort separately.

**Independent-laboratory candidate.** We assessed GSE200610 [Storm 2024], a longitudinal molecular-barcode
study with a 3- and 6-month graft follow-up. The public deposit contains 14 expression count matrices, but no
per-cell clone-to-outcome assignment, cell-state annotation or barcode whitelist; the series notes that raw data
were withheld for privacy. The paper reports 506 progenitors with a later clone match. Its supplementary figure and tables give aggregate clone statistics and gene analyses. Neither they nor the GEO matrices link individual expression profiles to clones and terminal annotations. The cohort was therefore excluded before
any method was run or score was read, and remains a candidate for validation if those mappings become available.

### Four of five cohorts had a negative median for the same eight methods at the benchmark cap

The 15-nearest-neighbour reference trained on other clones reached skill of 0.16 to 0.74 on the five eligible longitudinal cohorts (Fig. 2a; Supplementary Fig. S1a). For the main descriptive accuracy comparison, we used the eight methods with estimates in all five. We selected this panel after scoring, once method availability was known. Their median skills at the benchmark cap were −0.475 on LSK, −0.266 on iEP, −1.107 on CREST and −0.488 on cord blood, each with a clone-bootstrap interval below zero. On cytokine the median was +0.014 (95% interval −0.055 to +0.078). Fig. 2b and Supplementary Table S2 give the cohort estimates, intervals, and panel comparisons.

Two sensitivities changed which methods were counted. Including every available method (11 in four cohorts, eight in CREST) gave five negative medians, including −0.086 (−0.126 to −0.014) on cytokine. Restricting each cohort to methods covering at least 90% of scored cells also gave five negative medians. Of 52 available individual estimates, 14 were above zero and 11 had nominal intervals wholly above zero. StationaryOT cleared that interval criterion in four cohorts, Waddington-OT and scRL in two each, and STEMNET, Palantir and PBA in one each. Rankings varied across cohorts. Supplementary Fig. S1b–c gives matched-versus-native preprocessing and higher clone-depth sensitivities. Full cohort-level and same-harvest source tables are archived on Figshare.

**Comparison with a constant fitted to the clones.** The constant reads no expression, and it is cross-fitted on the
reference's folds.

- Its skill over the baseline ranged from −0.03 to 0.14.
- The reference exceeded it on all five included datasets, by 0.16 to 0.77.
- Only 6 of the 52 method–dataset pairs exceeded it with a 95% interval above zero: Waddington-OT on the cytokine
  experiment, STEMNET and scRL on iEP, and Palantir, PBA and StationaryOT on cord blood.

**Calibration with labelled clones.** On the original five-fold split, shrinking the released predictions toward the training clones’ mean composition reduced raw Brier error for 50 of 52 method–cohort pairs. Against an equally trained constant the calibrated predictions improved in 39 pairs, tied in eight and worsened in five. Of the 39 gains, 33 persisted under all 21 overlapping fold assignments. The median gain over the constant ranged from 0.00002 on CREST to 0.0533 on cytokine. These fold assignments reuse the same clones. They assess sensitivity to the choice of training folds within a cohort, and external transfer remains untested (Fig. 3c–d; Supplementary Table S5).

**The protocol’s other references.** The centroid and undirected walk use the shared snapshot.

- The nearest end-population centroid in principal-component space scored below zero on 11 of 12 datasets with clones.
- Undirected absorption on the shared graph was above zero only on the cytokine experiment (0.06) and on iEP (0.33).
- We trained LineageOT [Forrow 2021] and a separate nearest-neighbour model on the same development clones. On the other analysed clones, LineageOT scored 0.20 to 0.81 lower in the five included cohorts, with every paired interval below zero. On CellTag LSK, 160 clones supplied training labels and 177 supplied test outcomes. LineageOT scored −0.126, equal-training kNN +0.141 and the original cross-fitted reference +0.175 on the same test cells (Fig. 2c and Supplementary Table S4).

**Outputs.**

- Twenty-two runs returned rows that do not sum to one (Palantir's fallback on scGESTALT summed to 0.05 to 2.6), and
  four PBA runs returned negative values.
- FateCompass covered fewer than half of the scored cells in most runs, the rest receiving the baseline's shares. On
  the cytokine experiment it covered 6% of them, scoring −0.09 with the baseline's shares filled in and −1.41 over the
  cells it covered.
- With its own preprocessing instead of the shared inputs, a method could score very differently. For example, scRL
  scored +0.40 on iEP with the shared inputs and −2.09 with its own.
- On 457 cytokine clones eligible at both horizons, moscot’s skill improved from −0.788 against the pooled later outcome to −0.748 against the last time point. The paired gain was +0.040 (95% interval +0.005 to +0.074). Its last-time skill remained below abundance on cytokine, iEP (−0.52) and cord blood (−0.83). The largest horizon gain was +0.12 for PBA on iEP (Fig. 2d; Supplementary Table S4).

### Subsampling changed predictions more on two-dimensional UMAP in the capped benchmark

We compared each method's fate probabilities under the same 90% subsamples computed on the 50 principal components and
on a two-dimensional UMAP (claim 1). For each method and subsample we took the change on the UMAP over the change on
principal components, each scaled by the spread of the method's own probabilities, and summarised a dataset by L, the
mean log ratio of the median method. L was positive on all seven eligible datasets, from 0.60 on the cytokine
experiment to 1.42 on the lung dataset (Fig. 4a–b). Its mean, 1.04 (95% interval 0.77 to 1.30; P = 4.0 × 10⁻⁵, or
1.2 × 10⁻⁴ Holm-adjusted across the three claims), means that the same method's probabilities moved 2.8-fold (2.2 to 3.7) more on the
UMAP. Grouping the seven datasets by study and weighting the six study means equally gave a 2.87-fold change (two-sided 95% t interval 2.11–3.90, df = 5, one-sided P = 1.6 × 10⁻⁴). Omitting each study in turn gave ratios of 2.67–3.14 (Supplementary Table S3). The direction also held on three-dimensional UMAP (L = 0.53 to
1.97 on four datasets), and in LineageSim simulations (mean L 1.44 over 24 of 30 seeds, P = 3 × 10⁻¹⁴); in
Wright–Fisher simulations too few seeds had a value to evaluate it. The contrast rebuilds the graph and the pseudotime
on the embedding, as a user would. It concerns stability, not accuracy.

With the graph and pseudotime rebuilt on the first two principal components, L was near or below zero on all six qualifying datasets (−0.60 to 0.12, Fig. 4a). Only two methods qualified on cord blood. These data compare complete embedding pipelines, including the reconstructed graph and pseudotime. With twenty draws instead of ten (Fig. 4c) on iEP and on the lung
and blood-ageing datasets, L kept its sign (1.59, 1.30 and 1.07, against 1.11, 1.42 and 1.19), with more draws defined
(11, 14 and 15). Three or four methods could be run in both spaces on each dataset (CellRank, Palantir, PBA and
StationaryOT), so claim 1 rests on them. On identical method–draw pairs, L on the UMAP exceeded L on the first two
principal components by 0.67 to 2.52 across the six eligible datasets. The descriptive difference on cord blood was 0.96.

Across all perturbations (Fig. 4d; Supplementary Fig. S2), the median method's scaled change was 0.27 for a 90% subsample on principal
components and 0.82 for the same subsample on the UMAP, 0.51 for the UMAP's random seed alone, 0.75 for a different
root cell and 0.32 for the method's own random seed. The choice of embedding was thus among the largest sources of
instability, larger than the method's own randomness.

### Six snapshot methods missed the joint abundance and propensity criterion in simulation

Sampling or sorting can change a lineage’s abundance while the underlying progenitor propensities stay fixed. We built simulated triplets in two generators (Wright–Fisher and
LineageSim), each with a base dataset, a version with the propensity of one fate shifted, and a version with that
fate's lineage thinned (claim 3). For each method, R_P is its response to the propensity shift and R_B its response to
thinning, each relative to the true change. A method that follows propensity and ignores sampling would have R_P near
1 and R_B near 0; we called a method *steady* if its mean |R_B| was at most 0.2 and *responsive* if its mean R_P was at
least 0.5.

None of the six snapshot methods evaluable in both generators was both (Fig. 5a–b, P = 4.0 × 10⁻⁵, Holm-adjusted
1.2 × 10⁻⁴). The verdict applies to these six methods under the stated thresholds in the two simulators.
The region can be reached from progenitor state alone: the protocol's reader of the true state lands inside it in both
families (mean |R_B| 0, mean R_P 0.65 in Wright–Fisher and 1.56 in LineageSim; Fig. 5a–b, green marks), so the methods'
failure is not an unattainable target. [Source: Fig. 5a–b provenance and decision.json.]
Every one of them responded to
thinning with a mean |R_B| between 0.46 and 1.84 in Wright–Fisher and between 0.57 and 1.40 in LineageSim, that is, by
about half to nearly twice the size of a true propensity change. STEMNET came closest (mean |R_B| 0.46, R_P 0.69 in
Wright–Fisher). A control at zero visibility of propensity bounded three methods near zero; the other four were
inconclusive, and none departed. On real data, where a sampling-only change can be made by depleting an
end population, most methods also responded to depletion, and the responses (R_B) varied widely between datasets
(Fig. 5c).

**Worked cytokine example.** CellRank returned estimates for every scored cell in full cocktail (292 cells, 203 clones) and G-CSF (211 cells, 142 clones). From cocktail to G-CSF, the observed clone-weighted neutrophil share rose from 0.158 to 0.540. CellRank predicted 0.155 and 0.392. The abundance baseline assigned 0.174 and 0.429 (Fig. 6c). CellRank’s skill against abundance was −0.214 and +0.066, and its pooled calibration slopes within the two media were 0.603 and 0.665 (Fig. 6c–d). A clone-mean constant fitted on separate clones within each medium scored +0.044 and +0.031 against abundance (Supplementary Table S5).

The medium summaries include different sets of clones. The paired cocktail/G-CSF comparison had 21 eligible early cells from 12 shared clones. CellRank’s response slope was 0.046 and every estimable entrant slope had a 95% interval unbounded in both directions (Supplementary Fig. S3c–d). The neutrophil shares describe a shift in the sampled output. These paired data cannot establish its magnitude from the predicted changes. The other medium pairs reuse some clones, so their slopes also describe dependent comparisons.

### Whether methods commit later than clones cannot be decided

Claim 2 asked whether methods separate the fates later along differentiation than the clones do. On the four eligible
datasets the estimates pointed that way but were not significant (D = 0.37, 95% interval −0.38 to 1.13; E = 0.21,
−0.67 to 1.10, Fig. 5d; Supplementary Fig. S3a–b), and differed between datasets, from strong compression on CREST (D = 0.99) to the opposite
direction on the CellTag-multi LSK culture (D = −0.16). The protocol required the estimator to be validated in
simulations with known probabilities, and there the reference trained on clones carried too little fate information
in the earliest cells (7 of 30 usable seeds in each generator), so no verdict can be given. A further simulation,
alongside the verdicts, varied the early signal from hidden to calibrated and the clone depth from half to twice. Claim 2
stayed unreadable throughout, also with the number of clones held equal. The reference trained on clones had no skill
in the earliest third in any setting (−0.20 to −0.01), so the bottleneck is the clone reference in the earliest cells,
not the methods.

### Cost and scalability

At 12,000 cells median wall time across isolated, finished runs ranged from 11 seconds for CellRank to 279 seconds for PBA, including both input arms and recorded solver remedies on eight cores (Fig. 6a–b; Supplementary Table S6). We also ran four datasets at up to 49,116 cells: the in vitro culture and CREST (47,893 cells) at full size,
and 49,116-cell subsamples of the cytokine and LSK experiments.
- PBA and StationaryOT exceeded 32 GB of memory on all four, and Slingshot exceeded 30 minutes on all four.
- CellRank's default solver failed on all four; a direct solver finished where it was run.
- STEMNET exceeded 30 minutes on one.
- Palantir, FateCompass, scRL, moscot, Waddington-OT and PRESCIENT finished.

These resource measurements apply to the stated hardware, settings and cell counts.

The 12,000-cell cap itself changed skill, differently by method. Over the same scored cells, truth and fates:
- from 12,000 to 49,116 cells of the cytokine experiment, CellRank gained 0.11 and STEMNET lost 0.14;
- at CREST's full size, CellRank lost 2.69 while scRL gained 1.72.

At full size:
- on cord blood (24,885 cells), scRL gained 0.39, moscot 0.38, and Palantir lost 0.16; other methods with a full-size estimate changed by
  at most 0.13;
- on the cytokine experiment (65,075 cells), Palantir gained 0.54 and CellRank 0.08. Palantir's gain is computed after
  removing the quarter of its shares that went to two fates present only at full size and renormalising, and it
  remained below the baseline (−0.14). PRESCIENT moved from −0.316 at 12,000 cells to −0.131 at 65,075, a gain of
  0.185 (95% interval 0.104 to 0.267), and remained below the abundance baseline.
- On cytokine, moscot reached the 30-minute limit when run alone. Both Slingshot attempts reached that limit on a shared machine. Its isolated runtime remains unresolved.

We asked whether the missing methods could change the sign of the larger-snapshot median for the common-eight panel (Fig. 3a–b; Supplementary Table S2). Even assigning every missing score the highest rank left the median below zero on LSK at 49,116 cells (five methods scored, upper rank bound −0.387), full-size CREST (six scored, −1.466) and full-size cord blood (six scored, −0.363). The corresponding one-sided 95% clone-bootstrap upper limits on those bounds were −0.231, −1.322 and −0.147. On cytokine, the rank bounds crossed zero at 49,116 cells and were unbounded by rank alone at 65,075 cells, where only four methods scored. There was no matched larger-snapshot comparison for iEP. These post hoc results concern the scored clones and snapshots in each comparison.

## Discussion

For predicting sampled clonal output at the 12,000-cell cap, the same eight methods had negative median skill in four eligible cohorts. The cytokine interval included zero. Counting all available entrants yielded a negative median in every cohort. These summaries answer different questions because three methods lacked a CREST estimate. A nearest-neighbour reference trained on other clones identified information about sampled clonal output in each cohort. Calibration recovered some of that information when labelled training clones were available. Its transfer to another study with comparable fates remains open.

Under subsampling, predictions in the two-dimensional UMAP pipeline changed about three times as much as in the principal-component pipeline. The comparison rebuilt the graph and pseudotime in each space. Users who need stable probabilities can compute them on principal components and display them on an embedding. In the two simulators, none of the six evaluable snapshot methods met both response criteria. Differences between conditions, sorted fractions or time points can therefore reflect abundance alone.

Three checks follow for users.

1. Compare a method's probabilities with the abundance baseline on the data at hand.
2. When clones are available, compare them with a constant fitted to the clones and with a nearest-neighbour model
   trained on them.
3. Treat probabilities computed on two-dimensional embeddings with caution. Developers can score new methods
on the same inputs, against the same clonal outcomes and baselines.

The study has limits. Most tier-1 systems are haematopoietic, and only CREST comes from a system absent from the
development data. The clone readout is a sampled view of each clone's output, which expansion, survival and capture
shape as well as fate choice. The scores correct for its sampling noise but not for those processes. Snapshots were
capped at 12,000 cells so that the full design could run on one workstation, and the cap changed skill differently by
method. And the question of commitment timing remained open, because the simulations could not validate the
estimator.

## Methods

### Datasets and truth

In longitudinal datasets, we scored progenitor-state cells at the prespecified early time point (Table 1) if their clone had at least two later end-state cells. A sensitivity analysis required five. The truth for a scored cell is the composition of its clone's later end-state cells over the
fates. Tier 1b uses the end-state composition of clone-mates from the same harvest. End states with at least 30 cells in the snapshot are fates. A quarter of the clones, chosen by a hash fixed in
advance, is set aside and never scored. Each dataset is analysed as a snapshot of at most 12,000 cells that keeps
every scored cell where the cap allows (on the transplant dataset 5,998 of 7,352) and draws the other cells at random
(seed 0).

### Methods and inputs

Eleven methods entered by a fixed rule: a public implementation that installs within three attempts and runs on the
smallest development dataset within 30 minutes and 32 GB of memory (Table 2; methods that did not enter are listed
with reasons in Supplementary Table S1). In the matched-input arm every method received the shared inputs computed
once per dataset: log1p expression on 2,000 highly variable genes (2,001 on the lung dataset, from ties), 50 principal components, a 15-nearest-neighbour
graph, a diffusion pseudotime from a root cell, two- and three-dimensional UMAPs, and the start and end populations.
Native runs used each method’s own preprocessing. The primary arm used defaults. Tuning used development data only. The settings grid was also evaluated on three confirmation cohorts (cytokine, LSK and CREST) for sensitivity to the settings (Supplementary Table S6).

### Scores

The Brier score of a scored cell is the sum over fates of the squared difference between its fate probabilities and
its clone's composition. Because the composition is itself a sample of the clone's later cells, the score is corrected
by the expected sampling noise, within each sample stratum. Scores are averaged within clones, then over clones. Skill
is one minus the ratio of a method's corrected score to that of the abundance baseline. Intervals are percentile
intervals over 2,000 bootstrap resamples of clones. The reference trained on clones is a 15-nearest-neighbour
regression from principal components to the clonal composition, cross-fitted by clone in five folds so that no cell's
own clone informs its prediction. For a lineage-traced dataset to enter a verdict, this reference's skill interval must lie above zero. Datasets without clones can enter the stability analysis under its separate eligibility rules.

The references reported alongside the methods are:
- a constant, the mean composition of the other folds' clones (each clone once), cross-fitted on the reference's folds;
- the nearest end-population centroid in principal-component space;
- undirected absorption on the shared graph;
- LineageOT and the equal-training kNN, both fitted on the development half selected after removing the reserved quarter and scored on the remaining analysed clones. Restricting the original cross-fitted reference to those same test cells gives the equal-training kNN comparator shown in Fig. 2c.

Differences between two scores are paired over the same bootstrap draws. Intervals for single method–dataset pairs
are descriptive and lie outside the claims' Holm procedure. The common-eight comparison is a post hoc descriptive summary. It fixes the entrant set across cohorts. The available-method and ≥90%-coverage panels are sensitivities. For Supplementary Table S2, each of 2,000 draws resampled the same clones for every entrant and the abundance denominator. We recomputed each method’s skill and the panel median on each draw. For Supplementary Table S5 and Fig. 3c, each training fold fitted one coefficient between zero and one to mix a method’s original prediction with the training clones’ mean composition, minimising clone-weighted raw Brier error. Missing predictions received the original abundance fill. Each test clone was scored once per five-fold assignment. Seeds 0–20 reassigned the same clones. A further control replaced each covered test forecast with the training fold’s mean emitted forecast while retaining coverage and the fitted coefficient.

### Stability

Each method was rerun on perturbed snapshots: subsamples keeping 90% (ten draws) or 50% (five draws) of the cells,
on principal components and on the UMAPs; the UMAP's own random seed; the method's own random seed; a different root
cell; and depletion of an end population. The change between two runs is the mean total-variation distance between
their fate probabilities over the scored cells covered by both, and its scale-free form divides it by the spread of
the method's probabilities on all cells.

### The three claims and their statistics

Claim 1 compares, for the same cells kept, each method's scale-free change on the two-dimensional UMAP with that on
principal components; a dataset's effect L is the mean over draws of the log ratio of the median method. Claim 2 reads
how much a method's probabilities in the earliest third of differentiation separate the fates relative to the
reference (D and E from c_ref and the spread ratio). Claim 3 uses simulated triplets as described in Results. Claims 1
and 2 are tested by one-sample t-tests of the dataset-level effects. For the study sensitivity of claim 1 we averaged eligible log ratios within source, took a two-sided t interval across six equally weighted source means, and exponentiated the limits. Each omission repeats that calculation of the mean on the five retained sources. Claim 3 uses one-sided tests over seeds in each
simulation family, every method having to lie outside the region. The three claims share one Holm procedure at 0.05
[Holm 1979], and adjusted P values are reported. The decision record lists the sensitivity analyses applicable to each claim. Claim 1 had zero native-arm perturbation comparisons. The primary matched-input analysis supplied its embedding verdict. Supplementary Table S3 gives the available native, minimum-depth, source and sorted-cohort comparisons.

### Simulations

Three generators give known fate probabilities: a Wright–Fisher model of commitment with clones, a diffusion on a
branching potential whose committor is the true probability, and LineageSim [Lai 2026]. Each writes data in the same
layout as the real datasets, so every method reads them through the same interface.

### Protocol and computation

The protocol, the code that implements it and the decision rules were fixed on two development datasets, the in vitro
culture of Weinreb et al. and a CellTag reprogramming dataset [Biddy 2018], before any confirmation dataset was scored.
Supplementary Note 1 documents the protocol and deviations. Supplementary Note 2 identifies the post hoc comparisons, including the clone-trained constant, equal-training reference, matched horizons, size, embedding controls, method panels and calibration. Runs used locked environments on one workstation (24 CPU cores, 60 GB memory, one 24 GB GPU). Timing summaries use the recorded isolation status.

## Data and code availability

All sixteen single-cell datasets analysed are public (Table 1). Derived numerical source tables (97 checksum-indexed files in `scRL2-source-tables.zip`, indexed in Supplementary Table S7) and `Supplementary_Source_Data.xlsx` are archived as source data on Figshare ([doi:10.6084/m9.figshare.35203654](https://doi.org/10.6084/m9.figshare.35203654)). Analysis code, protocols, standalone vector SVG figures (`Fig*.svg`), single-file HTML figure viewer (`scRL2-figures.html`), and LaTeX manuscript sources are available at [https://github.com/PeterPonyu/scrl2-clonal-benchmark](https://github.com/PeterPonyu/scrl2-clonal-benchmark) (MIT licence) and archived on Zenodo ([doi:10.5281/zenodo.24773995](https://doi.org/10.5281/zenodo.24773995)). The benchmarked `scRL` package (v2.0.0) is available at [https://github.com/PeterPonyu/scRL](https://github.com/PeterPonyu/scRL) ([doi:10.5281/zenodo.24485926](https://doi.org/10.5281/zenodo.24485926)).

## Conflicts of interest

Zeyu Fu is the developer of scRL, one of the benchmarked methods; scRL entered at its released defaults under the common protocol. The author declares no other competing interests.

## Acknowledgements

The author used Claude (Anthropic) and OpenAI Codex to assist with analysis code checks, draft editing, supplementary tables and figure verification, reviewed all outputs and is responsible for the paper.

## Author contributions

Zeyu Fu: conceptualization, methodology, software, validation, formal analysis, investigation, data curation, visualization, writing — original draft, and writing — review and editing.

## Funding

This research received no external funding.

---

## Figure legends

**Figure 1. Benchmark study design, clonal ground truth, and core evaluation claims.** Vector schematic summarising the matched-input snapshot benchmark across longitudinal and non-longitudinal single-cell cohorts, held-out clonal composition targets, sampling-noise-corrected Brier skill against terminal abundance, and the three prespecified statistical claims on embedding sensitivity, commitment timing, and fate propensity versus thinning abundance. [Figure 1 HTML viewer](latex/figures/Fig1_schematic.html)

**Figure 2. Method accuracy at the 12,000-cell cap, panel medians, equal-training LineageOT, and forecast horizons.** (a) Noise-corrected Brier skill for individual methods across longitudinal, excluded, sorted and same-harvest cohorts relative to terminal-cell abundance (dashed line at zero), with cross-fitted 15-kNN reference and clone-mean constant marks. (b) Median skill of the common-eight, all-available, and >=90%-coverage method panels across eligible cohorts with 95% paired clone-bootstrap intervals. (c) Equal-training comparison of LineageOT, equal-train kNN, and cross-fitted kNN on non-development test clones. (d) Pooled versus last-time forecast horizon skill for moscot on eligible clones across Cytokine, iEP and Cord blood. [All-figure HTML bundle](figures/scRL2-figures.html)

**Figure 3. Scaling to larger snapshots and clone-held-out calibration.** (a) Common-eight median skill bounds across larger matched snapshots (24,885–65,075 cells) placing missing methods at worst then best ranks, alongside one-sided 95% clone-bootstrap upper limits on the optimistic bound. (b) Paired cohort skill comparison between 12,000-cell cap and larger snapshots. (c) Out-of-fold calibration Brier gain over the clone-mean constant across cohort-method pairs (5-fold split, seed 0). (d) Persistence of calibration gains across 21 overlapping fold assignments.

**Figure 4. Embedding sensitivity and cross-perturbation instability budget.** (a) Mean log ratio of scaled probability shift under 90% subsampling on 2-D UMAP, 3-D UMAP and 2-D PCA relative to 50 principal components (L), showing individual subsample draws, dataset means and the seven-cohort 95% confidence band. (b) Paired method-draw shift ratios for the four methods running in both spaces. (c) Simulation check across LineageSim and Wright-Fisher seeds alongside 10- versus 20-draw checks on three cohorts. (d) Median scaled probability shift across eight perturbation types, spanning 0.27 for 90% PC subsampling to 0.86 for alternate pseudotime.

**Figure 5. Sampling abundance versus fate propensity and commitment timing.** Mean absolute thinning response (|R_B|) against mean propensity shift response (R_P) in Wright-Fisher (a) and LineageSim (b) simulators; shaded green bands denote the prespecified steady and responsive target zone, marker shapes denote zero-visibility checks, and reference symbols mark the true-state reader, state-only transfer model and own-clone reference. (c) End-population depletion responses (R_B) across real datasets. (d) Commitment timing statistics D and E across eligible cohorts, matched-input versus native workflows and 49,116-cell snapshots; Claim 2 remained unresolved because the early clone reference passed simulation validation on only 7 of 30 seeds.

**Figure 6. Computational scalability and worked cytokine-medium comparison.** Isolated median wall-clock runtime (a) and peak resident memory in GiB (b) from 10,802 to 65,075 cells across all eleven methods, with 30-minute timeout and 32-GiB memory caps marked. (c) Observed clone-weighted, abundance-baseline and CellRank-predicted neutrophil shares in full cocktail versus G-CSF (left), alongside per-method Brier skill across five cytokine media (right). (d) Within-medium pooled calibration slopes across seven snapshot methods.

The concise supplement contains the legends and sources for Supplementary Figs S1–S3 and Supplementary Tables S1–S7. [Supplement](SUPPLEMENT.md)

## Tables

**Table 1. Real datasets used in the benchmark.** Full-data clone counts use minima of two and five end-state
cells. Snapshot counts give scored cells and clones at the primary minimum. Skill is the clone-trained
reference’s skill against abundance. Tier 1b uses clone-mates from one harvest. Tier 2 has no clonal outcomes.

| ID and tier | Dataset and sampling design | Full cells | Clones ≥2 / ≥5 | Snapshot cells / clones scored | Reference skill | Data source |
|---|---|---:|---:|---:|---:|---|
| C1 · 1 | Mouse blood, LARRY transplant, days 2, 9 and 16 | 182,173 | 451 / 269 | 479 / 338 | 0.039 | GEO GSM4185643 |
| C2 · 1 | Mouse blood, LARRY cytokine cultures, days 2, 4 and 6 | 65,075 | 825 / 381 | 933 / 622 | 0.377 | GEO GSM4185644 |
| C3 · 1 | Mouse blood, CellTag-multi LSK, days 2.5 and 5 | 61,695 | 460 / 258 | 395 / 337 | 0.159 | scLTdb |
| C4 · 1 | Mouse fibroblast reprogramming, CellTag-multi iEP, day 3 to days 12 and 21 | 226,614 | 311 / 111 | 668 / 240 | 0.569 | scLTdb |
| C5 · 1 | Mouse ventral midbrain, CREST, E11.5 and seven-day sister organoids | 47,893 | 518 / 238 | 900 / 390 | 0.274 | scLTdb |
| C8 · 1 | Human cord blood, LARRY culture, days 3, 10 and 17 | 24,885 | 97 / 46 | 81 / 66 | 0.735 | GEO GSE276896, figshare 27908142 |
| C7 · 1 (sorted) | Watermelon, human lung-cancer cells under treatment, sorted day-14 gates | 56,419 | 1,154 / 583 | 2,318 / 855 | 0.344 | scLTdb |
| B1 · 1b | Mouse blood, transplanted LT-HSCs, harvest at 16–24 weeks | 32,196 | 196 / 118 | 5,998 / 144 | 0.140 | scLTdb |
| B2 · 1b | Mouse blood, DARLIN, induced at E17 and read at 10 weeks | 10,802 | 137 / 51 | 293 / 102 | −0.200 | scLTdb |
| B6 · 1b | Zebrafish brain, scGESTALT, juvenile harvest | 58,492 | 133 / 77 | 282 / 101 | −0.187 | scLTdb |
| B9 · 1b | Mouse forebrain, TREX, embryonic label and postnatal harvest | 62,388 | 169 / 47 | 272 / 135 | 0.097 | scLTdb |
| B11 · 1b | Human cerebral organoids, iTracer, harvest at 1–2 months | 44,275 | 451 / 194 | 3,117 / 339 | 0.433 | scLTdb |
| T1 · 2 | Human CD34+ bone marrow | 5,780 | — | — | — | figshare 35826944 |
| T2 · 2 | Mouse pancreatic endocrinogenesis | 2,531 | — | — | — | GEO GSE132188, figshare 25060877 |
| T4 · 2 | Mouse lung regeneration | 24,882 | — | — | — | GEO GSE141259, figshare 25038224 |
| T5 · 2 | Young and old mouse haematopoiesis | 22,602 | — | — | — | GEO GSE255019 [Poscablo 2024] |

C1 failed the reference-skill criterion. C7’s sorted end states place it outside the primary verdicts. The
planned T3 dentate-gyrus dataset was excluded when its specified public file could not be retrieved. Protocol
§2.4 gives full-data counts. T1 gives snapshot counts, eligibility and intervals. Processed scLTdb data are
described by Jiang et al. [Jiang 2025]. [scLTdb deposit](https://doi.org/10.5281/zenodo.12176634)

**Table 2. Methods as run in the matched-input arm.** All eleven entered the accuracy comparison. The last
column gives protocol eligibility for the embedding, commitment and abundance/propensity analyses. Each analysis
also applied its coverage and estimability rules.

| Method and version | Class | Additional input beyond expression and start/end populations | Eligible claims |
|---|---|---|---|
| CellRank 2.4.0, pseudotime kernel | Graph absorption | Pseudotime | 1, 2, 3 |
| Palantir 1.4.6 | Graph absorption | Start cell | 1, 2, 3 |
| PBA, ad85593 | Graph absorption | — | 1, 2, 3 |
| FateCompass, dd0af70 | Graph walks | Start cell | 2, 3 |
| StationaryOT 0.0.14 | Snapshot transport | — | 1, 2, 3 |
| STEMNET 0.1 | Classifier | — | 2, 3 |
| Slingshot 2.20.0 | Principal curves | — | Accuracy only |
| scRL 2.0.0 | Grid on an embedding | 2-D embedding | 2, 3 |
| moscot 0.5.2 | Optimal transport across times | Sampling times | Accuracy only |
| Waddington-OT 1.0.8.post2 | Optimal transport across times | Sampling times | Accuracy only |
| PRESCIENT 0.1.0 | Generative model | Sampling times | Accuracy only |

Protocol §§3.2 and 9 specify these versions and claim assignments. T13b lists implementations and environment
locks. The seven snapshot entrants assigned to claim 3 yielded six evaluable methods across both simulators.

Supplementary Tables S1–S7 cover eligibility, panel and larger-snapshot accuracy medians, claim verdicts and study-level sensitivity, equal-training LineageOT and horizon comparisons, the worked cytokine example and calibration, settings ranges and resource usage, and the complete source-data archive index (`scRL2-source-tables.zip`). [Supplement](SUPPLEMENT.md)

## References

- Bastidas-Ponce A, Tritschler S, Dony L, Scheibner K, Tarquis-Medina M, Salinno C, et al. Comprehensive single cell mRNA profiling reveals a detailed roadmap for pancreatic endocrinogenesis. Development. 2019, 146(12), dev173849. [DOI](https://doi.org/10.1242/dev.173849)

- Biddy BA, Kong W, Kamimoto K, Guo C, Waye SE, Sun T, et al. Single-cell mapping of lineage and identity in direct reprogramming. Nature. 2018, 564(7735), 219–224. [DOI](https://doi.org/10.1038/s41586-018-0744-4)

- Brier GW. Verification of forecasts expressed in terms of probability. Monthly Weather Review. 1950, 78(1), 1–3. [DOI](https://doi.org/10.1175/1520-0493%281950%29078%3C0001%3Avofeit%3E2.0.co%3B2)

- Forrow A, Schiebinger G. LineageOT is a unified framework for lineage tracing and trajectory inference. Nature Communications. 2021, 12(1), 4940. [DOI](https://doi.org/10.1038/s41467-021-25133-1)

- Fu Z, Chen C, Wang S, Wang J, Chen S. scRL: Utilizing Reinforcement Learning to Evaluate Fate Decisions in Single-Cell Data. Biology. 2025, 14(6), 679. [DOI](https://doi.org/10.3390/biology14060679)

- Gao M, Barile M, Chabra S, Haltalli M, Calderbank EF, Chao Y, et al. CLADES: a hybrid NeuralODE-Gillespie approach for unveiling clonal cell fate and differentiation dynamics. Nature Communications. 2025, 16(1), 8174. [DOI](https://doi.org/10.1038/s41467-025-63150-6)

- He Z, Maynard A, Jain A, Gerber T, Petri R, Lin H-C, et al. Lineage recording in human cerebral organoids. Nature Methods. 2022, 19(1), 90–99. [DOI](https://doi.org/10.1038/s41592-021-01344-8)

- Holm S. A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics. 1979, 6(2), 65–70. [Journal record](https://www.jstor.org/stable/4615733)

- Huang X. Does agreement with clonal fate measure inferred cell dynamics? arXiv preprint. 2026, 2611.36326. [arXiv](https://arxiv.org/abs/2611.36326)

- Jiang J, Ye X, Kong Y, Guo C, Zhang M, Cao F, et al. scLTdb: a comprehensive single-cell lineage tracing database. Nucleic Acids Research. 2025, 53(D1), D1173–D1185. [DOI](https://doi.org/10.1093/nar/gkae913)

- Jiménez S, Schreiber V, Mercier R, Gradwohl G, Molina N. Characterization of cell-fate decision landscapes by estimating transcription factor dynamics. Cell Reports Methods. 2023, 3(7), 100512. [DOI](https://doi.org/10.1016/j.crmeth.2023.100512)

- Jindal K, Adil MT, Yamaguchi N, Yang X, Wang HC, Kamimoto K, et al. Single-cell lineage capture across genomic modalities with CellTag-multi reveals fate-specific gene regulatory changes. Nature Biotechnology. 2024, 42(6), 946–959. [DOI](https://doi.org/10.1038/s41587-023-01931-4)

- Klein D, Palla G, Lange M, Klein M, Piran Z, Gander M, et al. Mapping cells through time and space with moscot. Nature. 2025, 638(8052), 1065–1075. [DOI](https://doi.org/10.1038/s41586-024-08453-2)

- Lai HG, Sadria M. LineageSim: A Single-Cell Lineage Simulator with Fate-Aware Gene Expression. bioRxiv preprint. 2026. [DOI](https://doi.org/10.64898/2026.02.08.704635)

- Lange M, Bergen V, Klein M, Setty M, Reuter B, Bakhti M, et al. CellRank for directed single-cell fate mapping. Nature Methods. 2022, 19(2), 159–170. [DOI](https://doi.org/10.1038/s41592-021-01346-6)

- Li L, Bowling S, McGeary SE, Yu Q, Lemke B, Alcedo K, et al. A mouse model with high clonal barcode diversity for joint lineage, transcriptomic, and epigenomic profiling in single cells. Cell. 2023, 186(23), 5183–5199.e22. [DOI](https://doi.org/10.1016/j.cell.2023.09.019)

- Oren Y, Tsabar M, Cuoco MS, Amir-Zilberstein L, Cabanos HF, Hütter J-C, et al. Cycling cancer persister cells arise from lineages with distinct programs. Nature. 2021, 596(7873), 576–582. [DOI](https://doi.org/10.1038/s41586-021-03796-6)

- Poscablo DM, Worthington AK, Smith-Berdan S, Rommel MGE, Manso BA, Adili R, et al. An age-progressive platelet differentiation path from hematopoietic stem cells causes exacerbated thrombosis. Cell. 2024, 187(12), 3090–3107.e21. [DOI](https://doi.org/10.1016/j.cell.2024.04.018)

- Raj B, Wagner DE, McKenna A, Pandey S, Klein AM, Shendure J, et al. Simultaneous single-cell profiling of lineages and cell types in the vertebrate brain. Nature Biotechnology. 2018, 36(5), 442–450. [DOI](https://doi.org/10.1038/nbt.4103)

- Ratz M, von Berlin L, Larsson L, Martin M, Westholm JO, La Manno G, et al. Clonal relations in the mouse brain revealed by single-cell and spatial transcriptomics. Nature Neuroscience. 2022, 25(3), 285–294. [DOI](https://doi.org/10.1038/s41593-022-01011-x)

- Rodriguez-Fraticelli AE, Weinreb C, Wang S-W, Migueles RP, Jankovic M, Usart M, et al. Single-cell lineage tracing unveils a role for TCF15 in haematopoiesis. Nature. 2020, 583(7817), 585–589. [DOI](https://doi.org/10.1038/s41586-020-2503-6)

- Schiebinger G, Shu J, Tabaka M, Cleary B, Subramanian V, Solomon A, et al. Optimal-Transport Analysis of Single-Cell Gene Expression Identifies Developmental Trajectories in Reprogramming. Cell. 2019, 176(4), 928–943.e22. [DOI](https://doi.org/10.1016/j.cell.2019.01.006)

- Setty M, Kiseliovas V, Levine J, Gayoso A, Mazutis L, Pe’er D. Characterization of cell fate probabilities in single-cell data with Palantir. Nature Biotechnology. 2019, 37(4), 451–460. [DOI](https://doi.org/10.1038/s41587-019-0068-4)

- Storm P, Zhang Y, Nilsson F, Fiorenzano A, Krausse N, Åkerblom M, et al. Lineage tracing of stem cell–derived dopamine grafts in a Parkinson’s model reveals shared origin of all graft-derived cells. Science Advances. 2024, 10(42), eadn3057. [DOI](https://doi.org/10.1126/sciadv.adn3057)

- Street K, Risso D, Fletcher RB, Das D, Ngai J, Yosef N, et al. Slingshot: cell lineage and pseudotime inference for single-cell transcriptomics. BMC Genomics. 2018, 19(1), 477. [DOI](https://doi.org/10.1186/s12864-018-4772-0)

- Strunz M, Simon LM, Ansari M, Kathiriya JJ, Angelidis I, Mayr CH, et al. Alveolar regeneration through a Krt8+ transitional stem cell state that persists in human lung fibrosis. Nature Communications. 2020, 11(1), 3559. [DOI](https://doi.org/10.1038/s41467-020-17358-3)

- Velten L, Haas SF, Raffel S, Blaszkiewicz S, Islam S, Hennig BP, et al. Human haematopoietic stem cell lineage commitment is a continuous process. Nature Cell Biology. 2017, 19(4), 271–281. [DOI](https://doi.org/10.1038/ncb3493)

- Weiler P, Lange M, Klein M, Pe’er D, Theis F. CellRank 2: unified fate mapping in multiview single-cell data. Nature Methods. 2024, 21(7), 1196–1205. [DOI](https://doi.org/10.1038/s41592-024-02303-9)

- Weinreb C, Rodriguez-Fraticelli A, Camargo FD, Klein AM. Lineage tracing on transcriptional landscapes links state to fate during differentiation. Science. 2020, 367(6479), eaaw3381. [DOI](https://doi.org/10.1126/science.aaw3381)

- Weinreb C, Wolock S, Tusi BK, Socolovsky M, Klein AM. Fundamental limits on dynamic inference from single-cell snapshots. Proceedings of the National Academy of Sciences. 2018, 115(10), E2467–E2476. [DOI](https://doi.org/10.1073/pnas.1714723115)

- Xie L, Liu H, You Z, Wang L, Li Y, Zhang X, et al. Comprehensive spatiotemporal mapping of single-cell lineages in developing mouse brain by CRISPR-based barcoding. Nature Methods. 2023, 20(8), 1244–1255. [DOI](https://doi.org/10.1038/s41592-023-01947-3)

- Yeo GHT, Saksena SD, Gifford DK. Generative modeling of single-cell time series with PRESCIENT enables prediction of cell trajectories with interventions. Nature Communications. 2021, 12(1), 3222. [DOI](https://doi.org/10.1038/s41467-021-23518-w)

- Zhang S, Afanassiev A, Greenstreet L, Matsumoto T, Schiebinger G. Optimal transport analysis reveals trajectories in steady-state systems. PLOS Computational Biology. 2021, 17(12), e1009466. [DOI](https://doi.org/10.1371/journal.pcbi.1009466)
