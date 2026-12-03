# Protocol: an independent benchmark of fate-probability methods against clonal outcomes

This protocol fixes every choice of the benchmark before any outcome on the confirmation data is scored: the methods
and how they are run, the datasets and how their truth is built, the scores, the three claims with their thresholds
and decision rules, the number of runs, and what happens when something does not go to plan. It is written to be read
on its own. Its fixed version is this file together with the files it names in section 13 (each tool's settings grid,
each tool's native workflow, and the code at one commit), all identified by their hashes. Section 12 lists what was
already known when it was fixed.

## 1. Purpose and questions

Several computational methods assign to each cell of a single-cell RNA-sequencing snapshot a probability for each of
the fates the cell could take. We call such an assignment a cell's *fate shares*: one non-negative number per fate,
summing to one. A cell's *propensity* for a fate is its true probability of reaching that fate, which the fate shares
estimate. Lineage tracing gives an independent check. When cells carry heritable barcodes, the cells that share a
barcode form a *clone*, and the fates that a clone's cells reach later show what an earlier member of the clone went on
to do. This benchmark compares the fate shares of eleven published methods with such clonal outcomes, on datasets and
simulations that played no part in designing it.

It asks five questions.

- **Accuracy and calibration.** How close are the fate shares to the clonal outcomes, between a floor that needs no
  method and the best that the cell's measured state allows? Are the shares probabilities, in the sense that cells
  given 0.7 for a fate reach it in 70% of cases?
- **Stability.** How much do the shares move when nothing biological changes (a different subsample of cells, a
  different random seed, a different root cell), and which step causes it?
- **Abundance and propensity.** How far do the shares of progenitor cells follow the number of cells in a lineage, and
  can any method tell an under-sampled lineage from a less favoured one?
- **Commitment.** Do the shares separate the fates earlier or later along differentiation than the clones do?
- **Cost and requirements.** How long does each method take, how much memory does it need, and what inputs does it
  require?

Three of these questions are posed as claims with decision rules (section 9). The others are answered descriptively,
with intervals, for every method and dataset.

**Declared interest.** The authors develop one of the entrants, scRL. It enters as released (version 2.0.0 of the
Python package `scrl-fatedecision` on PyPI, archived at Zenodo, doi 10.5281/zenodo.24485926), frozen at that release.
No variant of it is developed for this benchmark, it is run by the rules that hold for every entrant, and it receives
the same budget of time, memory and attempts.

## 2. Data

### 2.1 Discovery and confirmation

The datasets are divided once, before any method is scored on them.

- **Discovery data** are the two datasets on which the questions and the harness were developed: the barcoded
  haematopoietic culture of Weinreb et al. 2020 (the LARRY in-vitro experiment, in the 49,116-cell processed file
  distributed with the CoSpar package; below, *the culture*), and the CellTag reprogramming time course of Biddy et al.
  2018 (18,803 cells, CoSpar's processed file; below, *CellTag*). Simulations made with the seeds used during
  development are discovery data too. Every number quoted from data in this protocol comes from discovery data.
- **Confirmation data** are every other dataset, and simulations with new seeds. Before this protocol was fixed, only
  what the inclusion rules need was read from them: the numbers of cells, time points, cell annotations and clones.
  No method was run on them, no reference was trained on them, and no outcome was scored.

A ledger lists, for every dataset and split, what read it and when (`notes/benchmark/LEDGER.md`). It continues through
the benchmark.

### 2.2 Tiers

- **Tier 1** holds the datasets in which clones link profiled early cells to the fates their relatives reach at a
  later time point. They serve every question and every claim.
- **Tier 1b** holds single-time designs, in which clone-mates are profiled in the same sample. They serve accuracy and
  calibration only, are analysed apart, and no claim's verdict rests on them. The time tier, which needs sampling times,
  is not run on them.
- **Tier 2** holds differentiation datasets without clones. Having no truth, they serve stability and the response to
  abundance, and widen the biological systems in which those are measured. They do not serve the cost question, whose
  timed runs are the accuracy runs of tiers 1 and 1b (section 8.3).

### 2.3 Inclusion rules

A dataset enters tier 1 when all of the following hold.

1. A public processed expression matrix with clone labels and a cell annotation exists.
2. The annotation names at least two end states (mature cell types or outcomes) that can serve as fates.
3. At least 50 clones each hold a cell in a progenitor state at an early time point and at least two cells in an end
   state at a later time point (the primary minimum of section 4). These are the dataset's *analysed clones*, less any
   set aside (section 2.6). The number 50 was set from the precision measured on the discovery data: at 50 clones, an
   entrant's skill has a 95% interval of about ±0.22, and the interval widens quickly below it (±0.26 at 40 clones,
   ±0.30 at 30). The decision is made at the primary minimum; the sensitivity analysis at a minimum of 5 later cells
   uses the same datasets, with each dataset's number of clones at 5 printed beside its results.
4. On the dataset's analysed clones, the reference trained on clones (section 3.3) has a skill whose 95% interval lies
   above 0. This shows that the clones are numerous and informative enough for cell state to predict fate at all. The
   condition is computed once per dataset, by the protocol's script, before any entrant's score on that dataset is
   read, and the result is entered in the ledger. A dataset that fails it is reported outside every verdict.

A dataset enters tier 1b under the same rules, with "at a later time point" replaced by "in the same sample". A
dataset enters tier 2 when a public processed matrix has an annotation that names a start population and at least two
end populations.

### 2.4 The datasets

The counts below were read from each file's cell metadata for the inclusion check. A clone is counted when it meets
point 3 of section 2.3 with at least 2, or at least 5, later end-state cells. The short names in brackets identify the
datasets in the code and in the set-aside rule (section 2.6).

**Tier 1.**

| Name | System | Design (time points: cells) | Cells | Clones, ≥ 2 / ≥ 5 |
|---|---|---|---|---|
| In vivo (Weinreb et al. 2020) [`invivo`] | mouse haematopoiesis: cells barcoded in culture, transplanted into 12 mice | days 2, 9, 16: 19,045 / 80,614 / 82,514 | 182,173 | 451 / 269 |
| Cytokine (Weinreb et al. 2020) [`cytokine`] | mouse haematopoiesis: one barcoded culture split into five media at day 2 | days 2, 4, 6: 15,728 / 23,402 / 25,945 | 65,075 | 825 / 381 |
| CellTag-multi, LSK (Jindal et al. 2023) [`ctm_lsk`] | mouse haematopoiesis, culture | days 2.5 and 5 | 61,695 | 460 / 258 |
| CellTag-multi, iEP (Jindal et al. 2023) [`ctm_iep`] | fibroblast-to-iEP reprogramming | days 3, 12, 21 (and day 0, unbarcoded) | 226,614 | 311 / 111 |
| CREST (Xie et al. 2023) [`crest`] | mouse ventral midbrain | E11.5 cells; their sisters after 7 days in organoid culture | 47,893 | 518 / 238 |
| Cord blood (Gao, Barile et al. 2025, the data of LineageFlow) [`cordblood`] | human haematopoiesis, culture | days 3, 10, 17: 6,633 / 6,942 / 11,310 | 24,885 | 97 / 46 |

- **Beside tier 1, outside every verdict:** Watermelon (Oren et al. 2021; lung-cancer cells under osimertinib)
  [`watermelon`]; 56,419 cells; 1,154 / 583 clones. Its end states are three gates of a cell-cycle reporter, each
  sequenced as its own sorted sample, so a clone's composition over them is shaped by the sort. Every claim is reported
  with and without it.
- **Only one tier-1 dataset comes from a biological system absent from the discovery data:** CREST (ventral midbrain).
  The others are new experiments in the discovery systems (haematopoiesis and reprogramming). Every claim's estimate
  for CREST is printed on its own line, with its interval.

**Tier 1b:** the transplant clones of Rodriguez-Fraticelli et al. 2020 [`rodriguez`] (32,196 cells; 196 / 118
clones), DARLIN (Li et al. 2023) [`darlin`] (10,802; 137 / 51), scGESTALT (zebrafish brain) [`scgestalt`] (58,492; 133
/ 77; a clone there is an edited allele, which marks a branch from early embryogenesis rather than one progenitor's
progeny), TREX (mouse forebrain) [`trex`] (62,388; 169 / 47) and iTracer (human cerebral organoids) [`itracer`]
(44,275; 451 / 194). CARLIN (18 / 15 clones) enters only if it meets the minimum, which it does not by these counts.

**Tier 2:** human CD34+ bone marrow (Setty et al. 2019) [`setty`] (5,780 cells); pancreatic endocrinogenesis (GEO
GSE132188) [`pancreas`] (2,531); dentate gyrus neurogenesis (GSE95753) [`dentate`] (18,213); alveolar regeneration of
the lung (GSE141259) [`lung`] (24,882); young and old mouse haematopoiesis (GSE255019) [`hemato`] (22,602). None holds
clones, so no outcome of them can be scored. Each is built from its public record by a script on the machine that runs
the matrix: `setty` from CellRank's file of Setty et al. (figshare 35826944, the same size as the workstation's copy);
`pancreas` and `lung` from CellRank's files (figshare 25060877 and 25038224); `dentate` from the La Manno et al. loom
file that scVelo reads (pklab.med.harvard.edu, DentateGyrus.loom); `hemato` from GEO GSE255019's counts, barcodes,
features and annotation table. The workstation's copies of the last four were converted from such records by steps that
were not recorded, so they are not used. A dataset whose public record cannot be fetched, or does not hold the
annotation named in section 14, is left out, and that is reported. The myeloid progenitors of Paul et al. 2015 do not
enter.

**Assessed and not included.** The search covered the processed files of the single-cell lineage-tracing database
scLTdb (Zenodo record 12176634), the repositories of the Klein laboratory, GEO, and the datasets named by the methods'
own papers. Every candidate and its verdict is in the dataset table (`notes/benchmark/A2_DATASETS.md`). Not included:
SISBAR (its barcode lists chain most barcoded cells together, and the file holds no per-cell barcode counts to separate
them), the lung clones of Hurley et al. 2020 (no clone holds a progenitor-state cell), PolyloxExpress (no end state in
the files), TrackerSeq (no clone label in the processed object), KP-Tracer (no terminal state in the annotation), and
the worm embryo atlas (an invariant lineage rather than clones: a different kind of truth).

### 2.5 Definitions within each dataset

The appendix (section 14) fixes, for each dataset, from the source's own annotation: the early time point and its
progenitor states, the later time points and their end states, the clone and the cohort, and any stated sampling
design. The rules behind them are general.

- **A cohort** is a population of cells that was barcoded separately: a separate culture, animal or experiment at the
  time of barcoding. Cells that share a barcode across cohorts are a barcode collision, not a clone, and are split into
  one clone per cohort. A design that divides a barcoded population afterwards (the cytokine experiment's five media,
  the in vivo experiment's recipient mice) keeps each clone whole across the parts. The split matters in the in vivo
  experiment: 233 of its clone labels are shared between its two independently barcoded Lin−Kit+Sca1hi cultures of
  about 11,000 clones each, which implies a barcode library of about 520,000 (11,000² / 233), the published size of
  this library. Split by cohort, the dataset has 451 analysed clones at the primary minimum and 269 at 5 (527 and 331
  counted without the split). The same arithmetic gives a limit of the truth that no rule can remove: within one cohort
  of n clones about n² / (2 × 520,000) pairs of clones carry the same barcode by chance and are read as one clone, about
  n / 520,000 of the clones. That is about 2.2% in each in vivo culture (11,366 and 11,576 clone labels), 1.1% in the
  culture (5,857) and 1.0% in the cytokine experiment (5,257).
- **The start population** is the cells annotated with the dataset's progenitor states, and the **end populations**
  are the cells annotated with each end state, at any time point.
- **Fates.** An end state is a fate of a dataset only if its end population holds at least 30 cells in the snapshot as
  drawn (section 2.7), before any perturbation. The number was set before the end populations at the limit were
  counted, and it equals CellRank's default size of a terminal state. A smaller end population is not a fate: its cells
  stay in the snapshot, in neither the start nor an end population, and a clone's later cells in it count neither
  towards the clone's composition nor towards the minimum of later end-state cells. The snapshot is drawn with every end
  state counting towards that minimum; the fates are then read off the drawn snapshot, and nothing is drawn again. The
  rule is not applied again on perturbed snapshots. The loader counts each end population before any run and enters the
  counts in the ledger. At the limit, the end states that are not fates are: the cytokine experiment's Eos and pDC2 (29
  and 14 cells as drawn); CellTag-multi LSK's Mast (18); scGESTALT's pineal gland and statoacoustic ganglion (7 and 8);
  and, in the cytokine experiment's media, pDC2 in each and Eos, cDC or pDC1 where they fall below 30
  (`results/benchmark/stagec/fates_at_limit_L12000.md`). Over the fates, the cytokine experiment has 824 / 374 analysed
  clones (825 / 381 over every end state); every other dataset keeps the counts of section 2.4.
- **Scored cells.** In tier 1, the cells of the early time point in a progenitor state whose clone (within its cohort)
  has at least the minimum number of end-state cells at the later time points (section 4); cells at the last time
  point are never scored, so the methods that need sampling times are not asked for estimates their design cannot
  give. In tier 1b, the progenitor-state cells whose clone has at least the minimum number of end-state cells in the
  same sample. In tier 2, which has no clones, the cells of the start population.
- **A stated sampling design.** Where the source states that some populations were profiled at known fractions, the
  clonal outcomes are thinned by the same factors as the snapshot. The primary truth stays the composition as observed.
  A reweighted truth is reported beside it (the in vivo experiment: about 10% of Gr1+ cells and 50% of Ter119+ cells
  were profiled at harvest, so cells annotated Neu or Mono weigh 10 and cells annotated Ery weigh 2), without the noise
  correction of section 5.2, which assumes unweighted counts.
- **The cytokine experiment.** Each medium's snapshot holds the day-2 cells (which belong to no medium) and that
  medium's later cells, and the rule for fates applies to it. A medium enters the analysis of section 9.3 only if it
  has at least two fates and meets the minimum number of clones on its own, after the set-aside, which is the
  dataset's (the same clones in every medium); a pair of media is compared over the fates they share. At the limit, the
  Epo and SCF media hold 47 and 33 analysed clones after the set-aside, below the minimum of 50, so they enter no
  estimate, and that is printed with their counts.
- **Expression as stored.** Where a file stores counts (integer values), each cell is first scaled to the median total
  count (scanpy's `normalize_total` at its default) before the log transform of section 3.6; where it stores
  normalised values, they are used as stored. The loader of each dataset records which applies, before any run; the
  native arm's steps that need raw counts run only where the file stores them.

### 2.6 The set-aside of clones, and the development half on confirmation data

In every confirmation dataset with clonal truth, a quarter of the clones is set aside for a later, one-time test of a
method that does not yet exist. A clone is set aside when the first eight hexadecimal digits of the SHA-256 hash of the
UTF-8 text `<short name>|<cohort>|<clone label>` (the short name of section 2.4; the cohort's label as stored, or empty
where a dataset has one cohort; the clone label as stored, written as text), read as an integer, are divisible by 4.
Set-aside clones are never scored and never used to train a reference; their cells stay in the data as unlabelled cells,
and where the snapshot is limited they are drawn like any other unscored cell (section 2.7). The in vivo experiment's
cohort labels are A, B and LK (section 14). A dataset is given a set-aside only if it keeps at least 50 analysed clones
after it; otherwise it has none, and that is recorded. The set-aside is decided once per dataset, at the primary minimum
of later end-state cells with every end state counting, and the same clones are set aside in every analysis of the
dataset, the sensitivity analysis at 5 later cells and each medium of the cytokine experiment included, so that no
analysis scores a clone held for the later test; the counts at 5 after the set-aside are printed as they then are, below
50 where they fall there (cord blood 33, DARLIN 34, TREX 37). Keeping three quarters widens every interval by about
√(4/3), 15%.

Where a method that uses clone labels must be given some clones only (LineageOT, section 3.3), its *development half*
on a confirmation dataset is the clones, not set aside, for which the same hash of `<short name>|<cohort>|<clone
label>|development` ends its first eight hexadecimal digits in an even number; it is scored on the cells of the other
clones.

### 2.7 The size of a snapshot

Each snapshot, of every dataset of every tier and the discovery data included, is limited to L = 12,000 cells. Every
scored cell is kept, the other cells are drawn at random with seed 0, and the truth is taken from the full data. Where
the scored cells exceed half of L (Rodriguez et al., 7,352 after the set-aside), each clone keeps at most m of its
scored cells, drawn at random with seed 0, m being the largest number that brings them to at most L/2 (for Rodriguez
et al., 197 per clone and 5,998 in all); every clone stays, and each clone counts once in every score. The benchmark's
results are therefore stated for snapshots of at most 12,000 cells. Because the limit keeps every scored cell, it is not
a proportional sample: for each limited dataset the protocol's script prints the share of scored cells among the cells
of their time point before and after the limit. The draw and the rules of sections 2.5 and 2.6 are code
(`benchmark/confirm/snapshot.py`), and the loaders build every snapshot with it.

- **Why 12,000.** PBA's dense algebra makes its time grow with the cube of the number of cells and its memory with the
  square, so the limit decides what the matrix costs. At a limit of 49,116 cells (the culture's size), PBA and
  StationaryOT reach the memory cap on nearly every tier-1 dataset, and FateCompass covers fewer than half of the
  scored cells; claim 2 would then have at most one eligible dataset (claim 1 would keep a verdict, through tier 2 and
  cord blood). The eligibility counts of section 9 were kept and the limit was lowered instead. The rule that fixed it
  was written before the runs that confirmed it: PBA and StationaryOT each finish on CellTag and on the culture limited
  to 12,000 cells, alone at 8 threads, within 25 minutes and 12 GiB. They did: PBA in 3:49 and 3:45 with peaks of 9.7
  and 9.8 GiB, StationaryOT in 0:53 and 0:22 with 5.6 GiB. No run at L needs the 32 GiB cap. The size also avoids
  exactly 5,000 and 10,000 cells at L and at half of L, where FateCompass's code fails (section 3.7).
- **What the limit removes, shown beside.** Every entrant is run once at the defaults, in the matched-input arm, at
  49,116 cells on four datasets: the culture, the cytokine experiment, CellTag-multi LSK, and CREST at its full 47,893
  cells. A run that does not finish there is the entrant's scaling result. From those runs, claim 2's quantities are
  printed over the entrants that finish, beside the same entrants' quantities at L (section 9.2). No verdict is drawn
  from any of these runs, and no run is made at a dataset's full size beyond 49,116 cells. No perturbed run is made at
  49,116 cells, so claim 1 is stated for snapshots of at most 12,000 cells only.

### 2.8 Simulations

Three generators give data whose true fate probabilities are known. Each writes its datasets in the same layout as
the real data (with the shared inputs of section 3.6), so every entrant reads them through the same interface, and
each records, for every cell, its true probability (`truth.npz`) beside the clone readout built by the rule of section
4.

- **Wright–Fisher with clones** (ours; `benchmark/sims/wf_clones.py`). Each cell carries a commitment vector over K = 3
  fates held by M = 100 units, which evolves by Wright–Fisher steps (a multinomial draw of M units from the current
  vector, divided by M). The vector is a bounded martingale absorbed at the corners, so a cell's true fate probability
  is its own vector. A cell at progress t along the trajectory has taken round(G t²) steps, with G = 400 (an earlier
  generator of the authors used 250; there the clone readout overstated commitment, with a slope of 1.08 on the truth,
  against 0.99 at 400). Cells divide every 50 steps, and both daughters inherit the mother's vector and clone and then
  evolve independently. The early sample is taken just after the first division, so a scored cell's later relatives
  descend from its sister, split at the sample itself, and its clone readout is an unbiased view of its own vector.
  The later samples observe cells by progress bins, never by fate. Expression is 50 dimensions: a fixed curve of
  progress, plus s times a fixed projection of the commitment vector, plus Gaussian noise; s is the *visibility* of
  propensity in state (s = 0: hidden). About 5,900 cells and 150 scored clones per dataset.
- **A diffusion on a branching potential** (ours; `benchmark/sims/branching_diffusion.py`). A two-dimensional latent
  position follows a Langevin diffusion on a potential with one start basin and K = 2 end basins. A cell's true fate
  probability is its committor, the probability of reaching each end basin first, solved numerically on a grid of
  spacing 0.025 from the backward Kolmogorov equation (absorbing basins, reflecting outer walls; checked against Monte
  Carlo absorption). Cells divide and their daughters inherit position and clone. Expression is a fixed smooth
  nonlinear map of the latent position to 50 dimensions plus noise, and visibility v mixes the lateral coordinate
  with an independent inherited nuisance coordinate (v = 0: hidden). About 6,500 cells and 140 scored clones per
  dataset.
- **LineageSim 0.1.2** (Lai and Sadria 2026; not ours; `benchmark/sims/lineagesim_clones.py` adapts its output). It
  grows a tree of cells, draws each committed clade's fate at one commitment depth with a fixed class probability, and
  lets every ancestor's expression drift with its realised share of fate-1 descendants, with strength β (its
  visibility). Its truth is that realised share. A clone here is the descendants of the scored cell's parent. *Its
  caveat:* every progenitor has the same propensity (the class probability), and expression carries the realised
  future rather than a propensity, which may favour classifiers over walk-based methods. It therefore cannot serve
  claim 2: there is no per-progenitor propensity against which commitment could be read, and its clone readout follows
  the clone's root rather than the cell. It serves claims 1 and 3, with the caveat stated beside every result. Nor
  has it a hidden level for claim 3's check: at β = 0 expression still follows the tree and fates are drawn per
  clade, so the end cells near a progenitor show its relatives' realised fates, and a method can tell a change of
  those fates from a change of sampling with nothing of propensity in state; its results at β = 0 are reported beside,
  with this reason. About 4,300 cells and 100 scored clones per dataset.
- **The two families of each claim.** Claim 2 rests on Wright–Fisher and the diffusion. Claims 1 and 3 rest on
  Wright–Fisher and LineageSim, so that one of the two is not ours, and the diffusion is reported beside them. The
  agreement condition of section 9 applies to the two families of each claim.
- **Triplets for claim 3,** from one seed: a base member; a member whose propensity for one fate at the progenitors is
  halved (Wright–Fisher: fate 0's share of the start vector, 1/3 to 1/6; the diffusion: a tilt of the potential at the
  branch, fate 0's committor at the start basin 0.50 to 0.25; LineageSim: fate 1's class probability, 0.5 to 0.25, so
  that fate 0's rises from 0.5 to 0.75); and a member with the base propensity sampled as the changed member is (the
  thinned member). In Wright–Fisher and the diffusion, the thinned member is the base population observed, at every
  sample, at the changed member's realised numbers per label (each fate past the decision, and the cells before it) and
  progress bin: in each such class, the base cells with the smallest of the uniforms the members share. What a bin of
  the base population cannot supply is taken from the nearest bins of the same label, and any shortfall is recorded with
  the member. At the early sample only the cells with an end label are matched, per fate and progress bin. They are end
  cells for every entrant, and in the diffusion about two fifths of the early sample, so leaving them at the base
  member's numbers would give the thinned member a mix of end cells that the changed member does not have. The early
  cells without an end label are the progenitors (section 9.3), and they keep the base member's observation, so that
  they are the same cells in all three members (the changed member observes the same cells there, with its own states).
  The progenitors themselves are what the thinned member cannot match. In Wright–Fisher the members share their
  structure, so the changed member's early cells without an end label are nearly the same cells as the base member's
  (between 1% fewer and 2% more on the development seeds), and at s = 0 they show the same expression. In the diffusion
  the tilt changes the kinetics, and v = 0 hides the lateral coordinate only: the changed member has 9 to 14% more of
  them, and they lie further along the trunk (mean forward coordinate 1.24 to 1.33 against 1.16 to 1.24 on the four
  development seeds, a difference on each). So in the diffusion the progenitors' states differ between the changed and
  the thinned members, and no thinning removes it; claim 3's check therefore conditions Wright–Fisher only (section
  9.3). The numbers are recorded with each member. The early sample is where a base population can run short, as it is
  observed at a high rate there: in four of the 24 Wright–Fisher development members (three seeds) it held 2 to 6 fewer
  end cells of one fate than the changed member observed, 14 cells in all (3 at the calibrated level, 11 at the hidden).
  In LineageSim, whose members share one tree and so the same uncommitted cells, the committed cells are observed at the
  changed member's expected numbers per depth and fate. Claim 3's quantities are read on fate 0 (with two fates, the
  other fate gives the same ratios).
- **Visibility levels:** hidden (s = v = β = 0); a level calibrated so that the reference trained on clones reaches the
  skill it reaches on the culture at full size (49,116 cells), 0.373, measured at the culture's number of scored clones
  (about 1,000; LineageSim at its own size of about 100, as its early clones do not grow with the size of the tree):
  s = 0.39 for Wright–Fisher, v = 0.59 for the diffusion and β = 0.40 for LineageSim, each interpolated between the
  grid's neighbouring values on two development seeds (`results/benchmark/stagec/visibility_calibration.json`); and a
  higher level (s = 1, v = 1, β = 0.5). The calibration used development seeds only, and no entrant was run on simulated
  data for it. Every claim is read at the calibrated level; the hidden level serves claim 3's check in Wright–Fisher
  (section 9.3), and the higher level is reported beside.
- **Seeds.** Development used Wright–Fisher seeds 0–5 (and 6–17 at the hidden level, for the seven claim entrants),
  diffusion seeds 0–3 and LineageSim seeds 0 and 3–5. The confirmation simulations use new seeds, never used before: for
  accuracy, seeds 1001 to 1030 of each generator; for claim 1, Wright–Fisher seeds 1001 to 1010 and LineageSim seeds
  1001 to 1030 (section 9.1); for claim 3's triplets, seeds 1001 to 1045 at the calibrated level in each generator, 1001
  to 1045 at the hidden level in Wright–Fisher (the check of section 9.3), and, beside, 1001 to 1010 for the hidden
  level in the diffusion, the higher level in each generator, LineageSim at β = 0, and moscot and Waddington-OT at the
  calibrated level. A rerun after a corrected fault uses seeds from 1046 on. The numbers were fixed from the spread
  between the development seeds (section 12).
- **Runs on simulated data.** Every entrant is run for accuracy on the base member of each seed's triplet at the
  calibrated level (seeds 1001 to 1030), each run made once and serving both: the claim entrants' runs there are the
  triplets' own, and so are moscot's and Waddington-OT's on seeds 1001 to 1010. A base member is the dataset that its
  seed gives alone: generated alone, on 8 cores, it is the same in every data file. Claim 3's seven entrants run on the
  triplets, and two tools of the time tier (moscot and Waddington-OT; PRESCIENT is run for accuracy only) on the
  triplets beside; claim 1's four entrants on the UMAPs and draws of its seeds. Slingshot and PRESCIENT are run for
  accuracy only (section 3.2). The simulations' accuracy tables print, beside each entrant's skill, the correlation of
  its shares with the true probabilities and its mean share per fate, so that a method that ranks the progenitors well
  but sets its level wrongly is seen as such.
- **What the readout is in simulations.** Cells of one clone share their path until their next division, so the clone
  readout is over-dispersed against the multinomial sampling that the noise correction of section 5.2 assumes; the
  correction is therefore approximate there, and every simulated score is also computed against the true
  probabilities.

## 3. Entrants and references

### 3.1 Inclusion rule

A method enters when all of these hold:

- it returns, for each cell, a share for each of at least two given fates;
- it runs from an expression matrix, with the start and end states supplied to every entrant alike;
- it has a public implementation that installs and runs on the smallest discovery dataset within a fixed effort of
  three installation attempts, each with a fix of an allowed kind (a missing dependency, a version pin current at the
  tool's release, an environment of its own);
- one run on that dataset fits in 30 minutes and 32 GB of memory.

The entrant set was fixed by these checks on one workstation (24 CPU cores, Intel Core Ultra 9 275HX; 60 GB of memory;
one GPU with 24 GB, NVIDIA RTX 5090 Laptop). The matrix runs on the same workstation, beside its owner's own use. A
method that cannot be installed or run within these limits is listed with the reason. That is a result, reported in the
paper's table of tools that did not enter.

### 3.2 The entrants

Eleven tools in eight classes. *Snapshot entrants* use one snapshot of expression; the *time tier* also uses the cells'
sampling times.

| Class | Tool and version | Input beyond expression and the start and end populations |
|---|---|---|
| Graph absorption | CellRank 2.4.0 (pseudotime kernel) | a pseudotime |
| Graph absorption | Palantir 1.4.6 | a start cell |
| Graph absorption | Population balance analysis (PBA), commit ad85593 | — |
| Graph walks | FateCompass, commit dd0af70 | a start cell |
| Snapshot transport | StationaryOT 0.0.14 | — |
| Classifiers | STEMNET 0.1 | — |
| Principal curves | Slingshot 2.20.0 | — |
| Grid on an embedding | scRL 2.0.0 | a two-dimensional embedding |
| Sampling times (time tier) | moscot 0.5.2 | sampling times |
| Sampling times (time tier) | Waddington-OT 1.0.8.post2 | sampling times |
| Generative (time tier) | PRESCIENT 0.1.0 (on the GPU) | sampling times |

- **Which entrants enter which question.**
  - Slingshot is scored on accuracy only. Its curve weights are near 1/L for cells that all L curves share, whatever
    the data, so for progenitors claim 2 would hold by construction and its response to abundance would be 0. It is
    not rerun on perturbed snapshots, on real or simulated data: it is outside every claim, and at about four minutes a
    run on one core at L its perturbed runs would be about a quarter of the matrix's time. Every table says that it was
    not perturbed, and why.
  - PRESCIENT, the generative entrant, is scored on accuracy only and not rerun on perturbed snapshots: the benchmark
    admits generative methods, which need a GPU and long runs, for the accuracy scores only.
  - Claim 1 compares a method on principal components with the same method on an embedding, so its entrants are the
    snapshot entrants that read coordinates or a neighbour graph: CellRank, Palantir, PBA, FateCompass and
    StationaryOT. scRL works on a two- or three-dimensional embedding only and has no run on principal components;
    STEMNET reads expression alone.
- **CellRank** counts as one tool whatever its kernel. It is run with its pseudotime kernel, which reads the shared
  pseudotime that every snapshot entrant can be given alike; its CytoTRACE kernel is not run, and its connectivity
  kernel is not run alone (one setting of the grid combines it with the pseudotime kernel, section 3.4).
- **Methods that need RNA velocity** (CellRank's velocity kernel, Cytopath, dynamo) are run only on a dataset with
  clonal truth whose file carries spliced and unspliced counts. Each loader checks this before any run and records it.
- **The search.** Every candidate assessed, with its class, inputs, output, source, licence, release and verdict, is in
  the entrant table (`notes/benchmark/A1_ENTRANTS.md`). Two graph-absorption implementations from an earlier analysis
  of the culture by the authors are not carried into the benchmark; the undirected-absorption floor (section 3.3)
  stands for that class's plain form.
- **Tools that did not enter,** with the stage at which they stopped: VIA 0.2.4 (fails to run: it passes a Python
  `zip` to a scipy constructor that rejects it since scipy 1.13.0, before VIA's release); FateID 0.2.2 (over 30 minutes
  at its default of five trees per feature); URD 1.1.1 (over 30 minutes); MultistageOT (over 32 GB); MARGARET (does not
  install within the effort: its builds need an executable stack that the system refuses); scDiffEq 1.1.5 (over 30
  minutes); CoSpar 0.6.0 as a reference (over 30 minutes); LIFT (no release or declared requirements). Assessed on paper
  and excluded by the inclusion rule: MuTrans and STT (membership of attractors, not fates), GPfates (assignment to
  pseudotime trends, not fates; unmaintained dependencies), TIGON, MIOFlow, TrajectoryNet and scNODE (deterministic:
  each cell gets one end, not shares; how TIGON's paper derived its fate shares, and why that is not a released
  output, is in the entrant table). DestinyNet and Deep Lineage, which use clone labels, were assessed as references
  and not installed (reasons in the entrant table).
- **Installation routes.** Each tool's environment is recorded with a lock file. Where the route differs from what the
  tool's documentation recommends, the table of tools says so (CellRank: its documentation recommends the PETSc solver
  libraries above 10,000 cells; they are not installed, and CellRank's own fallback, scipy's GMRES, is used).

### 3.3 References, never ranked with the entrants

- **Floors** that need no method: *abundance*, which gives every cell the end populations' relative sizes in the
  snapshot; the nearest end-population *centroid* in principal-component space; and *undirected absorption*, the
  probability that a random walk on the shared neighbour graph, without direction, reaches each end population first.
- **The reference trained on clones,** which estimates what cell state alone allows: a k-nearest-neighbour regression
  (k = 15) from the shared principal components to the clonal composition, cross-fitted by clone in five folds (seed 0),
  so that no cell's own clone informs its prediction. It is trained on the analysed clones at the primary minimum.
  Known answers: no skill where only the clone label carries fate and sister cells are close in state (−0.37), while
  the same regression cross-fitted by cell leaks (+0.27); skill 0.88 where state determines fate.
- **LineageOT 0.2.0,** the one published method using clone labels that runs within the limits. It is given the clones
  of a development half only (on the culture, the half of section 3.5; elsewhere, the half of section 2.6) and scored on
  the other clones' cells, beside the reference trained on clones over the same cells; there, each entrant's c_ref
  (section 5.7) is also computed against LineageOT.

### 3.4 Arms

- **The matched-input arm at the tools' defaults is the primary arm.** Every entrant reads the same shared inputs
  (section 3.6) and runs with every argument at the default of its released functions; an argument without a default
  takes the value of the documentation's own example, the only value the documentation gives (StationaryOT's entropic
  regularisation, 0.025 times the mean cost, and time step 0.25; PBA's source rate, 0.2 on each start cell). Nothing in
  this arm is tuned. The verdicts of section 9 come from it.
- **The native arm is reported beside it,** for accuracy and for claim 2, one run per tool and dataset. Each tool runs
  its own documented workflow, from the expression as stored with the genes expressed in at least one cell, and each
  argument of each step takes its value in this order: (1) the steps of the documented workflow; (2) the released
  function's default, which a tutorial's own value does not replace; (3) where the function has no default, a
  recommendation that the documentation states in general terms; (4) where there is only a value set for the
  documentation's example or read off its plots, the shared value where one exists, else the example's value, marked;
  (5) a choice left to the user takes the shared input, and the start and ends enter through the tool's documented
  interface from the shared start and end populations; (6) a step that needs raw counts runs where the dataset stores
  them and is skipped otherwise (the loader records which, section 2.5), and an optional step that needs inputs
  specific to one dataset is not run; (7) no new installation: a missing package takes the documented alternative that
  the installation supports, or else the shared input. Each tool's steps, arguments, values and the line of this order
  that gave each value are tabled in `notes/benchmark/NATIVE_STEPS.md`, which is part of the fixed version. For
  Slingshot, moscot, Waddington-OT and PRESCIENT the native workflow equals the matched one (Slingshot's documentation,
  for example, leaves normalisation and dimensionality reduction to the user, so by point (5) they take the shared
  inputs), and they are run and reported once. PRESCIENT's documentation ends before any fate readout (it simulates
  coordinates only), and the table of tools says so.
- **Every verdict that the native arm can also give is printed for both arms.** A claim is *not robust to the
  pipeline* when the mean of its dataset-level effect over its eligible datasets has the other sign in the native arm
  than in the primary arm, over the same entrants (section 9), whatever its verdict in the primary arm.
- **Settings.** Each tool has a grid of at most 10 settings, the default counted as one
  (`notes/benchmark/SETTINGS_GRID.md`, part of the fixed version, which gives every setting with the documentation
  line it comes from). A setting changes one argument, around the defaults, that the tool's documentation presents as
  the user's choice (a parameter with stated alternatives or a stated range, or a value the documentation's own
  examples set differently), to a documented alternative. It never changes an argument that would replace a shared
  input (the coordinates, the graph, the pseudotime, the root, the start and end cells), and seeds are not settings.
  Four readings complete the rule: options that only choose a solver, a tolerance, an iteration cap or an approximation
  aim at the same estimate and are left to rule 1 (section 8.3); a stated range without named values is tried at the
  midpoints between the default and each end; an argument that acts only when another is off its default is not
  varied; and an argument without a default, for which the arm uses the documentation's example value, is also tried
  at half and twice that value, unless it changes no share (StationaryOT's time step, which without measured growth
  rates leaves every source's mass the same). The grids hold 53 settings: CellRank 5, Palantir 5, scRL 5, StationaryOT
  5, moscot 8, PBA 3, FateCompass 2, Waddington-OT 5, PRESCIENT 3, Slingshot 9 and STEMNET 3. Each grid is run in the
  matched-input arm, as a sensitivity range, on five datasets at the limit of section 2.7: the two discovery datasets
  and the three tier-1 confirmation datasets with the most analysed clones at the primary minimum (the cytokine
  experiment, CREST and CellTag-multi LSK). The setting with the highest skill at the primary minimum on the
  development half of the culture's clones (section 3.5), in the culture's snapshot at the limit, is the *tuned
  setting*; where settings tie, the first in the grid's order (the default first) is taken. It is frozen for all other
  data and reported beside the primary arm on the grid's three confirmation datasets, where its runs exist. No entrant
  is tuned on confirmation data.

### 3.5 The development half of the culture's clones

The culture's clones were split into two halves once, before this benchmark, by a seeded random draw of clone labels
made for an earlier and separately registered analysis of the same culture by the authors
(`results/matrix/splits/larry_clones.json`, read only). Clones that meet the primary minimum of section 4 but not that
analysis's minimum of 5 are split by the same rule and seed (`results/benchmark/stagec/splits/larry_clones_min2.json`).
Tuning reads the development half only; LineageOT is given the development half only.

### 3.6 The shared inputs of the matched-input arm

Computed once per dataset, and again on every perturbed snapshot (section 6), from the expression as stored (section
2.5): log1p-transformed expression; 2,000 highly variable genes (scanpy, Seurat flavour); 50 principal components
(ARPACK, seed 0); a 15-nearest-neighbour graph (seed 0); the start cells (the start population); the *root cell*, the
start cell nearest the start cells' centroid in principal-component space; a diffusion map (15 components) and the
diffusion pseudotime (DPT) from the root; two- and three-dimensional UMAP embeddings (seed 0; minimum distance 0.5 in
three dimensions); and a partition by Leiden clustering (resolution 1, seed 0) of the cells in neither the start nor an
end population, in which groups of fewer than 50 such cells stay unclustered, while the start population and each end
population form their own groups. Each entrant receives the start and end populations through its own documented
interface.

### 3.7 Output rules

Each rule turns a tool's documented output into fate shares over the given ends. Each was fixed from the tool's
documentation, before any score, for the reason given.

- **In general,** a cell's shares are the tool's per-cell output over the given ends, divided by its sum where the
  output is defined only up to scale. A fate the tool does not estimate is *missing*, never zero: if a tool returns no
  value for an end, every row is incomplete and counts as a cell without an estimate (section 5.4), and the fate is
  reported as "not estimated" for that tool and dataset.
- **CellRank:** the end populations are set as terminal states (`set_terminal_states` with the cell sets); the shares
  are its absorption probabilities into them, as returned.
- **Palantir:** each end population receives one terminal cell from Palantir's helper for ends given as populations
  (`find_terminal_states`); the shares are its branch probabilities, as returned.
- **PBA:** the documentation gives no default source-and-sink vector, so the README's bifurcation example is followed:
  a source of 0.2 on each start cell, sinks on the end cells summing to minus the sources' total, and each sink's own
  fate column; the shares are the fate probabilities PBA computes, which already sum to one.
- **FateCompass:** its prior knowledge is the root cell and, for each end population, FateCompass's own number of end
  nodes for the snapshot's size (den: 10 below 5,000 cells, 20 below 10,000, else 50), drawn at random with seed 0 from
  the whole end population, or every cell of an end population with fewer cells than den. Its own rule for ends given
  by cell type takes the first cells by index, which depends on the order of the cells in the file; the draw removes
  that dependence. The tool weights every end node 1/den, so an end's total charge is one, and k/den for an end of
  k < den cells, as in the tool's own rule. For a snapshot of exactly 5,000 or 10,000 cells the tool's code sets no den
  and fails; that is the tool's failure under rule 2 (section 8.3), and the snapshot limit avoids both sizes at L and at
  half of L. The shares are its fate probabilities over the ends, divided by their sum; a cell that no walk visited has
  no estimate.
- **StationaryOT:** the sinks are the end cells and the sources every other cell, as its README describes; the cost is
  the squared Euclidean distance in the shared principal components; the shares are its fate probabilities over the
  ends.
- **STEMNET:** the shares are its posterior probabilities over the ends, as returned.
- **Slingshot:** its output is lineage weights, not probabilities. Each lineage is named by its last cluster; the curve
  weights of the lineages that end in the same end population are summed, and each row is divided by its sum over the
  ends. A cell whose weight lies only on lineages ending outside the end populations has no estimate.
- **scRL:** the shares are its cell values for each end divided by their sum; a cell that reaches no end has no
  estimate.
- **moscot:** the shares are each earlier cell's masses pulled from the end populations at the last time point,
  divided by their sum.
- **Waddington-OT:** the shares are the fate matrix's columns for the given ends, divided by their sum; its additional
  share of mass that reaches no given end ("Other") is reported but not part of the shares.
- **PRESCIENT:** its documentation ends before any fate readout, so the rule stated before any score is used: each cell
  before the last time point is simulated forward by the trained model, the simulated endpoints are labelled by their
  nearest observed end cells at the last time point, and a cell's share of an end is the fraction of its endpoints so
  labelled. The repository's own three-way labelling (which adds "other") is reported beside it.
- **Cells at the last time point** have no estimate from the time tier by design; they are never scored (section
  2.5).

## 4. Truth

For a scored cell, the truth is the composition of its clone's later end-state cells over the end states: the number
of the clone's later cells in each end state, divided by their total n. This is the expected share of a cell's
descendants in each fate, which is also what methods based on cell density estimate. Every scored cell has one truth,
its clone's, whatever the number of its clone's scored cells; the scores then average within each clone and over
clones (section 5.3), so each clone counts once.

- **The minimum number of later end-state cells is 2** (the primary analysis), with 5 as a sensitivity analysis. One
  later cell cannot be corrected for sampling noise (section 5.2), so 2 is the lowest possible minimum, and a lower
  minimum selects less on the outcome. The minimum changes numbers: on the culture at full size (49,116 cells), scRL's
  skill moves from −0.067 at 5 or more later cells to 0.020 at 2 or more. So every verdict, and every entrant's skill,
  is printed at both minima side by side, with the primary named.
- **The size-weighted form** is reported beside the primary one: each clone weighted by its number of later end-state
  cells, instead of counting once.
- **Tier 1b:** the truth of a progenitor-state cell is the end-state composition of its clone-mates in the same sample.
  The cell itself, which is not in an end state, never counts towards its own truth.
- **Simulations:** besides the clonal truth built in the same way, each scored cell's true fate probability is known,
  and every score is also computed against it.

## 5. Scores

**Each clone counts once.** The scores average within each clone and then over clones (section 5.3). Every quantity
pooled over cells instead (the neutrophil-or-monocyte correlation of section 5.5, the calibration slope and curve of
section 5.6, the quantities of section 5.7, the response indices of section 6.3 and claim 3's cytokine slope) weights
each cell by one over the number of its clone's cells in the set of cells the quantity uses, so that each clone also
counts once there. Inside a bootstrap draw of clones, a clone drawn twice enters twice, each copy with these weights;
the functions that take their weights from the clone labels (the response indices and the cytokine slope) are therefore
called on each draw's distinct cells, never on rows duplicated by the draw. Some quantities stay means over cells: the
per-fate Spearman correlation of section 5.5, the change and the spread of section 6.1, and the simulated R_P and R_B of
section 9.3.

### 5.1 The Brier score

For a scored cell with fate shares p and truth y over K fates, the Brier score is B = Σ_k (p_k − y_k)².

### 5.2 The correction for sampling noise

The truth y is itself a sample: n later cells drawn from the clone's own composition π. Under multinomial sampling,
B − Σ_k y_k(1 − y_k)/(n − 1) is an unbiased estimate of Σ_k (p_k − π_k)², the squared distance from the shares to the
clone's own composition. The correction does not depend on p, so an error in it moves every method's corrected score
alike and leaves the differences between methods' scores unchanged (a skill, being a ratio of scores, can still move).

- **Within strata.** A dataset's later cells come in separate samples: a time point and, where the file records it, a
  library or well within it (section 14). A clone's later cells are then a stratified sample, and the correction is
  computed within each stratum s of n_s cells: Σ_s (n_s/n)² Σ_k y_sk(1 − y_sk)/(n_s − 1).
- **A stratum with a single cell.** Its term cannot be estimated from one cell, so the clone's pooled composition over
  all strata is plugged in, with the pooled estimate's own factor n/(n − 1). Where every stratum of a clone holds a
  single cell, every term is plugged in, and the clone's correction is then the pooled one; the printout below covers
  this case too. In 200,000 simulated clones this rule over-corrects slightly (mean error −0.0012, standard error
  0.0003; the exact expectation −0.0013), eight times less than the pooled correction would (−0.0104). For each dataset
  the expected over-correction at its own numbers of cells per stratum is computed and printed as a share of the
  abundance floor's score (on the discovery data, at the primary minimum: 0.5% on the culture and 0.9% on CellTag).
- **The sampling check.** On every dataset with replicate libraries made from one cell suspension, the variance between
  those libraries is compared with that of random splits of the same cells, and the ratio is reported without changing
  any rule. On the culture the ratio is 1.16, and a sensitivity analysis scales the correction by it. Beside it, the
  difference between wells, which received different parts of a clone's early cells, is reported as the divergence of
  sister cells.
- **Skill is reported with and without the correction.**

### 5.3 Skill

The corrected score is averaged within each clone and then over clones. The *skill* is 1 − (mean corrected score of the
method)/(mean corrected score of the abundance floor), both over the same clones. Skill 0 is no better than reading the
end populations' sizes; the reference trained on clones marks what cell state allows. Its 95% interval is the
percentile interval over 2,000 bootstrap draws of clones (seed 0); a draw in which the statistic is undefined makes
the interval undefined. Skill is undefined in a draw whose mean corrected score of the floor is not above 0.

### 5.4 Cells without an estimate

Some entrants give no estimate for some cells (for example, the cells whose curve weight lies only on lineages ending
outside the given end populations, in Slingshot). A score over the covered cells alone would reward a method for
leaving hard cells out.

- **Primary:** every scored cell counts. A cell without an estimate receives the abundance floor's shares, which have
  zero skill by construction. So a cell left out scores exactly as the floor does. A run with no estimate for any scored
  cell is tabled as "no estimate for any scored cell" and is treated as a run that did not finish (rule 2, section
  8.3): it gets no score, rather than a skill of 0.
- **Beside it:** the skill over the covered cells, and the share covered.
- **The per-fate calibration of section 5.6, the quantities of claim 2 and the response index are computed over the
  covered cells only** (the response index over the cells covered in both runs), because a filled value would move
  them in a direction set by which cells are missing, not by the method. The share covered is computed over the cells
  each quantity uses (for claim 2, the earliest third). Where it is below 50%, the quantity is reported but enters no
  verdict.

### 5.5 Further accuracy scores

- **Per-fate Spearman correlation** between shares and truth, averaged over fates.
- **The neutrophil-or-monocyte task** of Weinreb et al. 2020, on datasets whose end states include both: for each scored
  cell, the observed fraction of its clone's later neutrophils and monocytes that are neutrophils, predicted by
  p_Neu/(p_Neu + p_Mono). Reported as the Pearson correlation over the scored cells whose clones have at least the
  primary minimum of later neutrophils and monocytes, and as the area under the ROC curve for the clones with a majority
  either way (ties excluded), over all scored cells and over the earliest third (section 5.7), each with the cells
  weighted so that each clone counts once. The correlation is attenuated by the readout's sampling noise and is not
  corrected for it.

### 5.6 Calibration

For each fate, the slope and intercept of the truth regressed on the predicted share over the scored cells (the
*per-fate calibration slope*), and a reliability curve: the mean predicted share against the mean truth in ten bins of
equal weight. Both weight the cells so that each clone counts once.

### 5.7 Commitment (the quantities of claim 2)

The *earliest third* of a dataset is its scored cells at or below the first tertile of the shared diffusion pseudotime,
the tertile taken over the scored cells. Over these cells, with shares p, truth y and the reference trained on clones
m̂, each centred within each fate before the (cell, fate) pairs are pooled (so that the fates' mean abundances, which
any method reading end sizes gets right, do not drive the result), and with each cell weighted by one over its clone's
cells in the earliest third (the means, the centring and the sums alike):

- Cov(p, y), the covariance of shares and truth;
- the *reference-scaled compression* c_ref = Cov(p, y)/Cov(m̂, y). Writing the part of the truth that cell state
  predicts as m and a method's shares as p = a + c·m + noise, c measures how far the shares move per unit of the
  state-predictable truth; c_ref = c/λ ≥ c, where λ ≤ 1 is the shrinkage of the cross-fitted reference, and the method's
  own noise does not enter it. So c_ref < 1 implies c < 1, while c_ref > 1 does not imply c > 1: c_ref bounds c from
  above only;
- the *spread ratio* sd(p)/sd(m̂), so that a prediction spread in a wrong direction is not called late (undefined where
  sd(m̂) is 0);
- Cov(m̂, y), which must be above 0 for the reading to mean anything;
- the *pooled slope* b = Cov(y, p)/Var(p) beside them (b > 1 is sufficient for compression, but b ≤ 1 shows nothing,
  because a method's own noise pulls b down).

Each has a 95% interval over 2,000 bootstrap draws of the clones of the earliest third (seed 0). c_ref is undefined in a
draw whose Cov(m̂, y) is not above 0. A draw in which a quantity is undefined is never dropped: it counts against both
ends of that quantity's interval, at minus infinity for the lower end and plus infinity for the upper end, so an
interval exists only while fewer than 2.5% of the draws are undefined (at most 49 of the 2,000). The rule is applied to
each quantity on its own: a draw in which one quantity is undefined leaves the others' values in that draw as they are.
A method's *reading* in a dataset is the first of these that holds:

1. **Not readable:** the interval of Cov(m̂, y) is undefined or does not lie above 0.
2. **Opposite direction:** the interval of Cov(p, y) lies below 0.
3. **Not readable:** the interval of Cov(p, y) includes 0.
4. **c_ref above 1: not later:** the interval of c_ref lies above 1, so the shares are not found later. Since c_ref
   bounds c from above only, this says nothing more about c: it does not show the shares earlier.
5. **Later:** the intervals of c_ref and of the spread ratio both lie below 1.
6. **Wrong rather than late:** the interval of c_ref lies below 1 and that of the spread ratio at or above 1.
7. **Undecided:** none of the above.

Readings 1 and 3 share a label because neither lets the direction be read: the first for want of a reference that
predicts the truth, the second for want of shares that do. "Opposite direction" names the plainest case of a wrong
prediction, and "undecided" the case that the intervals settle none.

## 6. Perturbations, stability and the response to abundance

Every perturbation rebuilds the shared inputs of section 3.6 on the cells it keeps, and the entrants of its kind are
rerun on them. For the cells kept, the nine entrants other than Slingshot and PRESCIENT (accuracy only, section 3.2);
for the method's own seed, the root cell and the pseudotime, the entrants that section 6.2 names for each; on the
embeddings and the embedding's seeds, claim 1's four entrants (section 9.1); for depletion, the mixing ratio and the
cytokine experiment's media, claim 3's seven entrants; the settings grid takes every entrant (section 3.4). A perturbed
run is compared with the same entrant's run on all cells, over the scored cells kept and covered in both. In tier 2, the
scored cells are the start population's cells (section 2.5); the nine are run on all cells there, and only claim 1's
draws (90% of the cells kept, on the principal components and the 2-D UMAP, claim 1's entrants) and the depletion of the
end cluster (claim 3's entrants) are made there. To fit the matrix to one workstation, the perturbations that feed no
verdict were trimmed for every entrant alike before any confirmation run: the draws of 20% of the cells and the second
fraction of depletion were dropped, and the 3-D UMAP, beside claim 1, has 3 draws (section 8.1).

### 6.1 Change and its scale-free companion

The *change* between two runs is the mean total-variation distance between their shares, ½ Σ_k |p_k − q_k|, over the
scored cells covered in both. Its *scale-free companion* divides it by the *spread* of the run on all cells, the mean
total-variation distance of its covered scored cells' shares from their mean shares. It is not defined for a run whose
shares are the same for every cell (the abundance floor), and is reported as such. An entrant enters a median of section
9 over a perturbation only where at least 50% of the scored cells are covered in both runs; for claim 1's paired ratio,
which needs four runs, the smaller coverage of the two spaces. For claim 1, an entrant has a value on a dataset only
where, in each of the two spaces, the spread of its shares on all cells is at least 0.01 over the scored cells: the
cells then differ from the mean share by a percentage point on average, the least change that section 6.3 reads in a
reference. Below it the scale-free change divides by a spread near 0, and the ratio is noise. The spread is read on the
run on all cells, so a dataset's entrants are the same in every draw; an entrant below the floor is tabled as *flat on
the principal components* or *flat on the UMAP*, with its spread.

**A perturbed draw that fails.** A draw whose run does not finish (rule 2, section 8.3), or covers fewer than half of
the scored cells it keeps, is left out of the entrant's mean over draws and recorded with its reason. An entrant with
fewer than half of a kind's draws left has no value for that kind on that dataset and is outside its median. An entrant
whose run on all cells in an embedding fails after rule 1 has no value in that space, and so none for claim 1, which
needs both (section 9.1). A dataset's eligibility for a claim (section 9) counts the entrants that have a value.

### 6.2 Sources of instability

Each source is varied alone, with everything else at the shared inputs:

- **cells kept:** random draws of 90% and of 50% of all cells;
- **the state space (claim 1):** the 50 principal components, the 3-D UMAP (3 draws) and the 2-D UMAP of the same cells.
  On an embedding, its coordinates replace the principal components as what every tool reads, and the neighbour graph,
  the diffusion pseudotime and the partition are recomputed on it; the root cell stays the one chosen on the principal
  components;
- **the embedding's seed:** UMAP seeds other than 0, all cells kept;
- **the method's own seed,** for the entrants with a random component (Palantir's waypoint sampling, scRL's alignment
  of pseudotime, STEMNET's cross-validation folds, FateCompass's random walks); the other entrants rerun are
  deterministic, which is stated;
- **the root cell:** other start cells drawn at random, with the diffusion pseudotime recomputed from each, for the
  entrants that read the root or the pseudotime (CellRank, Palantir, FateCompass);
- **the pseudotime used,** for the entrant that reads one (CellRank): Palantir's pseudotime from the same root, as
  CellRank's own Getting Started computes it, in place of the diffusion pseudotime;
- **the method's settings:** the grid of section 3.4.

The number of draws of each source is fixed in section 8.1.

### 6.3 The response to abundance

When a lineage with share p is thinned to a fraction f of its cells, a share that followed abundance fully would
become p′ = f·p/(1 − (1 − f)·p). The *response index* is computed over the scored cells covered in both runs whose
reference change |p′ − p| exceeds 0.01: the sum over them of the sign of each cell's reference change times its
observed change of that lineage's share, over the sum of their absolute reference changes |p′ − p|, with the cells
weighted so that each clone counts once (section 5). For a thinned lineage every reference change has the same sign,
and the index is the observed change over the reference change. It is 0 for no response and 1 for a full response,
and is computed per draw. A draw in which it is undefined (no covered scored cell has a reference change above 0.01)
is reported as undefined and left out of the entrant's mean over draws; an entrant with no defined draw has no index
there and is outside that median. The same holds for a draw whose scale-free change is not defined (section 6.1).

Three abundance changes on real data, each a change of sampling that leaves every scored cell's truth untouched:

- **Depletion of an end population** (the end cluster only): a fraction f of one end population's cells is kept at
  random, every other cell kept.
- **Depletion of a whole committed branch:** the branch of an end is its own cells and the cells without an end
  annotation in the clusters of the dataset's shared partition in which that end's cells are the majority. A fraction f
  of the branch's cells is kept at random; every scored cell is kept. An end with no such cluster has no branch beyond
  its own cells, and the two forms then coincide, which is said per dataset and end.
- **The mixing ratio of sorted starting populations,** on the dataset that carries per-cell starting-population labels
  from separate cultures (the in vivo experiment: Lin−Kit+Sca1hi and Lin−Kit cells). The scored cells are those of the
  population with more scored clones; the other population's cells are kept at fractions 0.75, 0.5, 0.25 and 0.1, every
  scored cell kept. Thinning one population thins every end population by the share of its cells that population
  holds, so the reference is p′_k = p_k·w_k/Σ_j p_j·w_j, with w_k the kept fraction of end population k (for a single
  lineage thinned to f this is the formula above). Here the reference changes of one fate can have either sign, and
  the signed form of the index keeps cells whose changes differ in sign from cancelling: the index is read on the fate
  with the largest sum of absolute reference changes over the scored cells.
  - This change is a change of sampling only if the starting population carries no fate information beyond cell
    state. On the culture, which pools the same two populations, adding the population to the reference trained on
    clones changed its skill by −0.013 (95% interval −0.028 to 0.002). Before the mixing ratio's runs on the in vivo
    data, the same comparison is made there, on its analysed clones. If the upper end of its interval is below 0.02,
    the population is taken to add nothing, and a method's movement is its response to sampling. Otherwise each
    method's movement is set against the movement of the reference trained on clones, retrained on the remaining
    clones at each ratio.

Depletion is applied at f = 0.5 to the three end populations with the most cells (all of them where a dataset has
fewer): in tier 1 in both forms, in tier 2 to the end cluster only. For an entrant on a dataset, *R_B* is the mean of
its response indices over these conditions (six in tier 1, three in tier 2; each the mean over its draws); a condition
whose two forms coincide (an end with no branch beyond its own cells) counts once. Each form and end is also reported
apart. R_B's variance between draws, s_d, is the standard deviation over the three draws of the per-draw mean over the
conditions (n = 3), the draws of the conditions paired by their index. The mixing ratio's index is reported apart, for
its one dataset.

### 6.4 The state-only transfer reference

A reference that reads cell state only, trained on the clones of one snapshot and applied to the cells of another in
the first snapshot's principal components, marks what cell state allows a method to see of a change. On real
depletions its response is 0 by construction, because the scored cells and their expression are unchanged; this is
checked and reported. In the simulated triplets of claim 3 it is trained on the base member's clones and applied to the
other members' cells, over the base member's variable genes taken by name; there the reader of the truth (section 9.3)
is the marker of what the progenitors' states carry of a change in propensity, since a k-nearest-neighbour transfer
understates it in the simulations' noisy dimensions.

## 7. Statistics

- **The unit is never the cell.** Within a dataset it is the clone (for scores), the draw (for perturbations) or the
  simulation seed; across datasets it is the dataset. No p-value is pooled over cells, or over datasets as if they were
  one sample.
- **Within a dataset,** intervals are percentile intervals over 2,000 bootstrap draws of clones (seed 0). Where a
  dataset-level effect averages over n draws of a perturbation, its variance is SE_c² + s_d²/n, with SE_c² the variance
  over the clones' bootstrap (draws held fixed) and s_d the standard deviation of the effect between draws. In tier 2,
  which has no clones, the variance is s_d²/n alone. Where a dataset-level effect is a median of ratios (claim 2), its
  variance is taken from its percentile interval, ((q97.5 − q2.5)/3.92)². These variances serve the weighted summary
  printed beside the test below.
- **Across datasets,** the test of a claim is the one-sample t-test of its dataset-level effects, one-sided in the
  direction the claim states, on k − 1 degrees of freedom, where k is the number of eligible datasets. Beside it, the
  effects are combined by a weighted random-effects summary (the between-dataset variance τ² estimated by restricted
  maximum likelihood, weights 1/(v_i + τ²) with v_i a dataset's variance, and the Hartung–Knapp variance on k − 1
  degrees of freedom, with no floor), which is printed and decides nothing. The reason is the summary's level with few
  datasets of unequal precision: with no effect, between-dataset variance 0.01 and four datasets of variances 0.001,
  0.001, 0.1 and 0.1, it rejected in 6.4% of 20,000 trials at a nominal 1.67%, and with six datasets of two precisions
  (variances 0.001 for three and 0.05 for three) in 4.8%, while the t-test stayed at or below its level (0.69% and
  1.15%; `benchmark/stagec/levels.py`, seed 0). With equal within-dataset variances the two coincide exactly. A test of
  the t-test's level at four and six datasets of unequal variances is part of the tests (section 13). Where the effects
  do not vary at all (over datasets, or over seeds in sections 9 and 9.3), the t-test has no standard error and the
  comparison is exact: p = 0 where their common value lies strictly beyond the threshold in the tested direction, and 1
  otherwise, so that effects all at 0 give p = 1.
- **Multiplicity.** "Supported" is tested by Holm's step-down procedure over the three claims, at a familywise level of
  0.05; a claim that cannot be supported (it gets no verdict, section 9) enters the procedure with p = 1. "Contradicted"
  is tested apart, at a fixed level of 0.05/3 for each claim, in the direction opposite to the claim's. The two
  directions are therefore controlled separately: the familywise level of 0.05 holds for the verdicts "supported", and
  each claim's "contradicted" has its own level of 0.05/3. Claim 2 has no "contradicted" (section 9.2), so the two
  "contradicted" verdicts together are held at 0.033, and a wrong verdict of either kind, over the three claims, can
  reach about 0.083.
- **Power.** The one-sided t-test at Holm's first level (0.05/3) detects a mean effect of 1.5 standard deviations of the
  dataset-level effects with probability about 0.75 from six datasets and 0.42 from four; at 0.05, 0.93 and 0.74. An
  effect of 1.5 standard deviations is of the size the discovery data show for claim 2: on CellTag and the culture
  limited to L, at the primary minimum, the mean of D is 2.8 and that of E 1.1 standard deviations of their two values
  (`results/benchmark/stagec/decision_dryrun.json`). Claim 2 needs both: at those two values its power at Holm's first
  level is 0.22 to 0.25 from four datasets and 0.48 from six (D and E uncorrelated to fully correlated), so at four it
  is likely to fail for want of datasets. A claim may therefore fail for want of datasets; the report gives every
  estimate with its interval whatever the verdict.
- **Leave-one-source-out.** Two datasets come from one study's laboratory and pipeline (Weinreb et al.: in vivo and
  cytokine) and two from another (Jindal et al.: CellTag-multi LSK and iEP). Beside each summary, the claim is reported
  with one source left out at a time (Weinreb; Jindal; Xie; Gao and Barile; and, for claim 1, each tier-2 dataset). The
  primary unit stays the dataset. If a pair from one source shares part of its effect, the test over datasets exceeds
  its level: with six datasets of which four come in two such pairs, at a nominal 1.67% it rejects in 2.4%, 3.1% and
  4.6% for a correlation of 0.3, 0.5 and 0.8 within a pair, while the same test on source means holds its level (1.6% to
  1.7%; `benchmark/stagec/levels.py`, seed 0, 400,000 trials). Beside every verdict the test is therefore repeated on
  source means, a source's effect being the mean of its datasets', and a claim supported on datasets whose test on
  source means is not below 0.05 one-sided is reported as *not robust to the unit*.
- **Simulations** are summarised per generator, with the simulation seed as the unit: a mean over seeds, its
  t-interval, and its one-sided p-value.

## 8. Runs

### 8.1 Counts

A count of repeated runs is never above its inherited value: 10 draws for each fraction of cells kept, 3 for each
depletion (and each mixing ratio), 5 embedding seeds (seed 0 included), 4 seeds of the method's own and 4 roots. It was
lowered, to no fewer than 3, where the discovery data showed that the effect a claim reads (the median snapshot
entrant's, in each dataset) keeps its standard error within a quarter of what the resampling of clones gives it: the
smallest n ≥ 3 with √(SE_c² + s_d²/n) < 1.25 SE_c, with SE_c the clones' part and s_d the standard deviation between
draws of the median entrant's effect, and over the two discovery datasets the larger (`benchmark/stagec/counts.py`; the
draws behind it are listed in section 12). These draws were made on the discovery datasets at full size (18,803 and
49,116 cells), before the snapshot limit, so every number in this section is a full-size value. An entrant whose own
estimates vary much between draws is not given more draws: that variation is itself a finding, and each entrant's table
row prints its standard error with the variation between draws included, at the count used. The draws behind the counts
are those of the entrants whose runs on the discovery data stay below 8 GB; the variation between draws of the others
(PBA and StationaryOT, and Waddington-OT and moscot on the larger datasets) is reported from the full matrix itself. A
median takes the claim's entrants that have the draws and cover at least 50% of the scored cells in both runs (section
6.1); FateCompass, whose random walks reach 31.4% to 40.9% of CellTag's scored cells and 1.1% to 10.1% of the culture's
in these draws, enters none. The table gives, for each kind of draw and each discovery dataset, the entrants in the
median, the number of draws, and n, the smallest number of draws that keeps the median's standard error within a quarter
of the clones' part, before the bounds (at least 3, at most the inherited count) are applied
(`results/benchmark/stagec/counts.json`).

| Kind of draw | Inherited count | CellTag: entrants; draws; n | The culture: entrants; draws; n | Count fixed |
|---|---|---|---|---|
| Cells kept: 90%, on the principal components | 10 | CellRank, Palantir; 5; 613 | Palantir; 5; 102 | 10 |
| Cells kept: 50% | 10 | CellRank, Palantir; 3; 13 | Palantir; 3; 8 | 10 (the matrix makes 5) |
| Cells kept: 20% | 10 | none drawn | none drawn | 10 (the matrix makes none) |
| Claim 1's ratio (the change on the 2-D UMAP over the change on the principal components, 90% kept, the draws paired by seed; its logarithm) | 10 | Palantir; 5; 173 | Palantir; 5; 1,158 | 10 |
| UMAP seeds besides seed 0, all cells kept | 4 | Palantir; 4; 44 | Palantir; 4; 1,554 | 4 (5 seeds with seed 0) |
| Depletion of the end cluster only, 50% kept (CellTag: Failed, Reprogrammed; the culture: Monocyte) | 3 | CellRank, Palantir, scRL, STEMNET; 3; 60 (Failed), 424 (Reprogrammed) | Palantir, scRL, STEMNET; 3; 7,516 | 3 |
| Depletion of the whole committed branch, 50% kept (CellTag: Reprogrammed; the culture: Monocyte) | 3 | CellRank, Palantir, scRL, STEMNET; 3; 12 | Palantir, scRL, STEMNET; 3; 1,416 | 3 |
| The mixing ratio: the Lin−Kit+ cells kept at 50%, the Lin−Kit+Sca1+ cells scored (the culture) | 3 | — | Palantir, scRL, STEMNET; 3; 33 | 3 |
| The method's own seed | 4 | Palantir, scRL, STEMNET; 2; 649 | Palantir, scRL; 2; 2 | 4 |
| The root cell | 4 | CellRank, Palantir; 2; 1 | Palantir; 2; 1,541 | 4 |
| The pseudotime used (Palantir's, for CellRank) | 1 | CellRank; 1; — | — | 1 |

**No count was lowered.** For every kind, in at least one of the two datasets, the median entrant's effect varies so
much more between draws than under the resampling of clones that fewer draws than the inherited count would leave its
standard error more than a quarter above the clones' part. Two or three draws estimate that variation loosely, but here
the bounds hold every count at its inherited value either way. Three gaps in these draws are stated. On CellTag,
CellRank has no draws on the UMAPs: its runs there at the defaults failed its own check or were stopped by the time cap
(before the threads were fixed, section 8.3), three were recorded as not run under rule 2 while its run on all cells
there was recorded as stopped by the cap, and the remedied runs were not made. On the culture, CellRank's runs at the
defaults fail its own check, and its remedied run, expected above the 8 GB memory cap that these draws ran under, was
not made at that size, so it has no draws there. No draw was made at 20% of the cells. The counts are fixed here; no
count is raised or lowered after any confirmation run.

**What the matrix makes.** To fit the matrix to one workstation, the runs that feed no verdict were trimmed for every
entrant alike, before any confirmation run: 5 draws of 50% of the cells instead of 10, no draws of 20%, 3 draws of 90%
on the 3-D UMAP (beside claim 1), depletion at one fraction (50%), the settings grid on five datasets (section 3.4), and
in tier 2 only claim 1's draws and the depletion of the end cluster. Every count that a verdict reads is the one in the
table. Claim 1's runs on the UMAPs (its draws, its runs on all cells and the embedding's other seeds) are made for its
four entrants; FateCompass, which reads no space (section 9.1), is not run for claim 1 alone and is not in the table of
the embedding's seeds beside it.

### 8.2 Hours

At these counts, with the trims of section 8.1, the matrix holds 10,048 runs. Each run's time and peak memory are
predicted from its entrant's runs on the two discovery datasets, extended to the run's number of cells
(`benchmark/stageb/matrix_size.py`): on CellTag the entrant's run at L, alone at 8 pinned threads, and on the culture
its run at full size; a run predicted to exceed a cap is charged at the cap. On simulated data, where that extension
misjudges some tools, each entrant's median time over its runs on claim 3's development triplets is used instead
(section 12); moscot's and Waddington-OT's come from their three runs on one earlier development triplet, and Slingshot
and PRESCIENT, which have no runs on simulated data, keep the size model's. Of the entrants on 8 cores, Waddington-OT
runs the simulations on 2 cores, where its run on one simulated member took at most 1.5 times as long as on 8, and PBA,
FateCompass, StationaryOT and moscot keep 8 (`results/benchmark/stagec/sim_widths.json`). A run outside the window takes
its time at its own width (section 8.3). One at a time, the runs take 81 hours. The steps around them take 9 hours more,
each on an 8-core slot since inputs are built on 8 cores: building each perturbed snapshot's inputs once for every
entrant, generating each simulated dataset, and building claim 1's inputs on the simulated datasets it uses (two UMAPs
and three draws per seed). The wrapper's own time, about 0.2 s per run and 0.6 hours in all, is spent in each run's
slot.

On the workstation the window takes 10.2 hours, in two parts on two evenings: the timed runs (4.1 hours) and the runs at
49,116 cells (6.1 hours), one at a time. Everything else runs on the slots of section 8.3, and three limits bound its
wall time from below. The two 8-core slots carry the runs on 8 cores and the steps, 66 hours of them, so at least 32.9
hours; the three slots together carry 81 hours, so at least 26.9; and the runs' memory caps, each held for its run's
time, fit in the 28 GiB that the runs may share in at least 17.3 hours. The 28 GiB is the 36 GiB of memory found
available beside the desktop session and the other study's jobs with no run of the benchmark, less the 8 GiB margin that
every run keeps, and the scheduler holds the caps of the runs in progress within it (section 8.3). The first limit
binds, so the time outside the window is at least 33 hours and the whole at least 43 hours (`benchmark/stagec/hours.py`,
`results/benchmark/stagec/hours.json`); a packing of whole runs into fixed slots adds to these bounds. Packed without
gaps on all 20 cores that the benchmark may use, with the steps on 8 cores, the same runs and steps would take 29 hours
outside the window and 39 in all. In the table, a run's hours are its time at its own width, and its core-hours those
hours times its width; the last four rows are the steps, the first three on 8 cores and the wrapper's time at each run's
width.

| Part of the matrix | Runs | Hours, one at a time | Core-hours | In the window |
|---|---|---|---|---|
| Accuracy: matched-input arm at the defaults | 99 | 2.1 | 17 | yes |
| Accuracy: native arm | 49 | 0.7 | 6 | yes |
| Claim 1: the 2-D UMAP, draws at 90%, all cells, other seeds | 420 | 7.3 | 57 | no |
| Claim 1: the 3-D UMAP, 3 draws at 90% and all cells | 112 | 1.9 | 15 | no |
| Stability: 90% (10 draws, claim 1 on the principal components), 50% (5) | 945 | 8.9 | 68 | no |
| Stability: own seed, root, pseudotime | 203 | 1.4 | 10 | no |
| Claim 3: depletion at 50%, two forms x three ends | 882 | 10.6 | 81 | no |
| Claim 3: the mixing ratio, four ratios | 84 | 1.1 | 9 | no |
| Accuracy: the settings grid (5 datasets) | 210 | 5.0 | 23 | no |
| Claim 3: the cytokine experiment, five media | 35 | 0.5 | 4 | no |
| Beside the limit: one run at 49,116 cells (four datasets) | 44 | 6.1 | 48 | yes |
| Tier 2: the run on all cells | 45 | 0.5 | 3 | no |
| Tier 2: claim 1 (90% draws on the principal components and the 2-D UMAP) | 420 | 4.4 | 34 | no |
| Tier 2: depletion of the end cluster at 50%, three ends | 315 | 2.6 | 19 | no |
| Tier 1b: matched-input and native, one run each | 75 | 1.3 | 10 | yes |
| Simulations: accuracy, on the triplets' base members | 300 | 4.3 | 15 | no |
| Simulations: claim 3's triplets | 5,010 | 20.1 | 141 | no |
| Simulations: claim 1, three spaces and two UMAP runs | 800 | 2.7 | 20 | no |
| Inputs: the perturbed snapshots, built once for every entrant | 566 | 5.5 | 44 | no |
| Simulations: generating the datasets | 690 | 2.9 | 23 | no |
| Simulations: claim 1's inputs, the UMAPs and the draws | 200 | 0.6 | 5 | no |
| The wrapper's own time, every run | 10,048 | 0.6 | 3 | no |

### 8.3 Limits and rules for runs

- **Threads and cores.** Every run has the same fixed number of threads, 8 (for OpenMP, MKL, OpenBLAS, numba and R), so
  its numbers do not depend on where it ran, and a time limit of 30 minutes. The runs whose time is a result (the cost
  question: the accuracy runs at the defaults, in both arms) are made alone on the machine, each pinned to 8 cores.
  Every other run is pinned to as many cores as its tool used in its reference run (its run on CellTag limited to L,
  alone, at 8 threads): 2 where it used at most 1.5 of a core, 4 where at most 4.5, else 8. A tool keeps the narrower
  width only where its run at that width, on the same input, agreed with its run at 8 cores within the tool's own
  tolerance between two runs. On CellTag limited to L, CellRank, STEMNET and Slingshot at 2 cores and Palantir and scRL
  at 4 gave the same shares as at 8, and PRESCIENT at 4 agreed within the spread between two of its runs; they keep
  those widths. moscot at 4 cores (shares moved by up to 6 × 10⁻⁵) and FateCompass at 2 (by up to 0.05, with 4 of the
  12,000 cells estimated in one run only) did not, while a second run of each at 8 cores was identical to the first:
  their numbers depend on the number of cores, and they keep 8 (`results/benchmark/stagec/width_check.json`). The shared
  inputs of section 3.6 are built on 8 cores for the same reason: built on 4, their principal components, and all that
  is computed from them, differ, while a second build on 8 is identical to the first. On simulated data, of 4,300 to
  6,500 cells, each tool on 8 cores was timed on one simulated member at 8 and at 2 cores, one run at a time, and runs
  the simulations on 2 cores where that took at most 1.5 times as long. Only Waddington-OT does (1.13 times, its shares
  the same to 10⁻¹⁴); PBA, FateCompass, StationaryOT and moscot took 1.75 to 2.44 times as long and keep 8
  (`results/benchmark/stagec/sim_widths.json`). The wrapper pins every run to its tool's width
  (`benchmark/stageb/widths.sh`), and every run in the window to 8 cores, unless the driver names a width, as the checks
  of the widths do. GPU runs have the same caps, one at a time, with the GPU's memory in use below 4 GB at the start.
- **The scheduler.** Outside the window, runs take one of three slots of the workstation's 24 cores
  (`benchmark/stageb/slots.sh`): two of 8 cores and one of 4, the last 4 cores being left to other work on the machine.
  A run holds one slot while it runs and is pinned to the first 2, 4 or 8 of its slot's cores; a run on 8 cores takes an
  8-core slot only, and a run on 2 or 4 cores takes the 4-core slot first. The steps that build inputs and generate
  simulated datasets take an 8-core slot under a cap of their own, which is their memory limit and counts against the
  budget below like a run's: 4 GiB, which holds 1.2 times the largest peak of these steps on the discovery data and the
  development seeds (2.9 GiB, the culture's input of 44,204 cells); like a run, a step starts only while the available
  memory is at least its cap plus 8 GiB (it gives its slot back and waits, up to two hours, after which it is recorded
  as not started), and a step stopped at its own memory limit is repeated under the next cap. A step takes an 8-core
  slot whatever the width of the runs it serves. A run starts when a slot that fits it is free and its memory cap fits
  (below). It takes a slot only while the scheduling caps of the runs holding a slot, plus its own, are within 28 GiB,
  the memory that section 8.2's hours assume the runs share: the 36 GiB found available beside the desktop session and
  the other study's jobs with no run of the benchmark, less the 8 GiB margin that every run keeps. A run under the 32
  GiB cap asked for outside the window is refused before it takes any slot. Every driver of the matrix uses the three
  slots, for its runs and its steps alike. The driver of claim 3's development triplets
  (`benchmark/stagec/dev_triplets.sh`), which is not part of the matrix, runs its entrants on the slots but pins its
  generation to the second slot's cores itself, without a slot. The tests check these rules (section 13).
- **Memory.** A run is capped in memory (the run's whole process group, no swap). It starts under the smallest of 4, 8,
  12 or 32 GiB that holds 1.2 times its expected peak, and only while the machine's available memory is at least its cap
  plus 8 GiB; a run that cannot start then is recorded as not started and made later, which is not a result. A run that
  reaches a cap below 32 GiB is not a result either: it is repeated under the next cap. A run that exceeds its time
  limit while sharing the machine is repeated alone before it is called unfinished. Every run records the state of the
  machine at its start (available memory, swap in use, memory pressure).
- **The window.** The workstation's desktop session shares its memory (a run near the cap once put that session under
  memory pressure), so the runs under the 32 GiB cap (the runs beside the limit at 49,116 cells, section 2.7) and the
  timed runs are made in one window named in advance, in two parts on two evenings (the timed runs; the runs at 49,116
  cells), one at a time, each run holding every slot, so that nothing else of the benchmark can start beside it. A run
  that moves to the 32 GiB cap at L, and a run repeated alone after it exceeded its time limit while sharing the
  machine, are made in the window's second part. The window opens only when no other run of the benchmark is going,
  after other long jobs on the machine have stopped at their own boundary (a wait of at most 15 minutes, with no signal
  sent to them), and with at least 40 GiB of memory available. The machine is kept awake while runs go, and no setting
  of it is changed.
- **Why the threads are fixed.** On CellTag's 2-D UMAP, CellRank's default iterative solver (GMRES) converged very
  slowly and ended with negative probabilities, which its own check rejects. With every numerical library free to use
  all 24 cores, the run held them at about 2,300% of one core for 30 minutes and was stopped by the time cap before it
  reached that check. With 8 threads (on 2 cores, by a fault of ours since corrected) it reached the check after 22
  minutes and failed it there, and rule 1's remedy, the direct solver that its message names, finished in 28 seconds.
  The cause was the solver on that input; unpinned threads turned a failure that the tool reports into a run stopped
  by the cap.
- **A kill below the cap is a fault of the machine, never a result.** It is told apart from a kill at the cap by the
  run's own recorded memory peak. Such a run is repeated and is not an attempt of the tool. A kill at the cap is the
  tool's result.
- **Rule 1, a tool stopped by its own check.** The failure at the tool's defaults is a result, recorded with the tool's
  own message and reported in every table. One remedy may follow, only when the tool's own message or documentation
  names it and it needs no value chosen by us (a seed, fixed at 0, is not such a value); where several are named, the
  one that needs no value is used. The remedied run is then the entrant's run on that dataset, marked as remedied, with
  the failure beside it. In runs compared with each other (stability, depletion), each side follows this rule on its
  own data, and the record names both runs. The two remedies that apply so far change no number where the default
  succeeds: CellRank's direct linear solver, which its message names when its iterative solver gives negative
  probabilities (with the two arguments that keep it from falling back to the iterative solver and from forking a
  progress bar), and Palantir's documented fallback for an end without a terminal cell, with its seed fixed at 0. For a
  future remedy without that property, the remedy would be applied to both sides.
- **Rule 2, a run that does not finish.** It is tabled as "did not finish", with the reason (the memory cap, the time
  cap, or an error that rule 1 does not remedy), and no score is filled in. The entrant is then outside that dataset's
  medians, and every median is printed with the number of entrants that finished. A run that finishes without an
  estimate for any scored cell is treated as a run that did not finish (section 5.4) and tabled as "no estimate for any
  scored cell". An entrant that does not finish on a dataset has no perturbed runs made there, recorded as not run.
- **Rule 3, an end without an estimate.** Where a tool's documented route for receiving ends as cell populations finds
  no terminal state for an end, the route's own documented fallback is used under rule 1 (for Palantir: its fallback
  with seed 0). If a tool still estimates no share for an end, that fate is "not estimated" (section 3.7). On the
  discovery data, Palantir's helper at its defaults found no terminal cell for two of the culture's seven ends
  (erythroid and lymphoid) in the matched-input arm, and for one end of either dataset in its native workflow; its
  fallback gave every end a terminal cell in every case.
- **Faults of our own runner** (the reader of the shared inputs, the preparation of an input) are corrected and the run
  repeated; such a rerun is not an attempt of the tool. Each correction is recorded in the list of deviations (section
  11) with what had been seen of the confirmation data when it was made.
- **Times.** No time from the discovery runs is a result. Every run's time and memory are measured again in the
  benchmark, under these rules, and runs made while the machine was under memory pressure are marked.

## 9. The three claims

Each claim is decided on the confirmation data, in the matched-input arm at the tools' defaults, at the primary minimum
of later end-state cells, by the rules below. Its estimates are also printed at the other minimum, in the native arm
where that arm can give them, with Watermelon included, and with each source left out.

**Shared rules.**
- **The median entrant.** A claim about snapshot methods in general is decided on the median entrant: in each dataset,
  the median of the claim's quantity over the claim's entrants that finished there and enter the quantity (for an even
  number, the mean of the two middle values). The entrants of a median are fixed from the point estimate; inside a
  bootstrap draw the median is taken over the same entrants, and a draw in which one of them is undefined is an
  undefined draw (section 5.7's rule). Every entrant's own value is tabled, and the exceptions are named.
- **The claims' entrants** are the snapshot entrants other than Slingshot (section 3.2) for claims 2 and 3: CellRank,
  Palantir, PBA, FateCompass, StationaryOT, STEMNET and scRL. Claim 1's are those that read the coordinates or the
  neighbour graph they are given: CellRank, Palantir, PBA and StationaryOT. FateCompass is not one: its call
  (`graph_fatecompass` with the basis 'pca', `fatecompass.py` line 44) computes principal components of its own from the
  expression, so the space it is given never reaches it, its shares on the 2-D UMAP are those on the principal
  components to the last digit, and its ratio is 1 by construction. It stays an entrant of claims 2 and 3 and of the
  accuracy tables.
- **Eligible datasets.** A dataset counts towards claim 2 or to claim 3's real-data estimates only if at least five of
  their seven entrants finished there and have a value for the quantity (for claim 2, for both of its quantities;
  coverage of at least 50% of the cells it uses, sections 5.4 and 6.1); towards claim 1, at least three of its four.
  Claim 1 or 2 with fewer than four eligible confirmation datasets gets estimates and no verdict. Claim 3 is decided on
  simulations, and its own rule of eligibility is in section 9.3.
- **Simulations.** For claim 2, agreement in both simulation families, at the calibrated visibility level (section 2.8),
  is a condition of a verdict, not two more data points: for "supported", in each family the means over seeds of both D
  and E must lie in the claim's direction with a one-sided p below 0.05, since there the simulations test the estimator
  against a known truth. A seed whose Cov(m̂, y) is not above 0 is undefined, and a family with fewer than two thirds of
  its seeds defined does not meet the condition. Claim 1 is about the stability of a computation on the data at hand and
  needs no known truth, so a simulated geometry has no standing to veto it: its verdict comes from the confirmation
  datasets. A family with fewer than two thirds of its seeds with an L is *not evaluable in the simulations*, and an
  evaluable family whose mean L over seeds is not above 0 at 0.05 one-sided is *not reproduced in the simulations* (each
  with the family's name, Wright–Fisher or LineageSim), printed with the verdict. Claim 3 is the exception set out in
  section 9.3.
- **Verdicts** are "supported", "contradicted" (claims 1 and 3; claim 2 has none, section 9.2) or "not decided", at the
  levels of section 7: "supported" by Holm's procedure over the three claims, "contradicted" at 0.05/3 for each claim. A
  claim that cannot be decided gets *no verdict*, with its reason: fewer than four eligible datasets (claims 1 and 2),
  its condition in the simulations failing (claim 2), or, for claim 3, a fault, the check without a bounded entrant, or
  fewer than five entrants in E (section 9.3). It enters Holm's procedure with p = 1. "Not decided" is for a claim that
  was tested and is neither supported nor contradicted.
- **Not robust.** A claim is *not robust to the pipeline* when the mean of its dataset-level effect over its eligible
  datasets (for claim 2, of D or of E) has the other sign in the native arm, over the same entrants, whatever its
  verdict; claim 2's comparison with the runs at 49,116 cells (section 9.2) defines *not robust to the snapshot size* in
  the same way. The label rests on a change of sign alone, so the two means are printed beside it, each with its t
  interval. A claim supported on datasets whose test on source means (section 7) is not below 0.05 one-sided is *not
  robust to the unit*; where that test cannot be made, with fewer than two sources, the label says so: *not robust to
  the unit (fewer than two sources)*.

### 9.1 Claim 1: the embedding

*An entrant's fate shares computed on a low-dimensional embedding are less stable than the same entrant's shares
computed on principal components.*

- **Datasets:** tier 1 and tier 2, since stability needs no truth.
- **Entrants:** CellRank, Palantir, PBA and StationaryOT (section 9). FateCompass reads no space (its call computes
  principal components of its own, `fatecompass.py` line 44), so its ratio is 1 by construction and says nothing about
  the space; it is not run for claim 1 alone. On the development seeds, as run, Wright–Fisher's mean L was +0.404 with
  it in the median and +0.784 without.
- **Quantity.** For an entrant on a dataset, in each draw that keeps 90% of the cells, the *paired ratio* is its
  scale-free change on the 2-D UMAP over its scale-free change on the 50 principal components, the same cells being kept
  in both spaces. Each change needs two runs, so the ratio needs four; an entrant's coverage for it is the smaller
  coverage of the two spaces, and an entrant whose shares on all cells are flat in either space (a spread below 0.01,
  section 6.1) has no ratio. The 3-D UMAP gives the same ratio, reported beside.
- **Dataset-level effect:** L, the mean over the draws of the logarithm of the median entrant's paired ratio in that
  draw. The median's entrants are the claim's entrants with a value on the dataset: their runs on all cells finished in
  both spaces after rule 1, the spread of their shares there is at least 0.01, and at least half of their draws have a
  ratio (section 6.1), and the median is taken on the log scale (for an even number, the mean of the two middle
  logarithms). A draw in which one of them has no value (its run failed, it covers fewer than half of the scored cells
  kept in either space, or its ratio is 0 or infinite) is an undefined draw and is left out of the mean; a dataset with
  fewer than half of its draws defined is not eligible. Its spread between draws, s_d, is the standard deviation over
  the draws of the same per-draw value, and its variance for the summary beside the test is SE_c² + s_d²/n (section 7),
  SE_c² from the clones' bootstrap with the draws held fixed, each entrant's changes and the medians recomputed in each
  bootstrap draw. In tier 2 the variance is s_d²/n. Each entrant's own geometric-mean ratio over the draws is tabled. An
  entrant that runs on the principal components and fails on the UMAP after rule 1 has no value and is outside the
  median. This works against the claim, since an embedding on which a method fails is not counted as less stable, and
  the table beside L names each such entrant; no remedy is added to rule 1 for it. A dataset is eligible with at least
  three of the four entrants. On the discovery data at L each dataset keeps exactly three (CellRank fails on the
  culture's UMAP, and Palantir is flat on CellTag in both spaces), so a confirmation dataset that loses two of the four
  is not eligible; the report gives, per dataset, which entrant was lost and why.
- **Decision:** supported if the one-sample t-test of L over the eligible datasets is above 0 (one-sided, at Holm's
  level); contradicted if it is below 0, at 0.05/3 (section 7).
- **Simulations:** Wright–Fisher seeds 1001 to 1010 and LineageSim seeds 1001 to 1030 (section 2.8). Per seed, L is
  taken from one draw of 90% in each space (the logarithm of the median entrant's paired ratio) over the entrants with a
  value, and a seed with fewer than three of them has no L; the unit is the seed. They condition nothing. A family with
  fewer than two thirds of its seeds with an L is *not evaluable in the simulations*, and an evaluable family whose mean
  L is not above 0 at 0.05 one-sided is *not reproduced in the simulations* (section 9). On the development seeds
  Wright–Fisher had an L on three of six seeds, since CellRank fails on its UMAPs and Palantir is flat on half of them;
  it is likely to be not evaluable, and serves as a table of each entrant's ratio.
- **Beside it:** for claim 1's four entrants, the change from the embedding's seed alone, with all cells kept, as a
  difference from the change at 90% on the same embedding; and the change of the input itself, the overlap of the
  neighbour graph between draws. Claim 1 is stated for snapshots of at most 12,000 cells: no perturbed run is made at a
  larger size (section 2.7).

### 9.2 Claim 2: commitment

*Snapshot methods' fate shares separate the fates later along differentiation than the clones do.*

- **Datasets:** tier 1, each only if the reference trained on clones carries fate information in its earliest third:
  the 95% interval of Cov(m̂, y) above 0 there (section 5.7). This is computed with the condition of section 2.3, before
  any entrant's score on the dataset is read. On the discovery data at full size it holds on both: on CellTag (90
  analysed clones at the primary minimum, 70 of them in the earliest third; the interval of Cov(m̂, y) 0.052 to 0.131)
  and on the culture (985 clones, 333 in the earliest third; 0.111 to 0.147).
- **Quantities,** over the earliest third, for each entrant whose coverage there is at least 50%: c_ref and the spread
  ratio (section 5.7).
- **Dataset-level effects:** D = 1 − the median entrant's c_ref, and E = 1 − the median entrant's spread ratio (each
  median taken over the entrants separately, its entrants fixed from the point estimate, section 9). A dataset whose
  point estimate of D or of E is undefined is not eligible. For the summary beside the test, each effect's variance
  comes from its percentile interval over the 2,000 bootstrap draws of clones (section 7), every entrant's quantities
  and the medians being recomputed in each draw.
- **Decision:** "later" is supported if the one-sample t-tests of D and of E over the eligible datasets are both above 0
  (one-sided); the claim's p-value for Holm's procedure is the larger of the two, since both must hold. Claim 2 has no
  "contradicted": c_ref = c/λ, with λ ≤ 1, bounds c from above only, so c_ref below 1 shows compression and c_ref above
  1 shows nothing (section 5.7). Its verdicts are "supported" and "not decided". Its test on source means (section 7) is
  made for D and for E, and the larger of the two p-values decides the label *not robust to the unit*, since both must
  hold.
- **Beside it:** every entrant's reading in every dataset (section 5.7), and the pooled slope b.
- **Simulations:** the same quantities, with the reference trained on simulated clones, at the calibrated level; the
  condition of a verdict is that D and E both lie in the claim's direction in each family (section 9). The shrinkage
  λ of the reference is known there and is reported (known-answer test: λ ≤ 1).
- **Both arms.** This claim needs no perturbed run, so its verdict is also computed in the native arm; it is "not
  robust to the pipeline" if the mean of D or of E over the eligible datasets has the other sign there, over the same
  entrants.
- **At the larger size.** D and E are also computed from the runs at 49,116 cells (section 2.7) on the three
  confirmation datasets run there, over the entrants with a value at both sizes, beside the same entrants' D and E at
  the limit; a dataset with fewer than three such entrants, for D or for E, is not compared for that effect. No verdict
  is drawn at 49,116 cells. If the mean of D or of E over the datasets compared has the other sign at 49,116 cells than
  at the limit, claim 2 is reported as not robust to the snapshot size.

### 9.3 Claim 3: abundance and propensity

*No snapshot method is both steady under sampling and responsive to a change in fate propensity.*

Two numbers describe each entrant. *R_B* is its response to a change of sampling, which leaves every cell's propensity
unchanged. *R_P* is its response to a change of propensity. *R_S* = R_P − R_B is the part of its response that comes
through the progenitors' states. An entrant is *steady under sampling* if the mean over seeds of |R_B| is at most 0.2,
and *responsive to propensity* if the mean of R_P is at least 0.5; the claim is that no entrant is both. Steadiness is
read by magnitude: an entrant whose shares move by several times the true change, in either direction from seed to seed,
is not steady, though the signed mean of its R_B may lie near 0. Read so, steadiness also depends on the noise between
seeds at these sizes: a signed R_B of 0.15 with a standard deviation of 0.2 between seeds already gives a mean |R_B| of
0.20.

- **Why the simulations decide this claim.** On real data, R_P can be measured in one dataset only (the cytokine
  experiment), fewer than the four a verdict needs, so the real data give estimates and no verdict. The simulated
  triplets measure both responses on the same progenitors with their propensity known. Claim 3's verdict therefore
  rests on the simulations, in both families, and the real-data estimates are printed beside it. This is the one
  exception to the rule that simulations are a condition rather than the basis of a verdict. And because the claim is
  that *no* snapshot method is in a region, it is decided over every claim entrant, not on the median entrant.
- **Quantities, in the simulated triplets** (section 2.8), at the calibrated visibility level. The progenitors are the
  early sample's cells without an end-state label, which are the same cells in the three members. For an entrant, over
  the progenitors it covered in all three members, with x the true probability of the fate whose propensity is shifted
  and p the entrant's share for it: R_P is the mean change of p from the base to the shifted member over the mean true
  change of x between them; R_B is the mean change of p from the base to the thinned member over the same true change
  (the thinned member's own true change is 0, so the shifted member's true change is the denominator of both). The two
  means and the denominator are taken over the same cells, and a denominator of 0 leaves both undefined. The denominator
  is the realised mean true change over those cells: on the development seeds −0.14 to −0.18 in Wright–Fisher (seeds
  0–5; −0.13 to −0.18 over seeds 0–17), +0.19 to +0.26 in LineageSim and −0.28 to −0.30 in the diffusion, rather than
  the −1/6, +1/4 and −0.25 of the shifted propensities, since the progenitors are the early cells without an end label,
  some of them already on their way. The unit is the seed: each is a mean over seeds, with one-sided t-tests over seeds.
- **Evaluable entrants.** An entrant is evaluated in a family on the seeds on which it finished in all three members of
  the triplet and the progenitors it covered in all three, over which R_P and R_B are taken, are at least half of the
  progenitors. With fewer than two thirds of the family's seeds it is *not evaluable* in that family, and that is
  reported.
- **Decision, per family.** The verdict's entrants are one set, *E*: the entrants evaluable in both families, in
  Wright–Fisher at both of its levels (so an entrant that the check below cannot read is not in E), and not set aside by
  that check. An entrant evaluable in one family only is tabled there and enters nothing. For each entrant of E, p_B is
  the one-sided p-value of the t-test over seeds for mean |R_B| > 0.2 and p_P that for mean R_P < 0.5; the entrant is
  shown *outside* the region with the p-value p_out = min(1, 2·min(p_B, p_P)), the factor 2 covering the choice between
  the two tests, and the table prints, per entrant and family, which of the two put it outside. The claim is supported
  in a family if every entrant of E is shown outside there; as all of them must hold, the family's p-value is the
  largest p_out over E. In each family the null hypothesis of "supported" is that at least one entrant of E lies inside
  the region or on its border (mean |R_B| at most 0.2 and mean R_P at least 0.5), and its alternative that every entrant
  of E lies outside (mean |R_B| above 0.2 or mean R_P below 0.5). For each entrant of E, p′_B is the one-sided p-value
  for mean |R_B| < 0.2 and p′_P that for mean R_P > 0.5, and p_in = max(p′_B, p′_P) shows it *inside* the region if, in
  addition, |R_B| is at most 0.2 on every seed on which it is evaluated; p_in multiplied by the number of entrants in E
  (Bonferroni) is the family's evidence that this entrant is inside. The null hypothesis of "contradicted" is that no
  entrant of E lies inside in both families, and its alternative that some entrant lies inside (mean |R_B| below 0.2 and
  mean R_P above 0.5) in both. |R_B| is skewed to the right, which makes the test of "above 0.2" conservative and that
  of "below 0.2" too liberal: for a log-normal |R_B| whose mean is exactly 0.2, with a spread of 0.5 to 1.5 on the log
  scale, 45 seeds show it above 0.2 in at most 0.0020 of trials at the level that test uses (0.0083, half of 0.05/3),
  and below 0.2 in 0.012 to 0.106 at the level the test of "inside" uses with six entrants in E (0.0028, 0.05/3 over
  six). Hence the condition on every seed, which brings the latter to 0.00002 or less and still cannot exclude a blow-up
  on fewer than about one seed in ten (`results/benchmark/stagec/dev_triplets/summary.md`).
- **Power.** The verdict needs the check (below). At 45 seeds, at the development values (Wright–Fisher seeds 0–17 at
  the hidden level), at least one entrant is bounded with probability 1.00, and FateCompass and scRL would depart with
  probability 0.43 and 0.29. No entrant departs with probability 0.41 at the development means and 0.99 with every true
  difference 0. A departure without a fault sets that entrant aside and the verdict goes on over the others, so a
  verdict needs at least one entrant bounded and five of the seven still in E once any departing entrant is set aside.
  FateCompass is outside E already, not being evaluable in LineageSim on the development seeds, so this is lost only
  when scRL and one more entrant of E depart: the verdict's conditions hold with probability 1.00 at the development
  means and at 0. Given the check, from the development seeds, with the thinned members as section 2.8 builds them (a
  normal model of |R_B| and R_P with their development means, standard deviations and correlation, entrants and families
  independent): every evaluable entrant is shown outside with probability at least 0.96 at 30 seeds and 1.00 at 45, and
  the claim is supported in both families with probability 1.00 at 45 seeds where every entrant is where the development
  seeds put it. These means rest on four to six seeds, and the range they leave is wide. With each standard deviation at
  the upper end of its one-sided 80% interval, the lowest is Palantir in LineageSim, 0.50 at 30 seeds and 0.72 at 45,
  and the claim's power at 45 seeds is 0.69; with the means also at their one-sided 80% bounds towards the region (mean
  |R_B| lower, mean R_P higher) it is 0.03; with |R_B| log-normal at the development means and standard deviations it is
  1.00. Resampling the development values gives 1.00 but cannot show tails beyond them
  (`results/benchmark/stagec/dev_triplets/summary.md`). Hence 45 seeds (section 2.8).
- **Eligibility.** The rule of four confirmation datasets does not apply to claim 3, which is decided on simulations.
  Its verdict is over E, and names the other entrants; it gets a verdict only if E holds at least five of the seven
  entrants and the check below finds at least one entrant bounded (a departing entrant is dealt with there).
- **The claim's verdict** is supported if it is supported in both families, its p-value for Holm's procedure across
  claims being the larger of the two families' p-values. It is contradicted if the same entrant of E is shown inside in
  both families: that entrant's p-value is the larger of its two families' adjusted values, and the smallest such
  p-value over the entrants is tested at 0.05/3 (section 7). Otherwise it is not decided.
- **A check of the harness, not a claim.** R_B needs no check: the thinned member is the base population sampled
  differently, so an entrant's response to it is a response to sampling by construction. The check protects R_P, which
  is read as a response to a change of propensity only if the changed member differs from the thinned one in nothing
  else that the entrant reads. In Wright–Fisher at s = 0, with the thinned member sampled at the changed member's
  realised numbers (section 2.8), the two differ only in the progenitors' propensities, which no method can read, so
  R_P − R_B is expected to be 0 for every entrant. The check therefore conditions claim 3's verdict in Wright–Fisher,
  the one family of the claim with a hidden level. In the diffusion the tilt also moves the progenitors along the trunk
  (section 2.8), so R_P = R_B is not expected there: the diffusion at v = 0 is printed beside, on seeds 1001 to 1010,
  and conditions nothing. LineageSim has no hidden level (section 2.8); its results at β = 0 are printed beside, with
  the reason. The check covers the entrants evaluable at the hidden level in Wright–Fisher, on at least two thirds of
  its 45 seeds as above; for each, d is the mean of R_P − R_B over its evaluated seeds, with its 90% t interval. The
  entrant is *bounded* if that interval lies within ±0.1, and it *departs* if the two-sided t-test of |d| ≤ 0.1 rejects
  at 0.05 divided by the number of entrants the check covers (|d| − t × SE above 0.1); otherwise it is neither. The
  check passes if at least one entrant is bounded and none departs. The hidden-level table is computed and committed
  before any triplet at the calibrated level is scored. If an entrant departs, the cause is sought. A fault is a defect
  of our code shown by a test that fails before the correction and passes after it; a limit of a generator's design is
  not a fault. A fault is corrected and recorded as a deviation (section 11), and the triplets of the generators it
  touches are rerun once, at every level, with the same numbers of seeds, numbered on from 1046. The rerun's check is
  read by the same rule, and nothing follows it: an entrant that departs there with no fault found is set aside, as
  below, while a fault found there, or no entrant bounded, leaves claim 3 without a verdict; there is no second rerun.
  If no fault is found, that entrant is not evaluable in Wright–Fisher, since its R_P cannot be read as a response to
  propensity; it is named, with its numbers, and the verdict is over the other entrants and still needs five of the
  seven evaluable in both families. If no entrant is bounded, claim 3 gets no verdict, and that is reported. Beside the
  check, with no method, are printed per seed the numbers per sample, label and progress bin of the changed and the
  thinned members, and the comparison of their later cells' progress and expression per sample and label
  (`benchmark/stagec/thinning_compare.py`; on the 18 Wright–Fisher development seeds, 288 comparisons, none below 0.05);
  it decides nothing. In the verdict's table, an entrant whose reading (outside, inside or neither, at 0.05/3) would
  change if each seed's R_P moved by 0.1 towards 0.5, and not past it, is marked. At the development values
  (Wright–Fisher seeds 0–17, a normal model at 45 seeds) StationaryOT is bounded with probability 1.00, PBA with 0.80 at
  its development mean and 0.83 at 0, and STEMNET with 0.47 at its mean of −0.057 and 0.96 at 0; the others never
  (half-widths 0.12 for CellRank, 0.24 for scRL, 0.55 for FateCompass and 0.80 for Palantir). At least one entrant is
  bounded with probability 1.00 (0.90 without StationaryOT), and an entrant whose true difference is 0 departs with
  probability at most 0.004. FateCompass (−0.96) and scRL (−0.42) would depart with probability 0.43 and 0.29 at their
  development means; so no entrant departs with probability 0.41 at the development means and 0.99 with every true
  difference 0, and the verdict's conditions (at least one entrant bounded, five of the seven in E once any departing
  entrant is set aside) hold with probability 1.00 at both (`results/benchmark/stagec/dev_triplets/summary.md`).
- **References.** The reference trained on each member's own clones is reported, not checked: it is not expected to give
  R_B = R_P, because thinning drops the clones that hold few cells of the thinned fate and a change of propensity does
  not. The *reader of the truth*, a ridge regression of the base member's progenitors' true probabilities on their
  expression (the penalty chosen by cross-validation), applied to every member's progenitors, has R_B = 0, and its R_P
  marks what the progenitors' states carry of the change. On the development seeds at the calibrated level its R_P is
  0.59 to 0.72 in Wright–Fisher (mean 0.64), 1.43 to 1.67 in LineageSim and 0.28 to 0.33 in the diffusion. So a reader
  of state alone is steady and responsive in LineageSim, and in Wright–Fisher close to the threshold, while the region
  is out of its reach in the diffusion: there the tilt changes the committor itself, so most of the change is not in
  where the progenitors are, though they also lie further along the trunk (section 2.8); that is one more reason the
  diffusion stands beside. The state-only transfer reference of section 6.4 (k-nearest neighbours) understates what
  state carries in the simulations' noisy dimensions and stays the reference of the real data. Both state-only
  references read every member's expression over the base member's variable genes, taken by name. The table counts, per
  entrant, the triplets whose members ran under different procedures of rule 1.
- **Real data, as estimates beside the verdict.** R_B is the response index of section 6.3, per entrant and dataset,
  combined across the datasets of tier 1 and tier 2 as a mean over the datasets with its t interval, the weighted
  summary beside; it keeps its signed mean there, with the mean of |index| over draws beside it. The mixing ratio's
  index is printed for its one dataset. R_P comes from the cytokine experiment: each entrant is run on each medium's
  snapshot (section 2.5), and for each pair of media that both meet the minimum number of clones, R_P is the slope
  through the origin of the change of the day-2 cells' shares between the two media regressed on the change of their
  clones' compositions between the media, pooled over cells and fates (each clone counting once, section 5), over the
  day-2 cells whose clones meet the minimum in both media. The clones' compositions are themselves samples, which
  flattens a plain slope, so its denominator is corrected: the estimated sampling variance of the change of the clones'
  compositions (section 5.2's estimator in each medium, summed over the two media) is subtracted from the sum of squares
  of that change. The slope is undefined where the corrected denominator is not above 0, and the uncorrected slope is
  printed beside. The slope is unstable where the corrected denominator is near 0, and the pairs of media are not
  independent (each medium enters several pairs), so the mean over pairs carries no interval of its own. The entrant's
  R_P is the mean over the pairs. These real-data quantities are scaled by the change that abundance or the clones show,
  not by a known change of propensity, so the thresholds 0.2 and 0.5 apply to the simulated quantities only.

## 10. Reporting and availability

- **Every run is reported:** runs that did not finish (with the reason), runs remedied under rule 1 (with the failure
  beside them), the runs beside the snapshot limit (section 2.7), and the tools that did not enter (with the stage at
  which they stopped).
- **One report holds every result** of sections 4 to 9, for every entrant, reference and dataset, at both minima, in
  both arms where the arm gives them.
- **What each kind of extra input buys,** on the same data: expression only (the snapshot entrants); a pseudotime
  (CellRank); sampling times (the time tier); clone labels (LineageOT and the reference trained on clones).
- **Cost:** time and peak memory per run against the number of cells, and each tool's requirements.
- **Availability.** The code of the benchmark, each tool's environment lock file, the fate shares of every run, every
  score and the ledger are released with the paper under an open licence. The datasets are public, from the sources
  named in the dataset table.

## 11. Deviations

Any change to this protocol after it is fixed is recorded in a dated list of deviations, with its reason and with what
had been seen of the confirmation data when it was made. Where a deviation changes an analysis, the analysis as
specified here is reported beside the changed one, and the verdict is the specified analysis's unless a fault makes it
wrong; both are reported. The correction of a fault in our own code is recorded in the same list, whether or not it
changes a rule. A fault of the analysis code found after scores have been seen is corrected and recorded as a
deviation, with the result before and after the correction.

## 12. What was known when this protocol was fixed

- **Discovery data, fully analysed.** Every entrant's matched-input run at its defaults on both discovery datasets, with
  all the scores of section 5; the precision of the scores as a function of the number of clones; the native arm's runs
  at full size that fitted a memory cap of 8 GB (`notes/benchmark/NATIVE_STEPS.md`); and the repeated draws behind
  section 8.1: the three state spaces, the fractions of cells kept, UMAP seeds, both forms of depletion, the mixing
  ratio, the method's own seed, other root cells and Palantir's pseudotime, and single-day snapshots for tier 1b.
- **The choice of the primary arm** was made after the matched-input scores on discovery data had been seen, and after
  each tool's documentation had been read and found, for most tools, to give no complete path from an expression
  matrix to a fate probability per cell on data like these (it sets values for its own example, leaves choices to the
  user, or, for PRESCIENT, stops before any fate readout). An earlier plan had made the native arm primary. The change
  was made before any confirmation dataset was opened, and the safeguard of section 3.4 (a reversal in the native arm
  makes a claim "not robust to the pipeline") was added with it.
- **The minimum of later end-state cells** was chosen as 2 after the discovery data's precision had been seen; because
  the choice moves numbers, every verdict is printed at 5 too.
- **Each clone counts once in the pooled quantities** (section 5): this rule was adopted after claim 2's quantities on
  the discovery data had been seen pooled over cells, each cell weighing alike. With it, the reference condition of
  section 9.2 holds on CellTag, where it had failed, and most entrants' readings there move from "not readable" to
  "later"; on the culture the readings are unchanged but for PRESCIENT's (from c_ref above 1 to "undecided"). The
  verdict test across datasets (section 7) and the levels of the two directions were changed at the same time, from
  the weighted summary and from one Holm procedure for both directions, before any confirmation run.
- **Claim 1's embedding.** The 2-D UMAP was made claim 1's primary embedding, and the 3-D UMAP the one beside it, when
  the draws on the discovery data were designed, before any of their results was seen.
- **The claims' entrants** follow from rules fixed before any confirmation data were opened: claim 1 takes the entrants
  that read coordinates or a neighbour graph (FateCompass, which reads neither, left it after its development runs,
  below); Slingshot (whose curve weights make claim 2 true and the response to abundance zero by construction) and
  PRESCIENT (generative, accuracy only) are outside the claims.
- **The thresholds of claim 3** (0.2 and 0.5) were fixed before any entrant was run on simulated data. After they were
  fixed, some entrants were run on one development triplet (Wright–Fisher seed 0, at s = 0.39) to exercise claim 3's
  code. Then, to fix the number of confirmation seeds and the form of the check at s = 0, the seven claim entrants were
  run on the triplets of every development seed at the hidden and the calibrated levels (Wright–Fisher seeds 0–5,
  LineageSim 0 and 3–5, the diffusion 0–3), and the spread of R_B, R_P and R_P − R_B between seeds was measured
  (`benchmark/stagec/dev_triplets.sh`, `benchmark/stagec/dev_triplets.py`,
  `results/benchmark/stagec/dev_triplets/summary.md`). From these spreads steadiness came to be read by the magnitude of
  R_B, and the numbers of seeds of section 2.8 were fixed. The check at the hidden level showed offsets that came from
  the thinned member, which was rebuilt: first to match the changed member's realised numbers rather than its expected
  ones, then to match the early sample's end cells as well (section 2.8; a version between the two matched the early
  cells past the decision, which took some progenitors out of the thinned member). The entrants were rerun on the
  rebuilt members each time, and the earlier scores are kept beside (in `results/benchmark/stagec/dev_triplets/`:
  `superseded_expected_thinning/`, `superseded_early_sample_shared/` and `superseded_early_post_matched/`). To measure
  the differences more closely, the seven claim entrants were also run at the hidden level on Wright–Fisher seeds 6–17
  (StationaryOT, PBA, STEMNET and CellRank first, then FateCompass, Palantir and scRL). The form of the check and its
  restriction to Wright–Fisher (section 9.3) were fixed after these development numbers had been seen: over the 18 seeds
  StationaryOT is bounded and no entrant departs, R_P − R_B having the mean (SD) +0.069 (0.475) for CellRank, −0.179
  (3.192) for Palantir, −0.013 (0.217) for PBA, −0.960 (2.210) for FateCompass (−2.80 on seeds 0–5, −0.04 on seeds
  6–17), −0.004 (0.034) for StationaryOT, −0.057 (0.180) for STEMNET and −0.422 (0.974) for scRL, the values the
  confirmation seeds are read against, while in the diffusion the progenitors' states differ between the changed and the
  thinned members (section 2.8). No confirmation seed has been generated. The rules set at the second reading of this
  protocol (the set E and the form of the check, R_P and R_B over the progenitors covered in all three members, claim
  1's undefined draws and its median on the log scale, the test on source means, the accuracy datasets taken from the
  triplets' base members, and the scheduler's sum of caps) were fixed after the development triplets and the discovery
  data had been seen, before any confirmation data; on the development seeds the rule of coverage changed no seed's
  evaluation and moved only FateCompass's numbers, by up to 0.07.
- **The counts of section 8.1** were derived from the discovery draws after their results had been seen, and are fixed
  here. The trims beside them (5 draws of 50% of the cells, none of 20%, 3 draws on the 3-D UMAP, one fraction of
  depletion, the settings grid on five datasets, tier 2's runs) were decided from the matrix's cost on one
  workstation, before any confirmation run, for every entrant alike.
- **Claim 1's rules after its development runs.** CellTag and the culture limited to L were run on the 2-D UMAP and on
  three draws of 90% in both spaces, and the claim's entrants on Wright–Fisher seeds 0–5 and LineageSim seeds 0 and 3–5
  at the calibrated level (`benchmark/stagec/claim1_dev.sh`, `claim1_dev_sims.sh` and `claim1_dev.py`;
  `results/benchmark/stagec/claim1_dev/`). After these runs, before any confirmation dataset was opened, FateCompass
  left claim 1, the floor of 0.01 on the spread of an entrant's shares was set, a run that fails on the UMAP after rule
  1 was left out of L, the label of the simulations took its two forms, and the seeds of claim 1's simulations were
  fixed. These rules did this to the development numbers:

  | | As run | Without FateCompass | And with the floor |
  |---|---|---|---|
  | CellTag, L | +1.900 (4 entrants) | +1.900 (4) | +1.332 (3: CellRank, PBA, StationaryOT) |
  | The culture, L | +0.878 (3) | +0.878 (3) | +0.878 (3: Palantir, PBA, StationaryOT) |
  | Wright–Fisher, seeds with an L | 6 of 6 | 6 of 6 | 3 of 6 |
  | Wright–Fisher, mean L (SD) | +0.404 (0.180) | +0.784 (0.352) | +0.631 (0.478) |
  | LineageSim, seeds with an L | 4 of 4 | 4 of 4 | 3 of 4 |
  | LineageSim, mean L (SD) | +0.476 (1.308) | +0.476 (1.308) | +0.948 (0.553) |

- **The snapshot limit** was lowered from 49,116 to 12,000 cells after the discovery runs had shown PBA and
  StationaryOT at the memory cap and FateCompass's low coverage (section 2.7), and when the matrix's cost on one
  workstation had been estimated; the rule that fixed 12,000 was written before the runs that confirmed it. Every
  entrant's matched-input run at its defaults on both discovery datasets limited to 12,000 cells was made and scored,
  beside the full-size runs, before the protocol was fixed (`results/benchmark/stagec/limit_dryrun_L12000.md`). The
  limit left every entrant's skill within its interval of the full-size value except Palantir's, which moved by more
  than 1, in opposite directions on the two datasets: on CellTag from −0.50 at full size to −1.68 at the limit, and on
  the culture (by its fallback) from −1.42 to −0.39. That is a finding about Palantir's dependence on the cells drawn;
  the runs at 49,116 cells on four confirmation datasets (section 2.7) are where the confirmation data show it.
- **The rule for fates** (30 cells in the snapshot as drawn) was set before the end populations at the limit were
  counted; the counts were then made from the confirmation data's metadata.
- **The in vivo experiment's clones** were split by cohort when the rules of the snapshot were written as code; the
  inclusion check had counted them unsplit (527 / 331, against 451 / 269 split). Likewise, scGESTALT's counts of
  section 2.4 (133 / 77) are over its end states as section 14 defines them; the inclusion check had counted 136 / 81
  with "Unknown" and "Nascent neurons" among the end states, which name no mature type.
- **The cores of a run.** Each tool's run at a narrower width was compared with its run at 8 cores on CellTag limited
  to L before the protocol was fixed (section 8.3): moscot's and FateCompass's numbers, and the shared inputs' principal
  components, change with the number of cores, so they keep 8.
- **The settings grids** were read from each tool's documentation; no setting other than the defaults has been run.
- **FateCompass's end nodes** were changed from its own rule (the first cells by index of each end population) to a
  draw from the whole end population before any of its repeated draws on the discovery data were run; its full-data
  runs on the discovery data were repeated with the change.
- **Confirmation data:** only what the inclusion rules and the rules of sections 2.5 to 2.7 need (numbers of cells,
  time points, annotations, clone labels and cohorts, to count the clones and to draw each snapshot and count its end
  populations), each read entered in the ledger. The tier-2 files had been read by earlier, unrelated analyses in this
  repository; for this protocol, their numbers of cells, the names of their annotations' categories and the number of
  cells in each start and end state were read, and, to compare the workstation's copies with the public records, a
  fingerprint of each copy (its cell and gene names, and the sum and sum of squares of its expression). No method was
  run on any confirmation dataset, no reference was trained on one, and no outcome was scored.

## 13. Code, tests and the fixed version

- **Code.** The harness is the `benchmark/` tree of this repository: `truth.py` (truth, tier 1b's truth and the
  reference trained on clones), `scores.py` (every score, with the clone weights of section 5), `stats.py` (the
  one-sample t-test of the claims, the weighted random-effects summary beside it, the verdict levels of section 7, and
  leave-one-source-out), `decide.py` (the decision code: each claim's dataset-level effects L, D and E, eligibility, the
  test across datasets with the test on source means beside it, claim 2's two tests and the simulations' condition,
  claim 3's set E, check and verdict with the rerun read by the same rule, and one function, `decide`, that takes every
  claim's inputs and returns the three verdicts with their labels, so that no caller combines anything; run on the
  discovery data and the development triplets by `stagec/decide_dryrun.py`,
  `results/benchmark/stagec/decision_dryrun.md`), `stageb/` (the shared inputs and every perturbation,
  `data/prepare.py`; one runner per entrant; the capped wrapper `run_capped.sh` with its scheduling caps, the slots
  `slots.sh`, the steps' slot `slot.sh` and the drivers' choice of a cap `caps.sh` and `cap_for.py`; the drivers),
  `stagec/` (the native arm, the counts, tier 1b, the draws, the hours, the core-width check `width_check.py`, claim 3's
  development triplets `dev_triplets.sh` and `dev_triplets.py`, the comparison beside claim 3's check
  `thinning_compare.py`, the level figures of section 7 `levels.py`, the window `window.sh` and its opening checks
  `machine_state.py`; `counts.py`, which fixed the counts of section 8.1, takes its own median over whichever entrants
  are defined and is not the decision code), `confirm/` (the rules that build every confirmation snapshot: clones split
  by cohort, the set-aside, the scored cells, the limit's draw and the fates, `snapshot.py`; and the per-cell metadata
  of each confirmation dataset by section 14, `meta.py`) and `sims/` (the two simulation generators of ours and the
  adapter of LineageSim's output). Nothing in it imports from the earlier registered analysis. The loader of each
  confirmation dataset is written from section 14's definitions and `confirm/`, committed, and named in the ledger
  before its first run. The other code written after this protocol is fixed implements the protocol and changes none of
  its rules: the list of the matrix's runs and the scheduler that runs them on the slots of section 8.3; each runner's
  selection of a setting of the grid (`BENCH_SETTING`), which sets only the argument and value that
  `notes/benchmark/SETTINGS_GRID.md` names, with a test that each setting's run differs from the default's only there;
  and the code that builds the tables. It is run on the discovery data first, and committed and named in the ledger
  before its first run on confirmation data.
- **Known-answer tests** (`benchmark/tests/`): the noise correction, pooled and within strata, and the single-cell
  stratum's plug-in against their exact expectations; the fill rule; the calibration slope, c_ref and the response index
  (the signed form, equal to the plain ratio for one thinned lineage and not cancelling where signs differ); the clone
  weights (a clone's cells duplicated leave every pooled quantity unchanged; one cell per clone gives the unweighted
  value); c_ref's undefined draw, the per-quantity rule for undefined draws, and the readings; the cytokine slope's
  correction for sampling noise; the reference's leakage control (cross-fitting by clone against by cell); the
  one-sample t-test's one-sided level at four and six datasets of unequal variances; the random-effects summary (equal
  variances give the one-sample t-test exactly; the REML estimate matches a grid maximum); the verdict levels (Holm's
  procedure for "supported", the fixed level for "contradicted"); the decision code at each threshold, every expected
  value worked by hand (claim 1's undefined draws, a ratio of 0 or infinity, exactly half of the draws, eligibility and
  the median on the log scale; claim 2's medians, eligibility on both quantities, its variance under section 5.7's rule,
  the larger of the two tests and the simulations' condition; exactly two thirds of the seeds; effects without variance,
  and undefined effects, which stop the computation; the test on source means at 0.05 and the labels; claim 3's p-values
  with the factor 2 and |R_B|, p_in's larger test and its factor of the number in E, E over both families and both
  levels of Wright–Fisher, five in E, the check's 90% interval and two-sided t at 0.05 over the entrants it covers,
  set-asides, the rerun, "contradicted" by the same entrant in both families, and the marking; exactly three claims;
  claim 1's four entrants, the floor of 0.01 at exactly that value and just below it, the failures on the UMAP, a seed
  with two entrants and the two labels), inputs that must stop the computation (a reference condition that is not True
  or False, lists of another length than the family's number of seeds, an evaluated seed given as a number, one of the
  seven entrants missing, an unknown key, a fault found with no entrant departing, the native arm's or the 49,116-cell
  runs' inputs left out), and "no verdict" kept apart from "not decided"; and 131 faults planted one at a time in a copy
  of that code, the 67 of an independent reviewer among them, each of which fails a test
  (`benchmark/tests/planted_faults.py`); on one development member, each of claim 1's four entrants giving other shares
  on the 2-D UMAP than on the principal components, with FateCompass the control that gives the same
  (`benchmark/tests/test_claim1_space.sh`); the counts' rule; tier 1b's truth against an independent recount; the
  wrapper's verdicts and refusals (finished, over the time cap, at a scheduling cap, below it, not started, refused
  without a cap; the checks that need a window run only inside one) and the slots (the widths and the 4-core slot; each
  tool's width when the driver names none, on real and simulated data; a run of the window holding every slot; a run
  waiting while the caps in progress and its own exceed the budget; a run under the 32 GiB cap outside the window
  refused before it takes a slot; the steps' slot under their own cap, counted in the budget, an 8-core slot whatever
  the run's width, a step waiting while memory is short, and one stopped at its own memory limit repeated under the next
  cap while a kill from outside is not; every driver on the three slots, each step with a cap; the window's commands
  reading nothing from its run list); the output folder of a run with the method's own seed (never the folder of the run
  at the defaults); the rules of the snapshot (clones split by cohort, the minimum over the fates only, the set-aside's
  hash and its condition, the 30-cell rule, the cap on scored cells per clone, and the limit's draw, identical to the
  one that built the discovery data's limited inputs); the window's opening checks (a shell counted only by its own
  script, the wait for another study's job, the memory threshold); the simulation generators (the martingale property,
  the committor against Monte Carlo absorption, the thinned member's realised numbers per sample, label and progress bin
  against the changed member's, at the early sample its cells with an end label, the early cells without one the base
  member's cells with the base truth, the output layout); and claim 3's state-only references (R_B = 0 exactly over the
  base member's genes taken by name, where a comparison by position is not; the reader of the truth recovering a change
  carried by expression).
- **The fixed version** is this file, `notes/benchmark/SETTINGS_GRID.md` (each tool's settings), and
  `notes/benchmark/NATIVE_STEPS.md` (each tool's native workflow, argument by argument), identified by their SHA-256
  hashes, together with the commit that holds them and the `benchmark/` tree. The hashes and the commit are recorded in
  `notes/benchmark/PROTOCOL.sha256` and in the ledger, with the date.

## 14. Appendix: the definitions of each dataset

Fixed from each source's own cell annotation, as read for the inclusion check (`benchmark/gate1b/structure_check.py`;
the records in `results/benchmark/gate1b/structure/`). The start population is the cells annotated with the progenitor
states, and the end populations the cells annotated with each end state, at any time point (section 2.5). The strata of
the noise correction are the later time point and, where the file records it, the sample named in the column "Strata".

**Tier 1 and beside it.**

| Dataset | Early time point: progenitor states | Later time points: end states | Clone; cohort | Strata | Stated sampling design |
|---|---|---|---|---|---|
| `invivo` | day 2: Undifferentiated, Prog | days 9 and 16: B, Baso, DC, Ery, Mono, NK, Neu, T | the clone matrix's clone; cohorts, labelled A, B and LK (the labels that enter the set-aside's hash): the two Lin−Kit+Sca1hi cultures A and B and the Lin−Kit culture LK. At day 2 the label comes from the column "Library": a name beginning d2A is A, d2B is B, and any other (d2_1 to d2_5) is LK. At days 9 and 16 it comes from the column "Recipient mouse": a name beginning A (A1–A5) is A, B (B1–B5) is B, and any other (IV4, IV5) is LK. The loader checks that the cells labelled LK are exactly those whose "Starting population" is Lin-Kit | library | about 10% of Gr1+ and 50% of Ter119+ cells profiled at harvest (GEO GSM4185643) |
| `cytokine` | day 2: Undifferentiated | days 4 and 6: Ba, Eos, Er, Ma, Mk, Mo, Neu, cDC, pDC1, pDC2 | the clone matrix's clone; one cohort (the media divide it after barcoding) | library | none stated |
| `ctm_lsk` | day 2.5: MPP, MPP/GMP, MEP | day 5: Baso/Eos, Ccr7_DC, Ery/Meg, Lym, Mast, Mono, Neutro, pDC | the source's clone label; one culture | replicate | none stated |
| `ctm_iep` | day 3: early | days 12 and 21: reprogramming, dead-end | the source's clone label; cohorts: the two cultures, column `replicate` (no clone in both) | sample | none stated |
| `crest` | E11.5: NPBL, NPBM, Rgl1 | organoid day 7: DA; GABABI, GABABL1, GABABL2, GABABL4, GABAUnk; GLUAL1, GLUBM1, GLUBM2, GLUFP, GLUMHB1 | the allele string within an embryo, without the strings found in more than one embryo (primary); with both arrays read (sensitivity); cohort: the embryo, column `embryo` | organoid sample | none stated |
| `cordblood` | day 3: DC precursor, Early Erythroid, HSC/MPP 1, HSC/MPP 2, MEMP, Mid Erythroid, Mono precur, NMP | days 10 and 17: Mast cell, Monocyte, DC | the source's clone label; one donor | batch (GFP gate) | GlyA+ cells excluded at days 10 and 17, so erythroid cells are not an end state |
| `watermelon` (beside) | day 0 | day 14: the three reporter gates (high, medium, low) | the first barcode listed for each cell (primary); the full barcode set (sensitivity); one culture | sample | the gates are sorted samples whose fractions are not stated |

**Tier 1b** (no time points: the scored cells and their clone-mates are in the same sample).

| Dataset | Progenitor states | End states | Clone; cohort | Strata |
|---|---|---|---|---|
| `rodriguez` | HSC | Mk, Ery, GM, Ba, preB, preDC (MPPs are neither) | a barcode; cohort: the mouse, column `mouse` | library |
| `darlin` | HSC | Meg, Ery, Neu, Mon, Baso, Dc (LMPP and Intermediate are neither) | the barcode; one mouse | tissue |
| `scgestalt` | the source's progenitor types (radial glia and progenitors) | the neuron classes, each a cluster of the source's own table (its three spellings of granule cells are three clusters, so three classes), oligodendrocytes and ependymal cells; "Unknown" and "Nascent neurons" name no mature type and are neither | an exact edited allele; cohort: the fish, column `orig.ident` | sample |
| `trex` | RGDG, RGSZ, SZNBL | neurons, astrocytes, mature and myelin-forming oligodendrocytes, ependymal cells: four end states, each the union of the source's annotations that its own descriptions place there (OBNBL5, described as inhibitory neurons, is a neuron class); OPCs, committed and newly formed oligodendrocytes, neuroblasts, microglia and perivascular macrophages are neither | the source's clone; cohort: the brain, column `brain` | sample |
| `itracer` | dien_NPC, hind_NPC, tel_NPC | choroid_plexus, dien_neuron, hind_neuron, tel_neuron | the barcode-and-scar list; cohort: the organoid, column `orig.ident` | sample |

**Tier 2** (no clones; the annotation column named).

| Dataset | Column | Start population | End populations |
|---|---|---|---|
| `setty` | clusters | HSC_1, HSC_2 | Ery_2, Mono_2, DCs, CLP, Mega |
| `pancreas` | clusters | Ngn3 low EP | Alpha, Beta, Delta, Epsilon |
| `dentate` | ClusterName | RadialGlia, RadialGlia2, nIPC | Granule, ImmAstro, OPC |
| `lung` | clusters | AT2, Club | AT1, Ciliated, Goblet |
| `hemato` | Cell type | HSC | Ery D, GFP+ MkP, Tom+ MkP, GMP/Neut progenitor B, Lymphoid C, DC progenitor |

For the cytokine experiment, the media are the full cocktail (which also holds the day-2 cells), M-CSF, G-CSF, EPO and
SCF.
