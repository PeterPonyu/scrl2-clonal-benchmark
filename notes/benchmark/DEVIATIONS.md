# Deviations from the fixed protocol

The protocol was fixed at commit e3d4be8 (`notes/benchmark/PROTOCOL.sha256`). Section 11 asks for this dated list:
every change to the protocol after that, with its reason and with what had been seen of the confirmation data when it
was made, and every correction of a fault in our own code, whether or not it changes a rule. Where a deviation changes
an analysis, the analysis as specified is reported beside the changed one, and the verdict is the specified analysis's
unless a fault makes it wrong.

## Deviations of the protocol's rules

### 1. Section 8.3: the runs found after the window's second evening (2026-11-26)

- **The text as fixed.** "A run that moves to the 32 GiB cap at L, and a run repeated alone after it exceeded its time
  limit while sharing the machine, are made in the window's second part."
- **The change.** Such runs that are found after the window's second evening (Friday 27 November 2026) are made in a
  further part of the window, after the matrix outside it, under the same rules: alone on the machine, under the same
  caps, after the same opening checks, on an evening the author names then, and only if such runs exist.
- **The reason.** The order of the window's parts and the hours outside it. The author named Thursday 26 November for
  the runs at 49,116 cells and Friday 27 November for the timed runs (the order of the parts is logistics, not a rule:
  which evening a part falls on changes no analysis; recorded in the ledger). The matrix outside the window takes at
  least 33 hours (section 8.2), so most of the runs that could move to the 32 GiB cap at L, or exceed their time limit
  while sharing, are made after Friday's part.
- **Analysis changed:** none. **Seen of the confirmation data when it was made:** nothing: no result of any run read
  (claim 3's hidden-level runs on the simulated confirmation seeds were going; the inputs of C2, C3 and C5 had been
  built, with no method run on them).
- Ruled by the coordinating session on 2026-11-26, before any such run exists.

### 2. Section 2.5: the expression as stored, in cases it did not foresee (2026-11-26)

- **The text as fixed.** "Where a file stores counts (integer values), each cell is first scaled to the median total
  count (scanpy's `normalize_total` at its default) before the log transform of section 3.6; where it stores
  normalised values, they are used as stored. The loader of each dataset records which applies, before any run; the
  native arm's steps that need raw counts run only where the file stores them."
- **The rule, for every dataset** (the loader, `benchmark/confirm/inputs.py`; its tests,
  `benchmark/tests/test_confirm_storage.py`), decided from each file's stored values alone, over all its cells, by a
  criterion written and committed before it was applied:
  - *Which matrix of a file is the expression.* The matrix over the most genes that is not centred or scaled; among
    such matrices, integer counts before linear normalised values before log1p of normalised values. A centred or
    scaled matrix (a negative value, or a variable-gene subset of another matrix in the same file) is a derived product
    and never the expression.
  - *Three cases.* Integer counts (every stored value an integer); linear normalised values (every cell's values sum to
    one constant); log1p of normalised values (expm1 of every cell's values sums to one constant). "One constant" means
    within a relative tolerance of 1e-3 of the median, for every cell with any expression; the tolerance is 25 times the
    float32 rounding seen in the culture's normalised file (largest relative deviation 4e-5) and far below the spread
    of cells' totals in any file of counts. A file that fits none of the three cases (or both of the last two) stops its
    loader, and the coordinating session is asked before anything is done: no other transformation is guessed.
  - *Log1p of normalised values.* The loader takes their expm1 and hands on the linear normalised values; from there
    the dataset is one that "stores normalised values". Nothing downstream changes: section 3.6's log1p gives the
    stored values back, and in the native arm each tool's documented steps run as written on normalised values (the
    steps that need raw counts do not run, as 2.5 says). No step is skipped by a special case anywhere but in the
    loader.
  - *Several totals, or files joined on a subset of genes.* Where a dataset's cells are normalised to more than one
    total, or its files are joined on the genes they share, every cell of the snapshot is brought to one total by
    2.5's rule for counts (scanpy's `normalize_total` at its default, the median total over the snapshot's cells),
    then section 3.6's log1p. Two named cases are handed on only this way, never as stored: the fourth, linear values
    whose cells sit at or below one total per file (Rodriguez, below), and the fifth, linear values at a few totals
    (the in vivo experiment, below).
  - The loader records in each manifest (`storage`) every matrix of every file, the slot read, the case, the constant,
    the maximum stored value, the totals found and the number of genes.
- **The cases found** (500 cells per file when ruled; then over all cells by `benchmark/confirm/storage.py`, after this
  rule was committed, in `results/benchmark/confirm/storage/<dataset>.json`):
  - *CREST (C5).* Both files (E11.5, 13,632 cells; organoid, 34,261 cells; the same 32,285 genes; X their only
    matrix) store log1p of counts per 10,000: expm1 of every cell, over all 47,893, sums to 10,000 (to six decimals);
    the maxima are 7.36 and 7.62 (6.36 and 7.19 in the samples). Read literally, section 3.6 would take a second
    logarithm, an input no other dataset has and no entrant's documentation describes.
  - *Cord blood (C8).* X is dense and scaled on 3,462 variable genes (66,251,878 negative values over its 24,885
    cells); the layer 'seurat' holds the same 3,462 genes (12,527,599 negative values); raw.X holds 21,924 genes as
    log1p of counts per 10,000 (expm1 of every cell sums to 10,000 within 2.4e-7; maximum 8.47). The loader reads
    raw.X and hands it on as CREST's.
  - *Rodriguez (B1).* Three batch files (16,976, 10,375 and 4,845 cells; 17,129, 34,585 and 33,823 genes, 17,041 in
    all three; X their only matrix) of linear values (non-negative, not integers; expm1 sums nowhere near one
    constant), each batch normalised to one total, 1,738.68, 5,307.33 and 6,387.89 (the maximum of each file, which its
    median cell reaches), with cells whose total lies below it and none above. Below it by more than 1e-3: 1,745 of
    16,976 cells in batch 0 (one by more than 1e-2; the lowest 1,713.21, 1.5% below), 16 of 10,375 in batch 1 (none by
    more than 1e-2; the lowest 5,290.18, 0.3% below), 32 of 4,845 in batch 2 (none by more than 1e-2; the lowest
    6,362.54, 0.4% below). The 500-cell samples read when the rule was made missed those cells, which is why the
    loaders read every cell. Such a file is not normalised to one total, so it fits none of the three cases: the loader
    stopped on it, and the coordinating session ruled (2026-11-26) a named fourth case, with its own test and the
    three cases' tolerance of 1e-3 unchanged: values non-negative and not integers, expm1 sums not one constant, and
    cell totals with one maximum per file that at least half of the cells reach within 1e-3. Such a file is handed on
    only through the common-total rule, never as stored; a file outside the four cases still stops the loader. Under
    log1p a factor of 3.7 between batches is not a shift: it would put into every entrant's input a difference between
    batches that is our loading's, not the data's; and once the genes are cut to those in all three files, no cell keeps
    its stored total anyway. The loader joins the files on the 17,041 genes, brings every cell to the median total over
    them (scanpy's `normalize_total` at its default), then section 3.6 takes log1p.
  - *The datasets the rule leaves as they were.* Every other file holds one matrix (X, or the GEO files' normed
    counts), so the order of matrices changes no dataset: C2 (GEO, linear normalised to 3,229.89), C3, C4, C7, B6, B9
    and B11 (counts), B2 (linear normalised to 10,000). C2's and C3's inputs rebuilt under the rule are identical to
    their first builds in every array, the partition and obs (`results/benchmark/confirm/check_loaders.md`).
  - *The in vivo experiment (C1).* Its one matrix (GEO normed counts; 182,173 cells, 25,289 genes) holds linear values
    (non-negative, not integers, maximum 2,079; expm1 sums not one constant) at exactly two totals, each within 1e-3:
    4,948.60 for all 19,045 cells of day 2, and 2,363.81 for all 163,128 cells of days 9 and 16. No cell lies off
    them. The recorded fields that separate them are the time point (day 2 against days 9 and 16) and the libraries
    (the day-2 libraries, d2A_*, d2B_* and the Lin-Kit culture's d2_*, hold 4,948.60). Measured over all cells after
    the fourth case was ruled, it fit none of the four cases, so its loader stopped and the coordinating session was
    asked; it ruled (2026-11-26) a named fifth case, with its own tests: linear normalised values in which every cell's
    total lies within 1e-3 of one of a few totals, the totals found by grouping the cells' totals within 1e-3, every
    cell with any expression in a group, at most five groups, each of at least 100 cells; otherwise the loader stops.
    Such a file is handed on only through the common-total rule (`normalize_total` at its default, the median total
    over the snapshot's cells), then section 3.6's log1p. Used as stored, the scored progenitors (all of day 2) would
    carry a factor of 2.09 against every later cell, which under log1p is a difference between the time points made by
    the file's normalisation, in every entrant's input. At L the snapshot holds 1,698 day-2 cells and 10,302 later
    cells, so its median total is the later cells' and the day-2 cells are scaled by about 0.478 (2,363.81 / 4,948.60).
    The manifest records the two totals with their cells, the cells per time point and cohort in each, and the scale.
    Decided before any build of C1 and any run on it.
- **The literal readings are not run beside**: they are not analyses anyone would make.
- **Analysis changed:** the input of C5 and C8 (one logarithm, as every other dataset's) and of B1 (one total).
  **Seen of the confirmation data when it was made:** the files' stored values (their matrices, cases, totals and
  maxima); no method run on any of the three datasets. Decided before any run on them. The inputs of C5 built under the
  literal reading (`results/benchmark/confirm/inputs/C5_49116/`, 2026-11-26 02:53) were discarded with no method run on
  them: only our own readers read them (shared.py's reading functions and STEMNET's input reader in its inputs-only
  mode, which does not call runSTEMNET). Cord blood and Rodriguez had no inputs built.
- Ruled by the coordinating session on 2026-11-26.
- **Which matrix of a file is the expression (2026-11-27, tier 2).** Among several matrices of counts over the same
  genes, the file's X is the expression: the record's own matrix, the layers being products beside it. It decides lung
  only today: there X, the spliced and the unspliced layers hold counts over the same 24,051 genes and X is neither layer
  nor their sum, while setty's and pancreas's X is their spliced layer exactly; lung's raw.X covers the same genes and is
  exactly log1p of X brought to 10,000, derived from X. The loader took X by the order of its list; it is now the rule in
  `choose_slot` (`benchmark/tests/test_confirm_storage.py`, test_x_among_level_counts: a counts layer listed before X).
  Nothing built changes. **Seen when it was made:** the four tier-2 files' stored values (their matrices and genes).
  Ruled by the coordinating session on 2026-11-27, before any run on tier 2.

### 3. Sections 2.8 and 3.2: the time points of the time tier on simulated data (2026-11-26)

- **The text as fixed.** Section 3.2: the time tier "also uses the cells' sampling times". Section 2.8 describes each
  generator's samples (LineageSim's early sample at the last depth before commitment, its later samples past it) but
  not what the time-tier tools are given as time points.
- **The rule.** On simulated data the time-tier tools (moscot, Waddington-OT, PRESCIENT) are given the truth's samples as
  their time points. In Wright-Fisher and the diffusion that is what they get already: each member's days are its three
  samples (Wright-Fisher 50, 325, 425; the diffusion 3, 22, 26). In LineageSim the early time point is every cell up to
  and including the early depth (depths 0 to 6), and the later time point the cells past it (depths 7 to 17).
- **Why.** Our LineageSim adapter gave the tree's depths as days: 18 days of 1 to 717 cells (seed 1015's base member:
  depth 0 one cell, depth 17 six). moscot failed on all 50 LineageSim members it ran on ("n_components=30 must be
  between 1 and min(n_samples, n_features)=3"), and Waddington-OT on 32 of 50 (the last depth holds no cell of a fate).
  The generator's later samples taken one by one would still leave depth 17's six cells. The correction of our adapter
  is C3 below, made on Friday 27 November after the window's part at 49,116 cells. The 100 runs of moscot and
  Waddington-OT on LineageSim members made on depths (the 18 of Waddington-OT that finished among them) are moved to a
  folder marked superseded, unread, their records kept, and repeated once; PRESCIENT's 30 runs on LineageSim's base
  members wait for the correction.
- **Analysis changed:** the time-tier tools' runs on LineageSim, which enter the accuracy tables and the time tier beside
  claim 3; no claim's verdict. **Seen of the confirmation data when it was made:** the failures' messages and the
  members' numbers of cells per depth; no share and no score of any time-tier run on LineageSim.
- Ruled by the coordinating session on 2026-11-26, before any time-tier run on LineageSim is repeated.

### 4. Section 8.3, rule 2: the perturbed runs on real data made before the defaults at L (2026-11-26)

- **The text as fixed.** Section 8.3, rule 2: "An entrant that does not finish on a dataset has no perturbed runs made
  there, recorded as not run."
- **The change.** An entrant's perturbed runs on a dataset may be made before its run at the defaults at L, which
  belongs to the window's timed part (Friday 27 November). Where that default run then does not finish under rule 2
  (after rule 1), every perturbed run of that entrant on that dataset is moved, unread, to a folder marked superseded
  (`results/benchmark/staged/real_superseded/`, a line per move in its `moves.log`), and the entrant is recorded in the
  matrix's folders as "not run", exactly as rule 2 says; none of them is scored, tabled or looked at. The same holds in
  an embedding for an entrant whose run on all cells there failed after rule 1 (section 6.1). The move is made by code
  with a test (`benchmark/staged/real_plan.py`, `benchmark/tests/test_real_plan.py`), committed and named before the
  first perturbed run.
- **Conditions.** No choice by prediction: every entrant's perturbed runs are listed for every dataset; only the order
  is free. The pairs whose runs finished on the discovery data at L were to come first: every entrant's run at L
  finished on both discovery datasets (stage C, `results/benchmark/stageb/dryrun/<celltag|larry>/perturbed/
  limit_12000_0@pca/`: the eleven entrants and both remedied runs), so the order is dataset by dataset (C2, C3, C5, C1,
  C8, C4, C7) and kind by kind. No output of a perturbed run is read or scored before every default's verdict exists:
  until then rule 1 on a perturbed input follows the default run's verdict and the message in its log alone (a
  remedied run where the tool's own check stopped it with the message that names the remedy), and the draws in an
  embedding follow the verdict of the run on all cells there; rule 1 in full (Palantir's remedied run also where its
  default finished without an estimate for an end, rule 3) and rule 2 apply once every default has its verdict.
  Scoring waits for every run of a claim. Each run under rule 1 on its own input, the slots of section 8.3,
  every driver its own systemd unit, the stop file honoured.
- **Why.** The default runs are timed runs and wait for the evening the author named; without this the machine stands
  idle from about 05:00 to 20:30 on Friday with some 2,900 runs to make.
- **Analysis changed:** none; only compute can be lost. **Seen of the confirmation data when it was made:** no share and
  no score of any run on real confirmation data; the runs of the 49,116-cell part with their verdicts (by then the
  culture's rows only).
- Ruled by the coordinating session on 2026-11-26, before any perturbed run on real data.
- **Corrected 2026-11-27 (a correction of this text, not a deviation; the coordinating session's second reading of the
  scorer):** the entry said that a remedied run also follows a default that "finished without an estimate for any
  scored cell", and that before every default's verdict it follows a default that did not finish. That is not rule 1:
  rule 1 is the tool's own remedy, made where its check stopped the default with the message that names it (CellRank's
  negative or non-summing probabilities, whose message names the direct solver); for Palantir, rule 3 sends an end
  without a terminal state to its documented fallback; a CellRank default that finished without an estimate, or any
  default killed at a cap, over the time limit or failed with another error, did not finish under rule 2. The
  confirmation scorer reads it so (`benchmark/confirm/score.py`, remedy_stands, at its final exception). The run driver
  applied the broader condition until correction C8, installed after the window's timed part of 27 November; a
  remedied run it made on that condition is tabled as made and not used, and the morning report on that part counts
  them.

### 5. Sections 2.2 and 6: the time tier in tier 2 only where a record has sampling times (2026-11-27)

- **The text as fixed.** Section 2.2 says of tier 1b: "The time tier, which needs sampling times, is not run on them."
  Section 6 says of tier 2: "the nine are run on all cells there", the time tier's moscot and Waddington-OT among the
  nine; the protocol does not say what happens where a tier-2 record has no sampling times.
- **The rule.** Section 2.2's rule for tier 1b is extended to tier 2: the time tier is run where a record has sampling
  times, which is lung, with its days as recorded; on setty, pancreas and hemato it is recorded as "not run: no sampling
  times", and none of its runs, perturbed ones included, is made there. Hemato's ages and samples are not given to the
  time tier as time points under any name (a test: the three records' inputs hold a single day, and the run list has no
  time-tier row for them). On lung the days go in as recorded; the loader's table prints the cells per day; where a day
  holds too few cells for a tool to run, that run's outcome is a result under rule 2, and nothing is regrouped.
- **The records' time fields as found** (`results/benchmark/confirm/tier2_metadata.md`): lung, `day`, 13 values from 2
  to 15; pancreas, one day (15.5); setty, none; hemato, two ages (Young, Old) and sixteen samples, which are not sampling
  times.
- **Why.** The reading that makes every run as section 6 says would table failures that the data fix in advance (moscot
  and Waddington-OT need two time points) and say nothing about the tools.
- **Analysis changed:** the time tier's runs in tier 2 (its run on all cells and its perturbed runs on setty, pancreas
  and hemato) are not made; the hours and the run count fall by them (given with the tier-2 loaders' table). **Seen of
  the confirmation data when it was made:** the records' cell metadata only.
- Ruled by the coordinating session on 2026-11-27, before any tier-2 run.

### 6. Section 6.3: the comparison before the mixing ratio, where the scored cells hold one population (2026-11-28)

- **The text as fixed.** Section 6.3: "Before the mixing ratio's runs on the in vivo data, the same comparison is made
  there, on its analysed clones. If the upper end of its interval is below 0.02, the population is taken to add
  nothing, and a method's movement is its response to sampling. Otherwise each method's movement is set against the
  movement of the reference trained on clones, retrained on the remaining clones at each ratio." The text did not
  foresee a dataset whose scored cells all come from one starting population.
- **What was found** (`benchmark/confirm/mixing.py C1`, `results/benchmark/confirm/scores/mixing_C1.json`, 2026-11-28):
  on C1 at L the 479 scored cells at the primary minimum, in 338 clones, are all Lin−Kit+Sca1hi (cohort A 199, cohort B
  280); none is Lin−Kit, though C1 at L holds 1,444 Lin−Kit cells (146 of them start cells, 839 with a clone key). The
  reference with neighbours only among training cells of the same population is then the reference trained on clones by
  construction: skill 0.0389 for both, difference 0.000, interval [0.000, 0.000]. A check that cannot fail shows nothing.
- **The rule.** The condition "the population adds nothing" is not taken as shown. The mixing ratio's 84 runs are made
  as section 6.3 lists them (the other population kept at 0.75, 0.5, 0.25 and 0.1, seeds 0 to 2, every scored cell
  kept). Their reading takes the other branch, each method's index set against that of the reference trained on clones
  retrained on the remaining clones at each ratio, with the raw index tabled beside it. The report says that the
  comparison was made, gave 0.000 [0.000, 0.000], and is uninformative on this dataset because only one population is
  scored, so that section 6.3's premise is untested there; no sentence calls a method's movement its response to
  sampling for this dataset. The mixing index stays reported apart, for its one dataset, in no claim's verdict, as
  section 6.3 says. Whether the other branch can itself move is decided before any mixing run is listed, by counts from
  the inputs alone (the reference's Lin−Kit training cells and clones, at L and at each fraction; the scored cells whose
  reference changes by more than 0.01 at each fraction): where the reference's training set holds no Lin−Kit cell, its
  index is 0 by construction at every ratio, and the table carries the raw index alone, with the note that neither check
  could test the premise on this dataset.
- **What the counts showed** (`notes/benchmark/checks/stageD_mixing_counts_2026-11-28.py`,
  `results/benchmark/staged/mixing_counts.{json,md}`, from the inputs alone, no entrant's run read): the reference
  trained on clones trains on the 479 scored cells in 338 clones, 0 of them Lin−Kit; of C1's 1,444 Lin−Kit cells none
  is a clone-mate of a scored cell, and none of its 3,415 clones spans two cohorts. Thinning Lin−Kit therefore removes
  no training cell and changes no scored cell's clonal composition: the reference retrained at each ratio is the
  reference at L, and the other branch cannot test the premise either. The abundance reference does move (Lin−Kit holds
  5 to 43% of each end population, Neu the most), so the raw index is defined at every fraction: of the 479 scored
  cells, 224, 285, 293 and 294 change by more than 0.01 on Neu at 0.75, 0.5, 0.25 and 0.1 with the truth as p (353,
  471, 477 and 477 with the reference trained on clones), expected from C1 at L, the counts of each input as built
  beside them. So, by the ruling, the table carries the raw index alone, with a note of three things, each with its
  numbers: (i) section 6.3's comparison could not be made informatively on this dataset (one population among the
  scored cells: 0.000 [0.000, 0.000]); (ii) the reference trained on clones holds no cell of the thinned population (0
  of its 479 training cells, 0 of its 338 clones), so it cannot test the premise either; (iii) on the culture, which
  pools the same two populations, the comparison could be made and gave −0.013 (−0.028 to 0.002). No sentence reads
  the in vivo index as a response to sampling alone.
- **Analysis changed:** the reading of the mixing ratio on the in vivo data (section 6.3). **Seen of the confirmation
  data when it was made:** the comparison's own output (the two references' skills on the scored cells, from the truth
  and the snapshot's principal components; each cell's starting population); no entrant's run read.
- Ruled by the coordinating session on 2026-11-28, before any mixing input existed or any mixing run was listed.
  `benchmark/confirm/mixing.py` records the comparison as not informative where the scored cells hold one population
  (correction C12), read independently by the coordinating session before it is used again.

### 7. Sections 3.7 and 5.4: a stored row that is zero for every end (2026-11-28)

- **The text as fixed.** Section 3.7: a cell's shares are the tool's per-cell output over the given ends, "a fate the
  tool does not estimate is *missing*, never zero"; Palantir's shares are its branch probabilities, as returned.
  Section 5.4: a cell without an estimate receives the abundance floor's shares, and a run with no estimate for any
  scored cell is tabled so and treated as a run that did not finish (rule 2). The text did not foresee a tool that
  returns, for some cells, a row that is zero for every end. The frozen code scores such a row as a forecast of zeros.
- **What was found** (the coordinating session's read of the timed part, about 13:55 to 14:10 on 2026-11-28: the
  Palantir rows' summary.json and the row sums of every stored shares.npz there; the ledger): rows whose sum is off 1
  by more than 0.05, out of the cells estimated, B9/palantir 1,517 (all exactly zero), B9/palantir_native 1,386 (all
  zero), C5/palantir_fallback 5,429 (3,907 zero), C4/palantir_fallback 38 (all zero), B6/palantir_fallback 37 (36
  zero), B6/palantir_native_fallback 11,395 (372 zero; 10,050 above 1.05, the largest 6.05); no other tool's row there.
  Over every stored shares file (`notes/benchmark/checks/stageD_zero_rows_2026-11-28.py`,
  `results/benchmark/staged/zero_rows.{json,md}`; 10,620 files, stages B to D, no truth, no score) zero rows occur in
  Palantir's default, its fallback and their native arms only, in every tree (the simulations: the default in 63 of
  890 files, 30,660 rows, the fallback in 5 of 179, 12,898 rows; tier 2's fallback in 6 of 97, 46,520 rows; the scale
  part's in 1 of 4, 13,624 rows; stage B's dry run in 1 file, 51 rows; stage C's development simulations and triplets in
  11 files), and every other tool's rows finite for every end sum to 1 within 0.0007.
- **The rule.** For every tool, a stored row whose values are finite and zero for every end is a cell without an
  estimate (section 5.4). Section 4 defines a cell's shares as the tool's output over the ends, and a zero vector is a
  share of nothing; the runners whose rule divides by the sum already read zero mass so (`shared.renorm`), and scRL's
  rule names the case ("a cell that reaches no end has no estimate"). Every other row stays as returned, whatever its
  sum (what the score functions do with a share above 1 is tabled before anything is decided on it:
  `benchmark/tests/test_shares_above_one.py`). The stored files are not touched and no run is repeated.
- **How it is read.** One read-time function, `benchmark/stageb/score_dryrun.py`'s `no_estimate_zero_rows`, for every
  reader of stage D: the confirmation scorer reads every run through `benchmark/confirm/score.py`'s `read_shares`, which
  applies it (through `run_of`: the accuracy rows and the native arm's, rule 1's remedies and rule 3 in `shares_at`,
  the perturbed comparisons with the change and the response index, the method's seeds, claims 1 and 3); the simulated
  triplets' scorer (`benchmark/stagec/score_triplet.py`) reads through `score_perturbed.entrant_run(...,
  zero_rows_none=True)`, before rule 1 judges a default stopped. The readers not yet written (the grid's table, the
  mixing index, the cytokine slope, the comparison at 49,116 cells) read through the same: in stage D's code only
  score.py names a shares file, and every other reading goes through `read_run` or `entrant_run` with the rule or is
  one of the drivers' four below (`benchmark/tests/test_deviation7.py`, test_no_other_reader_of_stored_shares). Stage
  B's and C's own scorers read as before, and their records stand as made. Beside the row of an entrant whose shares are as
  returned (CellRank, Palantir, PBA and STEMNET, section 3.7) the confirmation tables carry the stored zero rows among
  the scored cells and the range of the other rows' sums (`score.stored_rows_note`).
- **Whether a remedy follows is asked of the rows as stored, whether there is an estimate under the rule** (the
  coordinating session, 2026-11-28, after the scoring side's commit). Rule 3 gives Palantir's fallback where the helper
  found no terminal state for an end; a default with a terminal state for every end and zero rows on the scored cells
  is not that case (its fallback repeats the same computation, fallback_seed acting only on an end without an extreme
  cell), and before this rule "no complete row on the scored cells" and "an end without an estimate" were for Palantir
  the same thing; they stay so. So rule 1's and rule 3's readers in the drivers (`remedy_real.py`, `remedy_needed.py`,
  `remedy_input.py`) read the rows as stored, unchanged; the scorer's `shares_at` asks rules 1 and 3 of the default's
  rows as stored and `score_perturbed.entrant_run` judges the default stopped on its rows as stored, each returning the
  run so chosen read under the rule. Such a default is "no estimate for any scored cell" and no fallback is made, read
  or used for it: on claim 1's simulated input ls_r1009_base_b040@umap3, Palantir's run (both ends with a terminal state,
  4,321 complete rows as stored, its 200 scored rows zero) is tabled so beside claim 1, and no fallback is made. Over
  every stored default with a remedy (the timed part 48, tier 1's perturbed runs 253, tier 2's 248, the simulated
  triplets 1,380), the run the entrant's choice gives is the same before and after deviation 7: no default and remedy
  change places; the one chosen run that gives no estimate under the rule is C5's Palantir fallback at L. The drivers'
  part of the rule is then rule 2's estimate at L alone (`benchmark/staged/real_plan.py`'s `estimates`), in a commit
  of its own, installed at the first moment no unit that reads real_plan.py is running (no stop file is written for
  it: the coordinating session, 2026-11-28), and before the further part is listed: at the latest when every listed
  pass has finished by itself, the further list then made again with it.
- **The frozen reading beside.** `no_estimate_zero_rows(P, frozen=True)` returns the rows as stored, through
  `read_shares` and `run_of` too; off by default (a test: the default is the rule). At stage E, every table entry the
  rule changes (a run that goes from scored to "no estimate for any scored cell", or whose covered cells change) is
  computed under it as well and tabled in the deviations table only, entering no verdict and no median.
- **What it changes, from the stored files alone** (the scored cells of each input; no truth, no score): of the six
  runs above, C5/palantir_fallback, the entrant's run on C5 at L (its default has no complete row on any scored cell,
  rule 3), becomes "no estimate for any scored cell": all 900 of its scored cells are zero rows. B6/palantir_native_
  fallback keeps 253 of its 282 scored cells (29 zero rows; the others' sums 0.046 to 2.57). The other four have no
  zero row among their scored cells (B9's 1,517 and 1,386, C4's 38 and B6's 36 lie outside them). Claim 3's hidden
  check, already made, is unchanged: no zero row among the progenitor rows its scorer reads in any of the 55 hidden
  triplets' Palantir runs. `benchmark/confirm/score_check.py` on the scorer with the rule gives its output before
  the rule, line for line (the discovery data's values unchanged): on LARRY's claim-1 draw (limit_12000_0+keep_0.9_2
  @umap2) the 51 zero rows of Palantir's fallback lie outside the 1,295 scored cells the draw keeps, and the run on all
  cells has none, so no stored development value moves. Scores still to be made that will move: ten LineageSim
  members at beta = 0 (the level beside), with zero rows among the progenitor rows their triplets' scorer reads
  (ls_r1001_base 241 of 243, ls_r1004_changed 2 of 202, ls_r1005_changed 6 and ls_r1005_thinned 2 of 229,
  ls_r1008_base 6 and ls_r1008_changed 4 of 239, ls_r1009_base 185 and ls_r1009_changed 178 of 203, ls_r1010_base and
  ls_r1010_thinned 196 of 212), none of them losing every estimate; claim 1's simulated inputs
  ls_r1008_base_b040+keep_0.9_0@umap3 (81 of 216 scored rows zero), ls_r1023_base_b040@umap2 (1 of 209) and
  ls_r1009_base_b040@umap3 (200 of 200, above).
- **C5's consequence** (choice (ii), the coordinating session's decision): C5/palantir_fallback is "no estimate for
  any scored cell": rule 2, no score, outside C5's medians; Palantir's perturbed runs on C5 are not run, as deviation 4
  did for FateCompass, and the 32 made before the restart with the 40 the pass from 14:35:05 makes (rule 2 as stored
  lists them) are moved unread by the drivers' part's first use, when it goes in. Under the frozen code
  it would have been scored as a forecast of zero for every end on every scored cell, a number about nothing, the case
  the rule was made for. On C5 at L the entrants left after rules 1 to 3, section 5.4 and this rule
  (`notes/benchmark/checks/stageD_c5_paths_2026-11-28.py`, `results/benchmark/staged/c5_paths_{entrants,paths}.json`,
  no score): in the matched-input arm CellRank (its direct-solver remedy), PBA, StationaryOT, STEMNET and scRL, with
  moscot, Waddington-OT and PRESCIENT beside; not Palantir (no estimate), FateCompass (no estimate: all 1,000 walks
  end outside the ends) or Slingshot (over 30 minutes alone); in the native arm CellRank (its remedy), Palantir (its
  fallback, every scored cell estimated), PBA, StationaryOT, STEMNET and scRL; not FateCompass (all 1,000 walks
  outside the ends). C5's 900 scored cells are not cut off from the ends in the shared graph: all 900 have a path to
  an end cell in the 15-neighbour graph undirected and in CellRank's pseudotime kernel (where every cell has one), but
  none has a path on which DPT never falls (the ends at DPT 0.111 to 0.197, the scored cells at 0 to 0.168). That is what
  the counts show; they are consistent with one fact behind the three and do not show it: CellRank's kernel reaches the
  ends from them only through the steps it down-weights against DPT, and its iterative solver stopped short (6,466 rows
  summing to 0.044 to 0.999; the direct solver gives every row 1), Palantir's chain admits only small steps back in its
  own pseudotime, and FateCompass's walks follow its potential, which is not DPT.
- **Analysis changed:** which stored rows are cells without an estimate (sections 3.7 and 5.4), for every tool.
  **Seen of the confirmation data when it was made:** the row sums of the stored shares and the timed part's Palantir
  records (the coordinating session); the zero rows and row sums of every stored file and, at the inputs' scored cells,
  of the timed part's runs and the hidden triplets' Palantir runs (this session); no truth, no score.
- Ruled by the coordinating session on 2026-11-28 in its message received at 13:56:16, before any score of a
  confirmation run existed and before its consequence on C5 was known: the count that showed it (C5/palantir_fallback,
  900 of 900 scored cells zero rows) was sent at 14:06:59. The scoring side's commit (fdfd32d): the `benchmark/` tree
  fe1eb896bc749c5397c8ebd98fad23607507dd6e before, 6e06514b1c62aef69fdc6bf2fbfccd55f8c70fa3 after; the remedies asked
  of the rows as stored and the frozen reading: the tree 6e06514b before, the tree after in the ledger's entry of that
  commit.
- **The drivers' part installed (2026-11-29).** The merge of stage-d-zero-rows-estimates at cd60a779 (f693c467,
  b327a9a rebased onto 5ca71986), at the first moment no unit that reads real_plan.py was running: tier 1's loop ended
  by itself at 12:04:04, the other stages' before it; no stop file was written for it. The `benchmark/` tree
  b875b9d0d0a523bd7b91189c2e18789f11ca72c4 before, f5aaeb51073150b5fc639bf59892605c67d0d0e5 after. Read dry before the
  merge, the branch's `estimates` in the installed plan, against the stored runs
  (`results/benchmark/staged/d7_install_dry_20261129.log`; nothing written or moved): only C5's Palantir runs change.
  Tier 1 lists no line fewer, every C5 Palantir run having been made; its first use moves 114 finished runs unread and
  writes 114 "not run" records (rule 2, deviation 4): the 53 perturbed defaults and their 53 fallbacks, the 4 method
  seeds on the snapshot and their 4 fallbacks. Not the 72 written above: 29 defaults had finished before the restart of
  2026-11-28 at 14:35:05, beside the three records of branch_DA_0.5_0 to 2 ("not run" since 2026-11-27: the two forms
  of depletion coincide), which stay as they are; the pass from then made the other 28 defaults and all 57 fallbacks,
  each fallback listed by rule 3 as stored only once its default had finished. Tier 1's further list (11 rows), tier 2,
  the grid and the media are unchanged. Its first use is the next pass of tier 1, started by no one before the
  coordinating session answers.

### 8. Section 6.3: the response index's reference for a share outside [0, 1] (2026-11-28)

- **The text as fixed.** Section 6.3: the response index of a depletion sets each covered cell's change of share
  against the share it would have if it followed abundance fully, f p / (1 - (1 - f) p), its share p before the
  depletion reweighted by the kept fraction f. The text did not foresee a share outside [0, 1]: there the expression
  is no reweighting of a probability, and it has a pole at p = 1 / (1 - f) (at f = 0.5, infinite at p = 2 and -3 at
  p = 3; one such cell takes the index to 0: `benchmark/tests/test_shares_above_one.py`).
- **The rule.** A cell whose baseline share of the lineage read lies outside [-1e-6, 1 + 1e-6] has no reference: it is
  left out of that index as a cell not covered (section 5.4's rule for the response index, with its share covered and
  the 50% rule) and counted beside. Within the tolerance the share is used as it is. Every other score keeps the value
  as returned, the frozen rule (the coordinating session's reading of (e): Brier and the skills, calibration,
  Spearman, claim 2's quantities, the changes, the mixing index and the cytokine slope are each defined for the value
  as returned; B6/palantir_native_fallback stays as returned, with the note of the stored rows beside it).
- **How it is read.** One place in stage D's code, where an index's reference is computed: `benchmark/confirm/
  score.py`'s `compare` (`scores.has_abundance_reference`, the tolerance `scores.REFERENCE_TOLERANCE`): the index over
  the cells covered in both runs with a reference, `cells_without_a_reference` beside, and the index's own share covered
  (`response_index_covered`), which claim 3's draws read for the 50% rule in place of the change's coverage. Where no
  cell lies outside the range the record is the frozen code's, bit for bit. The simulated triplets and claim 3's hidden
  check compute R_P and R_B, which have no abundance reference; stage B's and C's own scorers keep their reading.
- **What it changes, from the stored runs alone** (`notes/benchmark/checks/stageD_reference_cells_2026-11-28.py`,
  `results/benchmark/staged/reference_cells.{json,md}`; no truth, no score): at the scored cells of every tool's run
  at L that the depletions of tier 1 and tier 2 are set against (162 runs: 126 of tier 1's seven snapshots, 36 of tier
  2's four; 10 of them, without an estimate at L, have no index), no share of a depleted end lies outside the range: no cell is left out anywhere, and the hidden check's 55
  triplets are untouched (no reference there).
- **Analysis changed:** the response index's reference for a cell with a share outside [0, 1] (section 6.3).
  **Seen of the confirmation data when it was made:** the coordinating session's look at the timed part's
  matched-arm Palantir rows (no share above 1 + 1e-9 there); the score functions' behaviour on planted values; no
  count of the rule's effect, which was made after it.
- Ruled by the coordinating session on 2026-11-28, before any response index of a confirmation run existed and before
  any count of its effect. This entry's commit: the `benchmark/` tree in the ledger's entry of this commit.

## Corrections of our own code (no rule changed, no result touched)

| # | Date | Correction | Fault | Test | Seen of the confirmation data |
|---|---|---|---|---|---|
| C1 | 2026-11-26 | `benchmark/stagec/machine_state.py`: the window's opening check counts every script of `benchmark/stagec/` and of `benchmark/staged/` as a driver of the benchmark, stage D's evening script excepted (it opens the window and runs nothing of the matrix itself). Commit 006dfbf; the `benchmark/` tree 7c5d48580a59113c3ff75eb8df1f96ae7915bd28 before (2d588ae), e55feb88a1ec7db6e1e914f8ec22360280449056 after | the check named stage B's and stage C's drivers only, so the window could have opened while stage D's simulation driver (`benchmark/staged/sims.sh`) was running, against section 8.3 (the window opens only when no other run of the benchmark is going) | `benchmark/tests/test_machine_state.py` (test_driver_pattern): fails on the version before (it does not match `benchmark/stagec/dev_triplets.sh`) and passes after | the simulated confirmation seeds were being generated and run (claim 3's hidden level); no result read; no confirmation dataset opened |
| C2 | 2026-11-26 | `benchmark/stageb/include/shared.py`: where `BENCH_INPUTS_DIR` is set, that folder alone names a run's inputs and partition. Commit 006dfbf | the runners' reader first looked the dataset's name up in its table of the discovery datasets, so it stopped (KeyError) on every confirmation dataset before reading the folder it was given; nothing changes for the discovery data, the perturbed inputs or the simulated members | `benchmark/tests/test_inputs_dir.py`: fails on the version before (KeyError for 'C2') and passes after | as for C1 |
| C3 | 2026-11-27 | `benchmark/stageb/include/shared.py` (`time_tier_days`) and the time tier's three runners (moscot, Waddington-OT, PRESCIENT): the time tier's days in a file of each LineageSim member, `time_tier_days.csv` (`benchmark/sims/time_tier_days.py`: every cell up to and including the early depth at day 6, every later cell at the member's last depth, so that the days stay among the manifest's days and end on its last, as the runners' own checks require), read by those three runners only; a LineageSim member without the file stops their run; `day` in obs.csv and every other tool's input unchanged (deviation 3's rule). In the same commit, the native arm's reader: `shared.full_expression` reads a confirmation snapshot's own `X_expressed_stored.npz`. This entry's commit; the `benchmark/` tree 297e265a003bb8de797f0626efd621ba9b89cc1c before, b50f94f03cacf958919615e78b8e8e34a71617c0 after | our LineageSim adapter gave the tree's depths as days (deviation 3): moscot failed on all 50 LineageSim members it ran on, Waddington-OT on 32 of 50 | `benchmark/tests/test_time_tier_days.py`: on the development member ls_r0_base_b040, moscot and Waddington-OT from the tree before (0fe4adb) stop with no estimate for the early sample's cells (moscot: "n_components=30 must be between 1 and min(n_samples, n_features)=3"; Waddington-OT: "'F0' is not in list"), and after both finish with estimates for all 418 of them; no other runner opens the file (of the runners only these three call the reader, and only shared.py and the writer name the file); on a Wright-Fisher member and on two real-data folders (the culture's snapshot at L, the cytokine experiment's) the reader returns obs.csv's own 'day' array, so the three runners' inputs there are unchanged. `benchmark/tests/test_native_reader.py` (with --real) | the failures' messages and the members' numbers of cells per depth; no share and no score of any time-tier run on LineageSim |
| C4 | 2026-11-26 | `benchmark/confirm/perturb.py`: a root drawn for the root-cell source (root:<k>) is drawn again from the same generator while it is the snapshot's own root (`draw_root`); every draw that is not the default root stays the cell prepare.py's draw gives. Commit (this entry's); the `benchmark/` tree before and after are in the ledger's entry of this commit | prepare.py's draw (`rng.choice` over the start cells), which perturb.py followed, could return the default root itself, against section 6.2 ("other start cells drawn at random"); found by the coordinating session's independent reading of 143f055 | `benchmark/tests/test_confirm_perturb.py` (test_root: on three start cells, seeds whose first draw is the default root exist; root:k is never the default root and is the generator's first draw that is not; fails before, passes after; the whole run checks root 1 and 2 against it). The stage C root draws on the discovery data (CellTag and the culture, root 1 and 2) were each another cell than the default root (their manifests: 12897 and 15625 against 11545; 26274 and 38922 against 15652) | no perturbed input of a confirmation dataset had been built; no run on one made |
| C5 | 2026-11-27 | `benchmark/stageb/include/read_inputs.R` (`read_ends`, which STEMNET's and Slingshot's runners source): each end's name read as the manifest writes it (the JSON strings of its "ends" array; spaces, commas, '+', '/' and parentheses kept; a name with a JSON escape it does not undo stops the run). This entry's commit; the `benchmark/` tree 43083a93df787f1ae651ff9bfd5351eacc55f2f8 before, 6f24530692039185448f2735bc4da324dc75a788 after | the reader removed every space and split on every comma, so that an end named with a space or a comma matched no cell: STEMNET's run on all cells of hemato (T5) stopped at 06:27 with every population NA ("All used predictors have zero variance"), and rule 2 then recorded its nine depletion runs as not run. It would have struck STEMNET and Slingshot on cord blood (C8, 'Mast cell') and scGESTALT (B6, 23 ends with a space, some with commas) in tonight's timed part and the runs outside it; no other run had been made on those names. The run and the nine records were moved, with their records, to `results/benchmark/staged/real_superseded/C5_r_reader/` (moves.log), and are made again as rule 2 then lists them; the rerun is not an attempt of the tool (section 8.3) | `benchmark/tests/test_r_read_ends.py`: a synthetic manifest's ends with spaces, two spaces, commas, '+', '/', parentheses, a quote and a backslash read exactly by both R environments, an unknown escape stopping the reader; the real manifests of C8, B6 and T5 read exactly; the reader before reads all three wrong ('Mastcell', 'Cholinergiccells', 'EryD') | the failed run's log (its message and its count of populations) to find the fault; no share and no score |
| C6 | 2026-11-27 | `benchmark/staged/remedy_real.py` (`scored_rows`, which rule 1's decision reads for every remedied row of the run driver): a discovery dataset's snapshot without a `scored` column (the culture's or CellTag's) takes its scored cells from the discovery truth at the primary minimum (`benchmark/truth.py`), placed by `full_cell`, as `benchmark/stagec/score_limit.py` places them; a confirmation snapshot takes its column as before (the first return, unchanged). The pre-flight now runs the same reader on every input (`benchmark/staged/preflight.py`, reader `driver`). This entry's commit; the `benchmark/` tree 4cf7bc1b7a65a2b0785271edfb89f17b47eba7e4 before, the tree after in the ledger's entry of this commit | the reader knew the culture's scored cells only: on CellTag's snapshot at L it stopped (SystemExit), so that for the window's timed rows celltag/cellrank_remedy_direct and celltag/palantir_fallback the decision failed wherever the default had finished, and a remedy needed there (a default finishing with no estimate for a scored cell) would not have been made; found before the timed part, in writing the settings grid's driver | `benchmark/tests/test_remedy_real.py` (test_discovery_snapshots: on both discovery snapshots at L the scored cells equal score_limit's placement and the decision answers both ways; the version before stops on CellTag's); the pre-flight's reader `driver` on every input | none: run before the window's timed part; no run of the confirmation data was read |
| C7 | 2026-11-27 | `benchmark/stageb/data/merge_small_groups.py` (`mark_small`, the shared partition's rule for small groups): only the groups of the other cells (the Leiden labels; the loader's call passes the mask of the cells in neither the start nor an end population, the other callers' groups are matched as 'c' and a Leiden label) with fewer than 50 cells are labelled unclustered; a start or end group is never marked, whatever its name. This entry's commit; the `benchmark/` tree 6e97360a4debfc37326a97ae81ffe4ae8b5d6394 before, the tree after in the ledger's entry of this commit | the rule marked every small group whose name begins with 'c' (meant for the Leiden groups 'c<k>'), so that the end population cDC of the cytokine experiment's G-csf medium (38 cells at L) lost its group in the partition: Slingshot and scRL would have read it as unclustered cells, against the rule's own text ("start and end groups unchanged"); found by the pre-flight of the media's snapshots before any run on them. No other input of the matrix holds a small group named so (every manifest checked: G-csf's cDC is the only end of fewer than 50 cells whose name begins with 'c'). Checkable: the pre-flight's comparison of the partition's cells per end group, the check that found G-csf's cDC, had already passed on all 535 inputs (the 14 timed snapshots, the 4 at 49,116 cells, the 393 of tier 1 and C7, which are its 386 perturbed inputs, where a 50% draw or a depletion could have taken such an end below 50 cells, and Palantir's 7 pseudotime folders, and tier 2's 124), and every built input has been pre-flighted (the inputs counted now equal the record's, set by set). The ends whose names begin with 'c', in every dataset, with their smallest count over its built inputs (the 540 pre-flighted and the discovery data's 92; `notes/benchmark/checks/stageD_c_ends_2026-11-27.py`): C2's cDC, 117 cells in the snapshot at L, at least 56 over its 57 perturbed inputs (keep_0.5_2@pca), 537 at 49,116 cells, 248 in the full cocktail's medium and 38 in G-csf's, the one below 50; iTracer's choroid_plexus (B11), 955 in its one input; no other dataset has one. From now on the pre-flight is run on every perturbed input as it is built, not only on a new dataset's first input, since a draw can make a case that the snapshot does not have (the coordinating session's rule of 2026-11-27) | `benchmark/tests/test_merge_small_groups.py` (an end group cDC of 38 cells kept; a small Leiden group marked; the version before marks cDC); G-csf's partition.csv rebuilt by the rule, then the pre-flight of the media | none: the media's snapshots only; no run of the confirmation data read |
| C8 | 2026-11-28 | `benchmark/staged/remedy_real.py` (`rule1` with `final_exception`, which `decide` reads for every remedied row of the run driver) and the driver's plan `benchmark/staged/real_plan.py` (rules 1 and 2 in `outcome`, the remedied runs `Plan.run` lists, and `defaults_known`): rule 1 by the default's verdict and its run's final exception (the last traceback's 'Type: message' line), the confirmation scorer's condition (`benchmark/confirm/score.py`: REMEDY_MESSAGES, WHOLE_MESSAGE, EXCEPTION, `final_exception` and `remedy_stands`, the same patterns): a remedied run only where the default was stopped by the tool's own check with the message that names the remedy (CellRank: "value(s) are negative", "value(s) do not sum to 1"; Palantir: "No cells provided for run_palantir terminal_states", matched whole), or where Palantir's default finished without an estimate for an end; none after a cap, the time limit, a run not made or any other error, nor after CellRank's default that finished without an estimate. Before every default at L has its verdict (deviation 4), the plan reads the default's verdict and its log's message, no shares. This entry's commit (the merge of stage-d-settings-grid at b16789a, with the settings grid and the media, listed below as new code); the `benchmark/` tree d424936f47e35c0ad66e625f45802e708bc7e282 before, the tree after in the ledger's entry of this commit | the coordinating session's reading of the scorer (2026-11-27): the remedy is the tool's own, named by its check; the driver made a remedied run after any default that did not finish or gave no estimate for a scored cell, and its plan read such a run as the entrant's result, so that rule 2 could keep an entrant whose default at L was killed at its cap or stopped at the time limit. Installed after the window's timed part, as ruled (that part ran with C6), between two passes of tier 1: its pass from 08:27:37 (1,414 runs listed under C6) stopped at the stop file written at 08:40:42, its last run ending at 08:44:14, after 32 runs; every run from 08:27:34 to then was made under 0c7dab9 (the tree before). Of the 204 remedied runs made before the install, none followed a default at a cap or the time limit and none was made on the broader condition (made and not used: 0); 76 followed the tool's own check (real 59, scale 4, timed 13) and 128 Palantir's end without a terminal state (104, 4, 20). Rule 2 under C8 leaves out no entrant that C6 kept and moves no further run: at L every default that did not finish either stopped at the tool's own check (its remedy read the same under both) or has no remedy (Slingshot on C5 and B6 and STEMNET on B6 in both arms, over 30 minutes; scRL on B6, its own check). Run dry after the last run had ended, the plan before the merge lists 1,410 runs and the plan after it 1,401: the 9 remedied runs C6 listed after C5's CellRank draws over 30 minutes (deplete GABABL1 draws 0-2, deplete GABABL4 1, keep 0.9 1, 6 and 7, root 3 and 4, all @pca), none of them made | `benchmark/tests/test_remedy_real.py` (21 cases, each also the scorer's decision, C6 deciding 14 of them otherwise; test_final_exception on raw logs), `benchmark/tests/test_real_plan.py` (test_rule1_at_L: a remedy made after a default over the time limit is not the entrant's result; no remedy waited for after a cap; the flows under C8), `benchmark/tests/test_run_real_names.py` (through run_real.sh); the whole suite and the pre-flight on the merged tree (the ledger's entry) | the defaults' records and their logs' final exceptions; Palantir's shares, for an end without an estimate, only once every default had its verdict; no score |
| C9 | 2026-11-28 | `benchmark/stageb/include/dev_clones.py` (new: the references' one reader of the development clones), `benchmark/stageb/include/prepare_dev_clones.py` (a confirmation dataset's table: section 2.6's half by `score.development_half` over the clones not set aside, the other clones beside; the discovery tables as before), `lineageot/run.py` and `cospar/run.py` (their readers through it), `benchmark/scores.py` (`clone_codes`: `clone_composition` takes clone keys; integer labels as given, keys by their sorted order with '' and None as no clone, other types refused), `benchmark/staged/preflight.py` (readers LineageOT and CoSpar: on every snapshot with clones, the clones each is given are the development half by `score.development_half`, none set aside, none a held-out scored clone). The twelve tables (`results/benchmark/confirm/dev_clones/<id>.json`) are written with the installed code after this commit, their counts per dataset in the ledger. This entry's commit (the merge of stage-d-dev-clones at 3e50321); the `benchmark/` tree bd7d7c4345b98cdac6e4b01805add937eb361177 before, the tree after in the ledger's entry of this commit | the two reference runners could not read a confirmation dataset's clones: LineageOT's runner stopped at import (its table of development halves held CellTag's and the culture's only, KeyError) and, given a table, both stopped on `int('A|1')` (the confirmation data's clones are keys, cohort\|label); `scores.clone_composition` read clones as integers too. No run of either reference on confirmation data had been made; the discovery data's readers give what they gave (tested against the code before), and that every score of the discovery data is unchanged is `benchmark/confirm/score_check.py`'s check on the merged tree (12,133 values; the ledger) | `benchmark/tests/test_dev_clones.py` (the table is the scorer's half on the twelve snapshots; the scored cells left unlabelled are the scorer's held-out rows; the discovery readers unchanged; each runner's reader in its own environment), `benchmark/tests/test_scores.py` (keys as their integer labels), `benchmark/tests/test_preflight_references.py` (four faults planted in a table, each found); the pre-flight's readers LineageOT and CoSpar on every snapshot with clones | the snapshots' obs.csv (clone keys, set_aside, scored) and manifests; no run |
| C10 | 2026-11-28 | `benchmark/stageb/include/cellrank/run.py` and `benchmark/stagec/native/cellrank/run.py` (`fate_columns`, each runner's reading of CellRank's fate probabilities): each end's column found by its exact name in the Lineage's names, after the names and the ends are compared as sets (an end without a column, or a column that is no end, stops the run); before, the columns were taken by CellRank's own indexing by name, `fp[list(S.FATES)]`. This entry's commit (the merge of stage-d-cellrank-names at a809bcd); the `benchmark/` tree 8b091e43c7e03557b451a92763acbe8988cd95cd before, the tree after in the ledger's entry of this commit | CellRank's Lineage indexing by name reads a name that holds a comma as a mixture of lineages. B6_12000 is the only input with such names (4 of its 30 ends: 'Granule cells, Glut+', 'Hyp, Gaba+', 'Telencephalon, Glut+', 'Ventral Forebrain, Gaba+++, Glut+'): there `fp[list(ends)]` stops with "Found overlapping keys: ['Granule cells']", and `fp[['Granule cells, Glut+']]` is the sum of the columns of 'Granule cells' and 'Granule cells, Glut+'. B6/cellrank_native_remedy_direct (the window's timed part, 2026-11-28 06:02:19) stopped so after its solve had finished: a fault of our code, not an attempt of the tool. Its record is kept as `cellrank_native_remedy_direct_superseded_c10`; the row is made again alone in the window's further part (deviation 1), and CellRank's native arm on B6 is pending until then. B6's three other CellRank rows stopped inside `compute_fate_probabilities` at the tool's own check, before any reading (the default of each arm, the matched-input arm's remedy), and stand: CellRank keeps names that hold a comma as its own terminal states and fates (the test). No other run read CellRank's output under such a name; no value was read wrong anywhere | `benchmark/tests/test_cellrank_names.py` (a synthetic graph in CellRank's own environment, with a planted signal per end, an offset Sidon sequence so that a mixture is told apart from any single end: with names holding a comma and with B6's 30 end names, each column both runners read is its end's own; the reading before stops with B6's error and gives the mixture above; names without a comma are read exactly as before, in the order given; an end missing or a column extra stops the run); one discovery input (CellTag at L) through both runners before and after this commit, the shares identical bit for bit; the tests that run either runner; score_check.py (the ledger) | B6's manifest (its end names) and the run's log; no share |
| C11 | 2026-11-28 | `benchmark/staged/real_plan.py` (`over_time_sharing`, read by `outcome` and `Plan.run`) and `benchmark/staged/run_real.sh`: a run over its time limit while sharing the machine (its record's verdict 'exceeded ...' and its 'alone' 0, as the wrapper writes it for every run outside a window) is no result yet. The plan lists it, of any entrant in any stage (the rest of tier 1, tier 2, the grid, the media, the mixing ratio), for the window's further part (with --further), beside the runs that need the 32 GiB cap, and rules 1 and 2 take it as not yet known: no remedied run follows it and nothing that depends on it is moved. run_real.sh makes it again in the window (BENCH_WINDOW=1), alone, its record kept beside as an earlier attempt's, and keeps it as made outside the window. After the repeat alone: finished, a finished draw; stopped at the tool's own check, its remedy under rule 1 as C8 reads it, in a slot; over the limit alone, unfinished (a failed draw under section 6.1). This entry's commit (the merge of stage-d-repeat-alone at ea851b0); the `benchmark/` tree 069b9b52b788aedc05b52f6edf77486170b13559 before, the tree after in the ledger's entry of this commit | the driver did not do what section 8.3 says ("A run that exceeds its time limit while sharing the machine is repeated alone before it is called unfinished"): it took such a run's record as made, and its plan listed for the further part only the runs that need the 32 GiB cap. Nine runs were over the limit while sharing, all CellRank's on C5's perturbed inputs (keep 0.9 draws 1, 6 and 7, root 3 and 4, the end cluster's depletion of GABABL1 draws 0 to 2 and of GABABL4 draw 1; seven on E-cores, REPORT_NOTES); they were tabled as failed draws too early, and are pending until repeated alone. Every other run over the limit (the five of the scale part, the four of the timed part) was made alone and is final. Read dry after this commit, the plan lists the same 1,401 runs as before it, and its further list the nine | `benchmark/tests/test_real_plan.py` (test_over_time_while_sharing: listed for the further part, no remedy, the draws of an embedding whose run on all cells is pending neither listed nor moved; a run over its limit alone listed nowhere), `benchmark/tests/test_run_real_names.py` (in the window made again with its record kept beside; outside it, and made alone, already made) | the runs' records (verdict, 'alone'); no share |
| C12 | 2026-11-28 | `benchmark/confirm/mixing.py` (`comparison`): where the scored cells hold one starting population, the record's `population_adds_nothing` is "comparison not informative: one population among the scored cells" and its `informative` false, in place of the rule's reading of the interval; with two populations or more, `informative` true and the reading as before. This entry's commit; the `benchmark/` tree in the ledger's entry of this commit | with one population among the scored cells the reference restricted to it is the reference trained on clones by construction, so the interval is [0, 0] whatever the data, and the code read it as the population adding nothing (C1 at L, deviation 6). Read independently by the coordinating session before the comparison is used again | `benchmark/tests/test_confirm_mixing.py` (test_one_population: one population, difference 0 and [0, 0], recorded as not informative and never as adding nothing; two populations, the rule's boolean) | the comparison's output on C1 (deviation 6); no entrant's run |
| C13 | 2026-11-29 | `benchmark/decide.py`: CLAIM2_FAMILIES = ('wf', 'diffusion'), over which claim2_across checks and reads claim 2's simulations (simulations_condition and _families take the claim's families; claims 1 and 3 stay on FAMILIES = ('wf', 'lineagesim'); FAMILY_NAMES names the diffusion; the docstrings), with `benchmark/confirm/simulations.py` (claim 2's members: Wright-Fisher at s = 0.39 and the diffusion at v = 0.59, seeds 1001-1030, reading 1 below) and stage C's `benchmark/stagec/decide_dryrun.py` (claim 2's development simulations over the same families). On the branch stage-e-claim2-families (470f29f3; read independently on 2026-11-29; with it, the coordinating session's finding F3 under ruling R4 (decide's 'not robust to the snapshot size' over the datasets run at 49,116 cells that are claim 2's datasets at L, section 2.3's point 4 and section 9.2's reference condition there, each with at least three entrants with a value at both sizes for the effect, five of seven not required; beside, whether the label would differ over the eligible datasets alone), decide's part of finding F6 (a dataset that leaves the native arm's means because a fixed median's entrant has no native value, named with that entrant) and ruling R8 (claim 3's fault_found and rerun from the committed record decision.py reads; reading 18); rebased onto stage-e-claim2's 877ed345 with the rulings of the evening after it (reading 3's amendment, the flat entrants, the floor of 10 cells, the two independent readings' tests), head 3f39785b, the `benchmark/` tree d033c0487b4f7348a4e4337d2ca8eec5e9b31e1f there and f3ea41b74259b6f93b74585ffe16ed7ce4f756b2 at that base), not installed: installed once the coordinating session has read it; the `benchmark/` tree 2b8d0885dbdf7ced10b9ac1696144184d55d56ab at its base (stage-e-claim2's 9b84b2b6) and 8ecac115691b5c0555a80a7d40c09dfe1a9ad6d0 at its tip, the trees before and after its install in the ledger's entry then | Section 2.8: "Claim 2 rests on Wright–Fisher and the diffusion. Claims 1 and 3 rest on Wright–Fisher and LineageSim", and LineageSim "cannot serve claim 2". decide.py held one FAMILIES = ('wf', 'lineagesim') for the three claims, so that claim2_across refused the diffusion and read claim 2's D and E from LineageSim. Found by the coordinating session and by stage E's session (2026-11-29). F3: decide took the label over every dataset run at 49,116 cells (`for n in d2`), whatever its reference condition at L | `benchmark/tests/test_decide.py` (claim 2 given LineageSim raises; a failing diffusion family alone blocks "supported"; claims 1 and 3 on FAMILIES), `test_claim2_families_reading.py` (the independent reading's: the diffusion's name, the dry run's families), `test_decision.py`, `test_claim2_simulated.py`; stage C's dry run changes only in claim 2's simulation families' names (every claim 2 seed there undefined, its condition not met either way): results/benchmark/stagec/decision_dryrun.json sha256 ba944973818d848652fd6c53182073c2155d69fe9d5c883ccf88f0ada598648b before, 416c91c04f872514516ba2b3d06f2cdbe47bc5a0967e252d86db09dac1f46391 after C13 and 98c99a137b0b8945c159f4c0ede5f0100fa01219cc0f277d721cc4d563acc407 after F3, F6 and R8 (their keys alone, empty on the development data); `benchmark/tests/test_decide_findings.py` (F3: a dataset run at 49,116 cells without the condition at L not compared, one with four of seven at L compared; F6; R8: a departing entrant without a record gives no verdict, a record naming other entrants refused), failing on the branch's earlier head | the development seeds' D and E in Wright–Fisher, the diffusion and LineageSim, and no confirmation seed (ruling R10) |
| C14 | 2026-11-29 | `benchmark/stagec/score_triplet.py` (`Member.shares`, claim 3's triplets' reader of each member's run): rule 1 as correction C8 reads it, through the confirmation scorer's `score.shares_at` (the remedied run only where the tool's own check stopped the default with the message that names the remedy, or where Palantir's default finished without an estimate for an end; the rows under deviation 7; a record not yet a result refused, finding F1), the member's rows passed in its file numbering. Ruling R5 (one rule 1 everywhere). Every stage E reader of a remedied run now follows C8: score.py's paths (`shares_at` asks `remedy_stands`: the runs at the defaults, the draws, the method's seeds, the depletions, the mixing draws, the media, the grid, the simulated seeds of claims 1 and 2), the triplets' scorer (`shares_at`), simulations.py (the triplets' scores; score.py's claim1_simulated and claim2_simulated), decision.py (the scorer's results only); the drivers' decision to make a remedy (`remedy_real.rule1`, C8) unchanged, and `remedy_needed.py` still makes a simulated member's remedy after any stop (made, and used only where C8 stands). On stage-e-claim2 (47567b03; head 877ed345, the `benchmark/` tree f3ea41b74259b6f93b74585ffe16ed7ce4f756b2), not installed: installed after the coordinating session's reading, before the hidden-level table and before any triplet is scored | the triplets' scorer took the remedy after any stop of the default (`score_perturbed.entrant_run`: not finished, or no estimate for any progenitor read) where the remedy finished, while claim 1's simulated seeds and every real-data reader followed C8 | `benchmark/tests/test_rule1_everywhere.py` (a default failed at another error, or over its time limit alone, its remedy finished: no value now; not yet a result: refused; a member numbered by full_cell), failing before; `test_deviation7.py`'s source checks follow the change. Through `shares_at` the triplets' scorer also
gained (H9, the coordinating session, 2026-11-29): finding F1's refusal of a record not yet a result (not made, over its
limit while sharing, killed below 32 GiB, and by H5 an unreadable 'alone' or cap), the refusal of a finished record
without its start, the guard on folders under the superseded tree, and the dating of shares against the run's start.
On the development triplets' 1,200 records (records and file times only) each of these refuses none; on the
confirmation seeds' 6,335 member records none is over its limit while sharing (question Q: 0 records 'exceeded' with
alone 0, in either set) | from the records alone (`notes/benchmark/checks/stageE_r5_rule1_count_2026-11-29.py`: run_status.json and the logs' final exceptions, no share): among the defaults that did not finish the two readings differ in 0 triplet members (1,780 runs of CellRank or Palantir on the confirmation seeds' 890 members, 240 on the development seeds' 120) and 0 real perturbed runs (1,053 in 530 folders); 11 real perturbed defaults are not yet results (C5's CellRank over its limit while sharing, listed for the window's further part); where the default finished only the shares could tell (179, 240 and 351 such), and on the development triplets, reading their shares, both readers choose the same run in all 240 |
| C15 | 2026-11-29 | `benchmark/confirm/score.py` (`c2_block_text`, read by `Accuracy.score` and `claim2_condition`): each entrant's claim-2 block on the confirmation data (its reading, c_ref, spread ratio and b, the reference's Cov(m̂, y)) takes its intervals from the draws that give D and E, all of the earliest third's clones (seed 0, `claim2_bootstrap`'s draws), an entrant's quantities in a draw over its covered cells among the drawn clones, a draw holding none of them undefined. Finding F4. Stage B's `score_dryrun.c2_block` is left as it is. The floor of 10 covered cells (fewer: no block) is kept; it is in the fixed version (`score_dryrun.c2_block` at e3d4be8, line 212), and neither the protocol nor a deviation names it. On stage-e-claim2 (f8280055; head 877ed345), not installed | stage B's dry run, and the scorer from it, resampled the clones of an entrant's covered cells only, where section 9.2's text draws the earliest third's clones; the two draws are the same for an entrant covering every clone there (the reference among them) | `benchmark/tests/test_claim2_dataset.py` (the block's intervals equal the percentile intervals of claim2_bootstrap's draws; the covered-clone resample differs for an entrant covering part of the clones; the floor), failing before; the scorer check on the discovery data agrees in every group, the intervals of the entrants covering part of the clones not compared (90 values at L, 48 at full size) | on the discovery data, 0 of the 81 rows of stage B's dry-run tables (the culture and CellTag at minima 2, 3 and 5) change their reading under the text's draws (`notes/benchmark/checks/stageE_f4_readings_2026-11-29.py`, each stage B reading recomputed equal to its table first); no confirmation run read |
| C16 | 2026-11-30 | No code changed. C11's sentence "Every other run over the limit (the five of the scale part, the four of the timed part) was made alone and is final" holds for four of the scale part's five: C2/slingshot, C3/stemnet, C3/slingshot and C5/slingshot at 49,116 cells stand, with nothing of ours beside them (no call of this session from 23:56:56 to the part's end, a log watch apart). larry/slingshot at 49,116 cells (26 November, 23:09:25-23:39:26, over its 30-minute limit, its record's 'alone' 1) had this session's tests and short computations beside it from 23:15:11 to 23:39:11, outside the window's slots on cores 16-19 (taskset, nice 10): test_confirm_perturb.py, test_confirm_storage.py, a toy run of run_real.sh, test_real_plan.py, five test files in a scratch tree, Python reads of manifests and a toy debug script. It shared the machine, so it is not yet a result (section 8.3: "repeated alone before it is called unfinished"). larry/moscot at 49,116 cells (23:39:52-00:01:19, finished in 21:27) is a time that section 10 reports, and it was taken beside tests (23:45:48-23:51:12). Both are made again alone in one short window on 30 November (the coordinating session's rulings 1 and 2 of 2026-11-30): the 32 GiB cap, the 30-minute limit, cores 0-7, each earlier folder set aside in place by this ruling (slingshot_run1_superseded, moscot_run1_superseded); the new records are the runs' records, for their times and their shares, neither read before. larry/scrl (23:39:25-23:39:52) stands: beside it only a read, a copy of three small files and the log watch | the session's tests ran beside a window run outside the slots (taskset on cores 16-19), which the record's 'alone' cannot show: the wrapper writes it from the window's slots, and a test holds none. Found by setting this session's tool calls against the window's spans (fact 2 of the further part's end report, 2026-11-30) | the listing of the tool calls against the spans (side-session notes, further_end_2026-11-30/fact2.txt); the window again (commit 736cec3f: results/benchmark/matrix/window_again.tsv, evening.sh's times, test_evening.sh) and its two records | none: larry is the discovery culture; the two records read for their verdict, 'alone' and times only; no share |
| C17 | 2026-11-30 | `benchmark/confirm/simulations.py` (`_time_tier_seeds_only`, read by `claim3_time_tier`): the time tier's table beside claim 3 (R16, reading 25: moscot and Waddington-OT on the calibrated level's triplets of seeds 1001-1010) takes its records on those seeds alone from every triplet, and refuses one evaluated on another seed (a run on all three members there), never leaving it out. This entry's commit is the merge of stage-e-time-tier-seeds at a6ece4fa (543c4b12); the `benchmark/` tree 4395f3ca6c93bca1f7ad3d4367b38022ed6e838b before, 860ee1063040d70e8fe3747f4932c71ae1535923 after | the code did not do what R16 says once the other seeds' triplets carried the time tier's records: score_triplet writes a record of every tool on every triplet (on seeds 1011-1030 moscot and Waddington-OT ran on the base member alone, for the accuracy stage; on 1031-1045 nothing ran them), and claim3_time_tier handed all of them to _over_seeds over 1001-1010, which refuses a seed outside. Found by the scoring's first run (score_all.py simulations, 2026-11-30 19:46) at its step 3, a ValueError at simulations.py:312 in _over_seeds, whose message was not read; the cause found from the code and the scored files' names, before any claim 3 value was seen | `benchmark/tests/test_simulations.py` (test_the_time_tier_reads_its_own_seeds_from_every_triplet: the triplets of 1001-1045 as score_triplet writes them; the table over 1001-1010 equal to the one from those seeds alone; an evaluated record on 1020 refused; without the correction it fails at simulations.py:312) | none: the simulated triplets' file names and the code; no value |
| C18 | 2026-11-30 | `benchmark/confirm/score.py` (`confirmation`, the block for a dataset with replicate strata, REPLICATE_STRATA: C7, Watermelon): the table beside each minimum at the strata that are not the protocol's names the entrants' accuracy there 'entrants'; strata_purity's counts stay beside it, its 'rows' the number of scored rows. Nothing else reads the key. This entry's commit is the merge of stage-e-c7-strata-rows at 8a2514b7 (342b6edd); the `benchmark/` tree 860ee1063040d70e8fe3747f4932c71ae1535923 before, 61ee710f1c97d6c6abaccbdd74ff704c4ab066cf after | a duplicate keyword: the block built dict(strata=..., **strata_purity(ta), rows={entrant: ...}), and strata_purity returns a key 'rows', so dict() raised a TypeError on every confirmation of C7 and of no other dataset; no test ran the block. Found by the scoring's second part (score_all.py confirmation, 2026-11-30 20:04) at C7, a TypeError at score.py:3206 in confirmation, whose message was not read; the cause found from the code. C1-C5 and C8 had been scored; no score file was opened, and decision.py had not run | `benchmark/tests/test_matrix_names_reading.py` (test_c7_beside_strata_table: confirmation() on the toy with replicate strata, at each minimum the strata's names, the counts and 'entrants'; without the correction it fails at score.py:3206 with "dict() got multiple values for keyword argument 'rows'"; beside it, test_tier2_is_scored_to_the_end: the toy at tier 2 run to its end, the time tier not run and run) | none: the code and the driver's line; no value, and no score file opened |

## Readings of silent text, fixed before the values they govern are read (no rule changed)

Where the protocol's text is silent, the coordinating session fixed a reading before any value it governs had been
read; each names the sentence it reads. None changes a rule. Seen of the confirmation data for every reading below:
nothing it governs (no simulated seed of claim 2 from 1001 on, not even its Cov(m̂, y); no real dataset's D or E; no
run of the cytokine experiment or of the mixing ratio's inputs scored).

1. **Claim 2's simulated seeds** (section 2.8 names no seeds for claim 2; section 9.2: "the same quantities"; ruled
   2026-11-29). Seeds 1001 to 1030 in each of its two families (correction C13: Wright–Fisher at s = 0.39, the diffusion
   at v = 0.59), the base members on which every entrant is run "for accuracy on the base member of each seed's
   triplet at the calibrated level (seeds 1001 to 1030)" (section 2.8, "Runs on simulated data"): claim 2's quantities
   are read on one dataset, as accuracy is. Seeds 1031 to 1045 are named for claim 3's triplets alone. Two thirds is
   then 20 of 30. The fewer seeds give the condition less power, so this reading cannot favour the claim.
2. **A seed's D and E** (section 9: "A seed whose Cov(m̂, y) is not above 0 is undefined"; section 9.2: "the same
   quantities"; ruled 2026-11-29). Cov(m̂, y) is taken at the point estimate over the earliest third, with no interval.
   A seed needs five of the seven entrants with a value for both quantities, as a dataset does (section 9); with fewer
   it is undefined, and so is a seed whose D or E is undefined at the point estimate. Each median is taken over the
   entrants with a value for that quantity, as for a dataset (decide.claim2_dataset); there is no bootstrap per seed,
   the seed being the unit. Reasons: "the same quantities"; section 9 defines D and E as the median entrant's with
   their eligibility; claim 1's seeds carry their dataset's minimum too (three, section 9.1); and the condition can
   only block "supported", so the stricter reading cannot favour the claim. Beside the condition, the number of seeds
   per family that the reading without a minimum would define, and whether the condition's outcome would differ.
3. **The known-answer test** (section 9.2: "The shrinkage λ of the reference is known there and is reported
   (known-answer test: λ ≤ 1)"; ruled 2026-11-29). With x the true probability at the scored cells (truth.npz,
   p_true), x = m + h, where m = E[x | state] is not in the files and has no closed form. With section 5.7's centring
   within fates and clone weights over the earliest third, Cov(m̂, x) = Cov(m̂, m), since h is uncorrelated with any
   function of state and the reference of a held-out clone is one. Two exact bounds follow:
   λ_low = Cov(m̂, x)/Var(x) ≤ λ, because Var(m) ≤ Var(x); and λ_up = Var(m̂)/Cov(m̂, x) ≥ λ, because
   Cov(m̂, m)² ≤ Var(m̂)·Var(m) (no assumption on the reference's error). Both are reported per seed and per family
   (mean, t interval), and the test reads: shown (λ_up ≤ 1), contradicted (λ_low > 1), or not shown by the bracket. It
   conditions nothing. Beside it, each entrant's c_ref with x in place of y, Cov(p, x)/Cov(m̂, x), next to its c_ref
   with y, per seed, with the family's mean difference and its interval: "the estimator against a known truth". The
   slope against p_true alone is λ·Var(m)/Var(x), below λ, and "≤ 1" of it would test nothing; p_propensity exists
   only in LineageSim, which is no family of claim 2.

   *Amended 2026-11-29 (the coordinating session, after its reader's point), with the 10 development seeds seen (6 of
   Wright–Fisher, 4 of the diffusion; 5 of them with Cov(m̂, x) not above 0) and no confirmation seed of claim 2 and no
   real D or E.* With m the part of x the state predicts, Cov(m̂, x) = Cov(m̂, m), Var(m) ≤ Var(x) and
   Var(m̂) ≥ λ²·Var(m) = λ·Cov(m̂, m); so at a seed's point estimate: with Cov(m̂, x) > 0, λ_low ≤ λ ≤ λ_up (the bracket
   as recorded); with Cov(m̂, x) < 0 both inequalities turn, λ_up ≤ λ ≤ λ_low < 0; with Cov(m̂, x) = 0, λ = 0. A seed with
   Cov(m̂, x) not above 0 has no bracket for the known-answer test: it is reported as "λ not above 0 at the point
   estimate: the reference does not follow x there", counted and named, with its two numbers and which bound each is.
   Section 5.7's premise is 0 < λ ≤ 1 (c_ref = c/λ ≥ c needs λ > 0), so such a seed shows nothing about λ ≤ 1 in the
   sense the test is for. The all-seeds mean of λ_low is withdrawn (it averaged lower bounds with upper bounds); in its
   place the all-seeds mean of Cov(m̂, x) with its t interval. The summaries of λ_low and λ_up run over the seeds with
   Cov(m̂, x) > 0, with their number out of the family's seeds and the line "conditioned on the sign of Cov(m̂, x), which
   raises both bounds where the true covariance is near 0", their medians beside the means (λ_up has a heavy tail where
   the covariance is small). The family's reading: "shown" where every seed has Cov(m̂, x) > 0 and the upper end of the
   95% t interval of the mean λ_up is at most 1; "contradicted" where every seed has Cov(m̂, x) > 0 and the lower end of
   the 95% t interval of the mean λ_low is above 1 (never on a subset chosen by the sign, which is selected on the noise
   that also moves the bound); otherwise "not shown by the bracket", with the number of seeds without a bracket and the
   conditioned summaries beside. The c_ref difference: per seed the mean over the entrants with a value under both x
   and y, then its mean and 95% t interval over the seeds where both are defined, with their number; beside it, each
   entrant's own mean difference over those seeds, and D with x in place of y next to D on the same seeds and entrants.
   It decides nothing.
4. **The cytokine slope over media whose fates differ** (section 2.5: a pair "is compared over the fates they share";
   ruled 2026-11-29). Each run's row is taken over the shared fates and divided by its sum over them, for every entrant
   alike (rows returned as is included, nothing clipped); a row whose sum there is not positive, or with a value there
   that is not finite, is a cell without an estimate in that pair (the pair's footing, not a correction of the tool's
   output; the stored-rows note stays beside it). A clone's minimum of later cells is counted over the shared fates in
   each medium, as scores.cytokine_slope's n is; each pair prints the clones and cells this leaves beside each medium's
   own count. Section 2.5's rule of 50 stays on each medium alone. Beside, per pair and entrant, marked so: the slope
   pooled over the shared fates without renormalising (shares as stored over each medium's ends, compositions over each
   medium's fates), computed in the score script.
5. **An undefined index in a draw** (section 6.3: "A draw in which it is undefined (no covered scored cell has a
   reference change above 0.01) is reported as undefined and left out of the entrant's mean over draws; an entrant
   with no defined draw has no index there", and its last sentence for a draw whose scale-free change is not defined;
   ruled 2026-11-29). Section 6.1's half rule counts the draws that fail (a run that does not finish, or covers fewer
   than half of the scored cells it keeps). An entrant has a value for a kind where at least half of its draws are left
   by section 6.1 and at least one of those is defined; the mean is over the defined ones, and the number of draws
   defined is printed with it. The same holds for the mixing index, for claim 3's real-data indices and for the
   scale-free change. How R_B treats a condition without an index, and how s_d treats a draw undefined in one
   condition, stay as the code has them until the coordinating session has read them.
6. **The fate of the mixing index** (section 6.3: the fate chosen "over the scored cells"; ruled 2026-11-29). Kept as
   coded: per entrant and draw, over the population's scored cells covered in both runs, clone-weighted, the cells and
   weights of the index's own denominator (as stage C's counts.py chose it). The fate chosen is printed in every draw,
   with the number of draws in which the choice over all scored cells with a reference in the run on all cells would
   differ.
7. **Rows that do not sum to 1 in the mixing reference** (section 6.3's p′_k = p_k·w_k/Σ_j p_j·w_j; deviation 8 for
   the depletion's formula; ruled 2026-11-29). The formula is applied to the values as returned. Beside each index of
   an entrant whose rows are returned as is: the part of the denominator that the row sums alone give (the
   clone-weighted sum of |p_k/Σ_j p_j − p_k| over the index's cells, over the sum of their |p′_k − p_k|, with the
   row-sum range), and the index with the reference that keeps each row's sum, p′_k = p_k·w_k·(Σ_j p_j)/(Σ_j p_j·w_j),
   the same number wherever rows sum to 1, which gives no change with nothing thinned. Neither conditions anything; the
   mixing index is reported apart (section 6.3) with deviation 6's note. The depletion's single-lineage reference is
   not touched: with nothing thinned it gives no change whatever the row's sum.

8. **A grid setting without an estimate on the cells it is scored on** (SETTINGS_GRID.md: "a setting that does not
   finish has no score"; ruling G3, 2026-11-29). A setting whose run gives no estimate for any cell it is scored on
   (on the culture, its development half) has no skill, is tabled so, and cannot be the tuned setting; section 5.4's
   fill does not give it 0. On the discovery data it occurs nowhere (the culture's two halves, CellTag); the three
   confirmation datasets' grid runs are not read.
9. **The grid's minimum** (ruling G4). The grid is scored at the primary minimum only.
10. **The culture's two halves** (ruling G5). On the culture both ranges are printed, from the same runs: over the
   development half, marked as the half the tuned setting was chosen on, and over the other half, with the tuned
   setting's skill there (score.grid_halves).
11. **Ties in the grid** (ruling G6). Exact ties stay (the first in the grid's order, the defaults first); per entrant
   the margin between the tuned setting and the runner-up is printed (on the culture the smallest non-zero margin is
   STEMNET's, 0.0029; Slingshot's SL-1 and SL-2 tie exactly, SL-1 taken).
12. **The grid's rows beside** (ruling G7). Each grid row carries the notes every other as-returned row carries (the
   stored rows zero for every end among the scored cells, the range of the other rows' sums, the near-singular note),
   and StaTOT's rows its own marginal errors from its log; beside, deciding nothing.
13. **A dataset without a variance** (section 7; ruling R2). It is named with the scorer's reason and left out of the
   weighted summary only; the t-test keeps it. The summary's number of datasets is printed beside the test's (and in
   each leave-one-source-out line).
14. **Section 2.3's point 4 on the confirmation data** (ruling R3). Computed at L with the scorer's reference trained
   on clones (the snapshot's principal components), on the analysed clones at the primary minimum: the skill with
   section 5.3's percentile interval, which must lie above 0; beside it, section 9.2's interval of Cov(m̂, y) over the
   earliest third from the same reference. For tier 1b too. The protocol's script for the confirmation data is
   benchmark/confirm/inclusion.py with score.inclusion (benchmark/reference_condition.py reads benchmark/truth.py, which
   holds the discovery data only). It is installed as its own change, named in the ledger, run once per dataset before
   any entrant's score on it is read, and its results entered in the ledger. A dataset that fails is outside every
   verdict and every summary over datasets (claims 1 and 2, claim 3's mean R_B, the weighted summaries, leaving a
   source out); its own estimates are printed beside, named (decision.outside_estimates). No second summary includes it.
15. **The datasets compared at 49,116 cells** (section 9.2's own sentence; ruling R4, with correction C13). Those of
   the three run at 49,116 cells that are claim 2's datasets at L (section 2.3's point 4 and section 9.2's reference
   condition) and have at least three entrants with a value at both sizes for that effect; five of seven is not
   required. Both means are over the datasets compared and the same entrants. Whether the label would differ over the
   eligible datasets alone is printed.
16. **The fates at 49,116 cells** (ruling R6). Each size keeps its own fates. The fates at each size are printed per
   dataset, and beside them D and E at both sizes pooled over the shared fates only (score.claim2_over_fates).
17. **A value at 49,116 cells** (ruling R7). An entrant has a value at 49,116 cells only where Cov(m̂, y) > 0 at the
   point estimate there; a dataset where it is not is not compared. The interval condition at 49,116 cells is printed
   beside, not required.
18. **Claim 3's search for a fault** (section 9.3; ruling R8). fault_found and rerun are set by the coordinating
   session. If an entrant departs in the hidden-level table, the coordinating session is told; the cause is sought by
   section 9.3's definition (a test that fails before and passes after), and the outcome goes into a committed record
   that decision.py reads (notes/benchmark/claim3_check_record.json), named in the ledger. With an entrant departing and
   no such record, the script prints no verdict for claim 3 and says why.
19. **CREST's interval for L and R_B** (section 2.4; ruling R9). The percentile interval over the clones' bootstrap
   with the draws held fixed, labelled so, with s_d, n and √(SE_c² + s_d²/n) beside. No normal interval from three
   draws.
20. **The diffusion beside claims 1 and 3** (section 2.8; ruling R11). One line in the report: claim 1 has no
   diffusion run in the frozen counts; the diffusion stands beside claim 3.
21. **The overlap of the neighbour graph** (section 9.1, beside claim 1; ruling R12). Per space (the principal
   components, the 2-D and the 3-D UMAP) and per 90% draw, against the input on all cells in the same space, over the
   scored cells the draw keeps: of a cell's neighbours in the shared graph on all cells that the draw keeps, the share
   that are its neighbours in the draw's shared graph; weights each clone once (section 5's weights, as the response
   index has them; plain in tier 2); cells with no kept neighbour counted and left out. The same share for the embedding's seed alone (every neighbour
   kept). The graphs as stored with each run's shared inputs; where a draw's inputs no longer hold the graph, the
   coordinating session is told and nothing is built. Printed per dataset, space and draw with the mean over draws;
   it decides nothing. On the discovery data at full size: CellTag 0.938 on the principal components (5 draws), 0.279
   on the 2-D UMAP (5), 0.550 on the 3-D UMAP (1), the 2-D UMAP's seed alone 0.272; the culture 0.851, 0.156, 0.271
   and 0.236.

   *Worded 2026-11-30 (the coordinating session's ruling, after its reading of the heads): the weights read "as for
   the change (each clone once; plain in tier 2)". By section 6.1 the change is a plain mean over the scored cells
   covered in both, and claim 1's compare() is plain; the overlap stays each clone once, section 5's weights as the
   response index has them, as coded and as the discovery values above were made. The words "as for the change" are
   gone from here and from graph_overlap's docstring (stage-e-claim2 0e362f12). No number changes.* A space, or the
   seed alone, that a dataset's list does not name is written as not in the matrix (finding M4, the same reading).
22. **The sampling check on the confirmation data** (section 5.2; ruling R13). A dataset qualifies only where the
   source's own record states that two or more libraries were made from one cell suspension. The coordinating session
   decides per dataset from the table of what is on disk; nothing is computed before, and nothing is downloaded. Seen
   for it (the one reading here that read confirmation data): each dataset's strata per time point, cohort and medium,
   from the cell metadata through benchmark/confirm/meta.py's loaders (no expression, no clone count, no run), sent to
   the coordinating session on 2026-11-29; no source's own sentence on one cell suspension is on disk for these
   datasets.
23. **Claim 3's R_B beside** (section 6.3; ruling R14, amended). R_B stays as coded: the mean over all conditions, and
   no R_B for an entrant with a condition without an index. Beside it, per entrant and dataset, the mean over the
   conditions that have an index, with their number, and which condition lacks one and why. s_d as coded; n is the
   number of per-draw means that enter. The mean |index| beside follows the same conditions and draws as R_B.
24. **The stability medians** (section 6.1; ruling R15). The medians stay over every entrant with a value. Beside each
   median of the scale-free change, the same median over the entrants whose spread on all cells is at least 0.01, the
   flat ones named.
25. **The time tier on the triplets** (section 2.8; ruling R16). moscot and Waddington-OT on the triplets, seeds 1001
   to 1010 at the calibrated level: R_P and R_B per family through the entrants' own functions, in a table beside
   claim 3; a test checks they cannot enter E.
26. **The known-answer test** (reading 3 and its amendment; the coordinating session's answer (b), 2026-11-29). No
   oracle reader. The test is reported as the bracket gives it, "not shown by the bracket" where so, with the number of
   seeds without a bracket and why (Cov(m̂, x) not above 0: λ not above 0 there).
27. **R_P over the cytokine experiment's pairs** (section 9.3; ruled 2026-11-29 in R14's form). The pairs are the
   dataset's: every pair of the media that meet the minimum (three at L, from the full cocktail, G-CSF and M-CSF). An
   entrant's R_P is the mean over all of them, and an entrant without a slope on one of them has no R_P, so that every
   entrant's R_P is over the same pairs. Beside, per entrant: the mean over the pairs with a slope, their number, and
   which pair lacks one and why (no run with an estimate in a medium, rule 2; or the corrected denominator not above
   0, with the uncorrected slope). A pair without a slope for every entrant is said in one line, the beside means then
   being what the table shows.
28. **No flatness floor in claim 2** (section 9.2; ruled 2026-11-29). Section 9.2 names claim 2's entrants by coverage
   alone, and section 6.1's floor of 0.01 is claim 1's (as in R15): a flat output in the earliest third is c = 0, which
   is "later" by the claim's own wording, and the rule is not changed after the freeze and after the development seeds.
   Beside, deciding nothing, wherever D and E are printed (each real dataset in both arms and at both sizes, each
   simulated seed, the families' condition): the entrants entering the median whose shares are flat by section 6.1's
   own measure (spread on all cells below 0.01), named, with their spread ratio in the earliest third; D and E over the
   remaining entrants, with their number, whatever it is (five of seven is not asked of this line); and per family the
   number of defined seeds whose D and E both lie in the claim's direction with the flat entrants left out, next to the
   number as frozen. What was seen when this was chosen is under "What was known of claim 2's simulations" below. At
   49,116 cells the line follows the comparison (point 3, ruled the same evening): per effect over the entrants with a
   value at both sizes, each size by its own run (the spread of the run on all cells, over its covered scored cells),
   the entrants among them flat at L and those flat at 49,116 named, and D or E at each size without the entrants flat
   at that size, with their number; it is computed where the comparison's entrants are known (decide's comparison at
   49,116 cells) and printed beside the comparison's D and E. The line over the entrants with a value at 49,116 cells
   alone, which the branch first drew, is gone (stage-e-claim2-families, 2026-11-30, not installed).
29. **Claim 1's half rule** (section 9.1; confirmed 2026-11-29). decide.claim1_dataset counts any draw without a paired
   ratio against its half rule, as section 9.1 says for claim 1; reading 5 (draws undefined left out of the half rule)
   does not apply to claim 1's L.
30. **The floor of 10 covered cells in claim 2** (section 9.2: an entrant's "coverage at least 50%"; ruled 2026-11-29).
   The floor stays as the fixed version has it (score_dryrun.c2_block at e3d4be8, line 212: fewer than 10 covered cells
   in the earliest third, no block); the text is silent and the frozen code chose. Beside, per dataset (both arms, both
   sizes), per simulated seed and per entrant, the entrants that the floor, and not the coverage, leaves out are printed.
31. **Records that are not yet results** (ruled 2026-11-29). One function decides both the scorer's refusal (finding F1)
   and this pass: score.result_yet over every record the scorer will read (verdict, 'alone' and cap only; no share, no
   score; score.records_not_yet), and over the window's further part's rows by name, each of which must have a record
   that is a result (a row without a folder is "not made"). A pass over the folders that exist cannot see a run never
   made, so until H1's list of the runs the matrix names is in, its count is "records that are not yet results", not
   "the matrix is complete"; the full statement comes with H1, over every row the matrix names. It goes in the morning
   report after the further part's rows, in those words. Tonight before the window it read 10,811 records and refused
   20, every one a row of the further part (each over its time limit while sharing the machine); by name, all 21 rows
   are not yet results, the 21st (B6's CellRank native remedy) not made, with no folder (its earlier record set aside by
   correction C10). H1's list is written (stage-e-claim2, 2026-11-30, not installed): score.runs_not_made names each run
   the matrix names on a dataset without a folder; the full statement waits for its install.
32. **The sampling check on the confirmation data, per dataset** (section 5.2; the coordinating session's decision of
   2026-11-29, from the sources' own records: GEO sample fields and the papers' methods, read by it; no file
   downloaded). Nothing of piece 17 is computed before this is written, read and installed. The functions are
   benchmark/checks/sampling_check.py's; the ratio is reported with the number of groups, libraries and cells it rests on
   and scales nothing on the confirmation data (section 5.2's sensitivity analysis is the culture's).

   | Dataset | Decision | Why (the source's own record) |
   |---|---|---|
   | B1 (Rodriguez-Fraticelli et al. 2020, GSE134242) | qualifies | the GEO extract protocol: after inDrop encapsulation each sample's libraries were split into equal parts of about 2,000 to 3,000 cells; each recipient's labelled LT-HSCs one sample, its remaining cKit cells one pooled "KIT" sample. The group is (mouse, HSC or Kit) as the library names give it; the replicate libraries are the numbered ones within a group; never across mice or across HSC and Kit. The number of libraries per group is printed as the metadata has them (GEO lists five KIT libraries for one recipient where the metadata has 1992_Kit1 to 3: printed, nothing changed) |
   | C3 | does not qualify | d5r1 and d5r2 are two cultures, split and replated at 60 hours (the paper's methods); the lanes within each are not in the metadata on disk. Their difference is the divergence of sister cells, reported beside as section 5.2 has it for the culture's wells: C3 is the one confirmation dataset where it is computed |
   | B9 | does not qualify | each 10x run is one region of one brain (GEO's region field) |
   | C7 | does not qualify | the replicates are two experiments and high, med and low are sort gates; no divergence is computed for it |
   | C4, C5, B6, B11 | do not qualify | one stratum per group |
   | C8 | does not qualify | the strata are GFP gates |
   | B2 | does not qualify | the strata are tissues |
   | C1, C2 (Weinreb et al. 2020, GSE140802) | not decided, not computed | the GEO sample descriptions do not say how a sample became its numbered libraries, and the supplementary methods that would (the paper's table 1 points to their section 3.2) could not be reached. The report says the source's statement was not available. If the author supplies that section, the groups are decided from its text alone (in C1 never across mice and never across the sorted fractions IV4_Ebm, IV4_Esp, IV4_Mo, IV4_Neu), and the check is then labelled with the date it was added. The check changes no rule (section 5.2), so nothing waits on it |

The coordinating session's reading of d158b8c1 and 96670ede (2026-11-29, evening; an independent reader on git objects
and synthetic inputs), taken into stage-e-claim2 with a test that fails first, none installed: H2, a remedy that rule 1
makes stand whose run has no folder is not a result yet (refused, never the entrant out of every median as "no
run"); H4, a tool with a grid setting not yet its result has no range and no tuned margin printed, with the reason;
H5, an 'exceeded' record's 'alone' as the wrapper writes it (0 or 1, a number or a string), anything else unreadable
and refused, and by the same rule a kill at the memory limit without a readable cap (agreed by the coordinating session)
(stage B's records without the fields are the scorer check's expectation by name, as are the 15 CellRank remedies
stage B never made where CellRank stopped at its own check); H6, the attempts and set-aside runs matched by the drivers'
exact naming, so that a fate's name holding '_run' keeps its tag; H7, a dataset outside every verdict keeps its R_P and
mixing index, printed beside and named; H8, the decision reads section 2.3's point 4 from its ledgered record and stops
where the scorer's recomputation differs; H9, in correction C14 above. H3 was the rulings of 19:3x (readings 3's
amendment, 27 and 28), in the branches since. H1 (a run the matrix names with no folder is "not made", one the matrix
does not name "not in the matrix"; the scorer's own list of the matrix's runs, kept equal to the drivers' plan by a
test) is on stage-e-claim2 since 2026-11-30, not installed, with guard 1 (each confirmation path of the scorer refuses
in a process that imported the scorer check, which sets stage B's expected refusals and looser attempt pattern) and
guard 2 (the decision's own entry refuses without the ledgered inclusion records). Writing H1 found two more things:
the old loop over the perturbed runs read every folder under real/<id>/ but snapshot and mix_, so C2's media's runs,
which real_plan.media writes under real/C2/medium_<medium>/, would have stopped confirmation('C2') at parse_tag (not a
perturbation the scorer reads); and test_grid_scores imported the scorer check part-way through the suite, so every
later test ran with stage B's attempt pattern (the test now restores both settings). Two independent readings with planted faults were
taken in the same evening (of d158b8c1 and 96670ede: 78 faults, 42 real gaps; of the 19:30 changes: 61 faults, 37
missed); their suggested tests are adopted on the branches and catch every surviving fault; neither found a bug that
changes a result.

The coordinating session's findings on stage E's code (its reading of ef0be37a, 2026-11-29), taken into the branches
with a test that fails first, none installed: F1, a run's record that is not yet a result (section 8.3: not made;
over its time limit while sharing the machine, 'alone' 0 as a number or a string; killed at a cap below 32 GiB) is
refused by the scorer with an error naming the run in every path, one test of "a result yet" shared with the grid
(score.result_yet); on the discovery data one stage B record is such (the culture's keep_0.9_0 Waddington-OT run,
killed by an out-of-memory kill below its cap), which stage B read as no finished run: the exception lives in the
scorer check, which expects that refusal by the run's name and compares it with stage B's "no finished run"; F2, draws_value under reading
5 with the reader's two cases, claim 1's L keeping section 9.1's rule; F5, the transfer reference's premise
checked, the response not recomputed (amended by the coordinating session the same evening: the premise is section
6.4's own, "the scored cells and their expression are unchanged"; the reference reads a depleted input's cells' rows of
the source over the snapshot's genes, so which genes the depleted input stores is no part of it: "holds" where every
scored cell is kept, the source is the same, every value stored in both inputs for the scored cells is equal, as
stored or up to each input's total, and every scored cell has a non-zero compared value; "not shown" where the first
three hold and some scored cell has none, or no gene is shared; "fails" where a scored cell is not kept, the source
differs or a value differs; the snapshot's genes the input does not store printed as a fact, the reference reading
them from the source's row of the same cell. Seen when it was amended: the discovery data's 17 depletions, 30 to 197
of the snapshot's 2,000 genes not stored on each input, every shared value equal; under the amended check all 17
hold. The first version, which asked every snapshot gene to be stored, had them all "not shown"); F6, claim 2's
native arm is decide's "not run" where no native run's record exists, and a dataset that leaves the pipeline means
because a fixed median's entrant has no native value is named with that entrant; and claim 3's coincidence of a branch
with its end cluster's draw is read once per condition, from the snapshot and every draw's record, the scorer stopping
where they disagree. F3 and F4 are corrections C13 and C15.

## What was known of claim 2's simulations before its confirmation seeds were read (2026-11-29)

Not a deviation: the record, made before any of claim 2's confirmation seeds (1001 on) was read in any family and
before any real dataset's D or E was read, of what the development seeds showed and of the coordinating session's
decision to change nothing. The frozen rule stays: if the simulations' condition fails, claim 2 gets "no verdict" with
that reason and enters Holm's procedure with p = 1. Development members only (results/benchmark/sims; stage C's
development triplets' runs), at the calibrated level (Wright–Fisher s = 0.39, seeds 0 to 5; the diffusion v = 0.59,
seeds 0 to 3).

Table 1, the reference trained on clones and the truth alone (no entrant's shares): the earliest third by each
member's pseudotime; section 5.7's centring within fates and clone weights; the skill 1 less the mean score over the
floor's by clone, section 5.2's correction pooled.

| Seed | Scored clones | Earliest third's clones (later cells each, mean) | Cov(m̂, y) earliest third | Cov(m̂, x) earliest third | sd(x) earliest third / all | Skill, all / earliest third | Defined |
|---|---|---|---|---|---|---|---|
| Wright–Fisher 0 | 151 | 51 (3.1) | −0.0020 | −0.0003 | 0.034 / 0.465 | 0.066 / −0.033 | no |
| Wright–Fisher 1 | 172 | 58 (4.0) | −0.0076 | +0.0004 | 0.037 / 0.459 | 0.026 / −0.106 | no |
| Wright–Fisher 2 | 173 | 58 (3.2) | −0.0083 | +0.0000 | 0.045 / 0.461 | −0.038 / −0.164 | no |
| Wright–Fisher 3 | 186 | 62 (3.5) | −0.0042 | −0.0005 | 0.053 / 0.427 | 0.036 / −0.124 | no |
| Wright–Fisher 4 | 154 | 52 (3.5) | +0.0071 | −0.0003 | 0.020 / 0.447 | 0.060 / 0.081 | yes |
| Wright–Fisher 5 | 171 | 57 (3.6) | −0.0046 | −0.0007 | 0.068 / 0.462 | 0.111 / −0.087 | no |
| diffusion 0 | 143 | 48 (2.3) | +0.0061 | +0.0042 | 0.089 / 0.413 | 0.226 / −0.002 | yes |
| diffusion 1 | 128 | 43 (2.5) | +0.0086 | +0.0056 | 0.090 / 0.417 | 0.241 / −0.004 | yes |
| diffusion 2 | 137 | 46 (2.2) | −0.0203 | −0.0001 | 0.113 / 0.449 | 0.354 / −0.202 | no |
| diffusion 3 | 146 | 49 (2.3) | −0.0261 | +0.0002 | 0.075 / 0.421 | 0.204 / −0.227 | no |

Table 2, the entrants on the diffusion's defined development seeds (score.claim2_simulated, five of seven): seed 0,
D −0.999 and E −1.245; seed 1, D +0.108 and E +0.281. Wright–Fisher's one defined seed (4) has D 1.000 from three
entrants flat there (CellRank, Palantir and scRL, spread ratio 0.0000 on every Wright–Fisher development seed).

The cause per family. Wright–Fisher: the earliest third is flat by construction (sd of the true probability 0.020 to
0.068 there against 0.43 to 0.47 over all the scored cells), so Cov(m̂, y) there is about 0 (−0.008 to +0.007) and 1
of 6 seeds is defined. The diffusion: the reference has no skill over the earliest third (−0.23 to −0.002) on 43 to 49
of its clones with about 2.3 later cells each, though its skill over all the scored cells is 0.20 to 0.35; 2 of 4
seeds are defined. Both below two thirds. The sizes: 128 to 186 scored clones per development seed, against about
1,000 at calibration. The bracket of reading 3 shows λ ≤ 1 in neither family.

Wright–Fisher's one defined development seed (r4) has Cov(m̂, x) < 0, and its D of 1.000 comes from three entrants
whose shares are flat there (CellRank, Palantir and scRL, spread ratio 0.000 on every Wright–Fisher development seed).
The choice to add no flatness floor to claim 2 (reading 28) was made with that seen and nothing else; the beside lines
of reading 28 print D and E without the flat entrants wherever D and E are printed.

The coordinating session decided (2026-11-29) to change nothing: no further simulation is designed, and claim 2's
special hold ends while the general rule remains (no entrant's score is read before the matrix is complete and the
pieces are installed after its reading). The decision was made with no confirmation seed of claim 2 read and no real
D or E read. Beside the condition, on the confirmation seeds and conditioning nothing, the scorer prints per family
and seed table 1's columns (over the earliest third and over all) with each family's means; the higher level's members
stay beside.

## New code that implements the protocol (no rule changed)

Not deviations; listed so that the list shows every change to the `benchmark/` tree after it was fixed. Each was
committed and named in the ledger before its first use: the stage D simulation driver (2d588ae); the confirmation
loader (006dfbf; section 2.5's rule above in its storage part); the real-data run driver, the rule-1 decision on real
data, the run list of the window's part at 49,116 cells, the evening script with its stop file, and the run counter
(9c629b6); the stop file in the simulation driver and its calibrated stage (696128c); the 3-D UMAP as a space of
claim 1's simulated inputs and the five inputs per seed (`benchmark/sims/layout.py`, `claim1_inputs.py`, with
`benchmark/staged/remedy_input.py`; the coordinating session's confirmation of 2026-11-26), and the simulation driver's
accuracy and claim 1 stages, each before its first use; the perturbed snapshots of the tier-1 confirmation datasets
and of C7 (`benchmark/confirm/perturb.py`, which follows `benchmark/stageb/data/prepare.py`'s steps and draws on a
snapshot at L; the loader's hook in `benchmark/confirm/inputs.py` that hands on a subset of a snapshot's cells brought
to one total among themselves, the snapshot's own build unchanged; and `benchmark/staged/build_perturbed.sh`), before
the first build; the perturbed runs on real data outside the window (`benchmark/staged/real_plan.py` and
`benchmark/staged/real.sh`, with deviation 4 above), before their first run; the native arm's reader of a confirmation
snapshot (`shared.full_expression`, committed with C3), before the first native run; the native pipelines and the
methods' own seeds in the real-data run driver (`benchmark/staged/run_real.sh` with `remedy_real.py`; the record of
the inputs an export came from in `benchmark/stagec/native/export_genes.py`), before the first native or seeded run; the scorer of the confirmation data (`benchmark/confirm/score.py`, with its check on the
discovery data, `score_check.py`, and each cell's stratum of section 14 in `benchmark/confirm/meta.py`), before it
reads any run of the confirmation data; section 6.3's comparison before the mixing ratio's runs (`benchmark/confirm/mixing.py`), before
it reads the in vivo experiment; the settings grid (`real_plan.py`'s grid and `real.sh grid`; each runner's selection
of a setting, BENCH_SETTING, through `benchmark/stageb/include/shared.py` and `settings.R`, at the defaults the calls
each runner made before; `benchmark/stageb/cap_for.py`'s model of a setting's run, its tool's, no other run's cap
changed) and the cytokine experiment's five media in the run driver (`real_plan.py`'s media and `real.sh media`),
merged with correction C8 (its commit), before their first run. Stage E, installed on 2026-11-30 after the
coordinating session's readings and before any entrant's score on the confirmation data is read: section 2.3's point 4
on the confirmation data (`benchmark/confirm/inclusion.py`, reading 14) as its own change (b440dfd1); the merge of
stage-e-claim2 at ce505b53 (052f1789; the `benchmark/` tree e4a26e797ae848e3f1d9b2ad9af1b03fb21ec7a7 before,
efcbfdc6cd1e1d9043285a2e51917c5557c58090 after): the confirmation scorer's claims, the simulations' summaries
(`benchmark/confirm/simulations.py`) and the decision (`benchmark/confirm/decision.py`, `benchmark/decide.py`), with H1,
guards 1 and 2, K1-K6 and M1-M4; inclusion run once on the 12 datasets with clones (51f4af41, its results in the
ledger); the merge of stage-e-claim2-families at 84a7b419 (77cbc89c; efcbfdc6cd1e1d9043285a2e51917c5557c58090 before,
81e3536d5801b7078f7313a4cb91b9fa0bdc78e2 after): claim 2's simulation families (correction C13) and point 3. The
scoring's three pieces, in the coordinating session's order of 2026-11-30 (the simulations and claim 3's check before
the confirmation data): the driver (`benchmark/staged/score_all.py`: its two parts, the stop for R8's record between
them, and a failure shown by its class and place, never by an entrant's value), `sims.sh scores` (claim 3's
calibrated-stage triplets scored, their tables to a log only) and the printer of claim 3's check at the hidden level
(`benchmark/confirm/claim3_check.py`), committed with their tests (`benchmark/tests/test_score_all.py`) before their
first run.

## Written after the first reading of the confirmation results (2026-11-30 20:20:07)

The first reading is decision.py's printout (the ledger's line of 3e79b599). Each change below was made after it, and
is dated after it as section 11 asks. Seen of the confirmation data when each was made: the first reading (the three
verdicts, their reasons and their labels) and the coordinating session's own verification of the three verdicts.

| # | Date | Change | What it changes |
|---|---|---|---|
| A1 | 2026-11-30 | Piece 17: section 5.2's sampling check and the divergence of sister cells on the confirmation data (`benchmark/confirm/sampling.py`, with `benchmark/tests/test_sampling_confirm.py`), under ruling R13 as the coordinating session fixed it (2026-11-29; reading 22). B1's replicate libraries are compared only within a (mouse, HSC or Kit) group as the library names give it, never across mice or across HSC and Kit, and each group's libraries are printed as the metadata has them, with the note that GEO lists five KIT libraries for recipient 1992 where the metadata has 1992_Kit1 to 1992_Kit3. C3's divergence of sister cells is computed between its two day-5 cultures, d5r1 and d5r2, alone. The statistics are `benchmark/checks/sampling_check.py`'s; the clones set aside (section 2.6) enter no instance; guard 1 is called; one line names each dataset that does not qualify, C1 is moot (outside every verdict) and C2 stays undecided. Read and accepted by the coordinating session (2026-11-30); the merge of stage-e-piece17 at 36b44dcb (a570e19a), the `benchmark/` tree 61ee710f1c97d6c6abaccbdd74ff704c4ab066cf before, 61483e6e9bcf2bb0fc60477b3444ab8407721463 after | No rule and no verdict (section 5.2: the ratio "is reported without changing any rule"). Nothing scales the correction on the confirmation data; 5.2's sensitivity analysis stays the culture's. B1 is outside every verdict (section 2.3, point 4 not met, its inclusion record), and its check is printed as such |
| A2 | 2026-11-30 | Section 13's order for the code that builds the tables ("run on the discovery data first, and committed and named in the ledger before its first run on confirmation data") can no longer be met as written: the first reading came from decision.py's printout and the JSON files, before the tables' code existed. In its place, by the coordinating session's ruling of 2026-11-30: (a) no table selects by value; rows follow a fixed order (the protocol's dataset order, the entrants in ENTRANTS' order, the reference and the floor beside), and the rounding is fixed in the code before its first run on the confirmation data (three significant digits; a p-value below 0.001 in two-digit scientific form); (b) the code is run first on development data, stage C's `decision_dryrun.json` for the decision's and the claims' tables and the confirmation-format output of the tests' toy datasets for the per-dataset tables, and those outputs are committed and named in the ledger before its first run on the confirmation data; (c) a test that every number it prints is a value in decision.json or a scores/<id>.json, or the fixed rounding of one; (d) a test that each entrant and dataset in those files appears in every table it belongs to | No analysis, rule or verdict: the tables compute no new number. Which tables go in the main text and which in the supplement is the author's |
| A3 | 2026-11-30 | Text only: the PENDING words in docstrings say what was since ruled (`benchmark/confirm/decision.py`'s and `benchmark/confirm/score_check.py`'s docstrings, score_check.py's one markdown label 'by ruling R3 (inclusion.py)', and the docstrings of `benchmark/tests/test_claim2_families_reading.py`, `test_claim2_simulated_reading.py` and `test_inclusion.py`). Read and accepted by the coordinating session (2026-11-30); the merge of stage-e-pending-words at a4120b19 (6298fc20), the `benchmark/` tree 61483e6e9bcf2bb0fc60477b3444ab8407721463 before, b0a653770894d6a261fa85d9c7c2b9ff0af3ffed after | No rule, no number and no computation: docstrings and one printed label of the scorer check on the discovery data |
| A4 | 2026-11-30 | Text only: piece 17's note on recipient 1992's Kit libraries is dropped (`benchmark/confirm/sampling.py`: GEO_NOTES and the two lines that printed it; `benchmark/tests/test_sampling_confirm.py`: the toy holds 1992's five Kit libraries and the test asserts that no note is printed). The note said that the metadata has 1992_Kit1 to 1992_Kit3; the metadata has five (1992_Kit1 to 1992_Kit5), as GEO does, and the run of 5eb994f4 printed the five beside the note. Its cause is the coordinating session's misreading of a cut list: the R13 table of 2026-11-29 counted 8 libraries for recipient 1992 (3 HSC, 5 Kit) and cut its list after six names. By the coordinating session's word of 2026-11-30; commit 0e0f7ce6, the `benchmark/` tree b0a653770894d6a261fa85d9c7c2b9ff0af3ffed before, 464d0602119be22b1917a793bf86a3f5dd96f368 after | No value, no rule and no verdict: the note entered no computation. sampling.py runs once more; the first run's record (5eb994f4) stands beside, with the ledger's statement of the contradiction |
| A5 | 2026-11-30 | The tables' renderer: `benchmark/confirm/tables.py` (the report's tables of section 10 from decision.json, scores/<id>.json and sampling_check.json alone, every printed cell naming its file and place; no table selects by value; the fixed order and rounding), `benchmark/confirm/tables_dev.py` (its development data and its outputs on them, results/benchmark/confirm/tables_dev) and `benchmark/tests/test_tables.py`, by the ruling that replaces section 13's order (A2). Read and accepted by the coordinating session (2026-11-30); the merge of stage-e-tables at 9224e869 (9334a141), the `benchmark/` tree 464d0602119be22b1917a793bf86a3f5dd96f368 before, 4b41171dc2915cd48591d1930af85a5a6b1e7933 after | No rule, no verdict and no number: it computes no new number (a test checks each printed number against the files). Not run on the confirmation data |
| A6 | 2026-11-30 | Cost and the tools that did not enter, by the coordinating session's design of 2026-11-30: `benchmark/confirm/cost.py` (each timed run's verdict, elapsed time, the scope's peak memory, cap and 'alone' copied from its record, with its entrant and its snapshot's cells from the manifest: the runs H1's list names in staged/timed/<id>/, the timed part at L made alone, and in staged/scale/<id>/, the runs at 49,116 cells, whose verdict is named as the entrant's scaling result; records a ruling set aside never read; tier 2 and the other runs, in shared slots, not timed) with `benchmark/tests/test_cost.py`; `notes/benchmark/TOOLS_NOT_ENTERED.tsv` (T14's source: each tool, the stage at which it stopped, the reason and the source lines; text); the renderer's T13 (cost.json, a fourth source), T13b (each tool's row of the entrant table, notes/benchmark/A1_ENTRANTS.md, as text), T13c and T14, and the additions to T1 (section 2.4's list, the left-out dataset's reason) and T2 (each entrant's kind of extra input, section 10; T2g, T2b, T2c). The merge of stage-e-a6 at b25d3131 (a4b45f26), the `benchmark/` tree 4b41171dc2915cd48591d1930af85a5a6b1e7933 before, 0a04f52eb39b37bd2a98f68be59469d660f3bf05 after | No rule, no verdict and no number: cost.py and the renderer copy values; the text sources are printed as text |
| A7 | 2026-11-30 | The check of a rendered folder (`benchmark/tests/test_tables.py`, check_order): it read the rows of cost.json's own notes in T13c, whose dataset id is empty, as a dataset named '', and so asked them to follow the protocol's datasets; it now orders a table's dataset rows only. Found by its first run on the confirmation tables (2026-11-30 23:08:28), which failed at that check alone (the copy test by place and by number, the ids, completeness and coverage had passed); on the development data every name lies outside the protocol's list, so it did not show | No table, no value and no output: the test alone; the tables rendered at 23:08:19 are unchanged |
| A8 | 2026-11-30 | The cost table reads the run records directly, by the coordinating session's word of 2026-11-30 (its reading of 7bf0ba6b): T13 prints each run's run_status.json copied whole, with its snapshot's cells from the manifest, which replaces the separate cost.json of A6 (`benchmark/confirm/cost.py`, `benchmark/tests/test_cost.py` and results/benchmark/confirm/cost.json withdrawn; cost.py's run stays in the ledger). At L each dataset's runs at the defaults (H1's list) and every other scored run with a record of its own; at 49,116 cells the runs H1's list names on C2, C3 and C5, and the culture's (results/benchmark/staged/scale/larry, section 2.7's fourth dataset), its earlier attempts set aside by rulings 1 and 2 of 2026-11-30 left out as not_a_run does and named under the table with why. Its notes: only the timed part at L and the 49,116-cell runs were made alone; a row with 'alone' 0 is printed as it is, its time not a cost comparable with the others. T13b gains each tool's environment as its driver calls it and its lock files. The merge of stage-e-a8 at 3762492c (3b448c7f), the `benchmark/` tree a095017d8a8ab78fcd0829f8ec3129f3b5142a45 before, 94d8190e14b242e3e052903050d96e0608dfb309 after | No rule, no verdict and no number: values copied; the first render's tables (c13bd0ee) stay in the record |
| A9 | 2026-11-30 | The tables' layout, by the coordinating session's word of 2026-11-30: each nested block on rows of its own (benchmark/confirm/tables.py's explode): its own values on one row, each dict below it and each item of a list of dicts or of lists on rows of their own, records keyed by data (datasets, entrants, families, draws, conditions) with their key as the row's item, and a map of values keyed by data one row per key; in T4g, T6, T8, T9, T9b-T9d, T10 and T13c (T4g and T13c gain an 'item' id). The merge of stage-e-a9 at c7b3ca58 (1d2a57fa), the `benchmark/` tree 94d8190e14b242e3e052903050d96e0608dfb309 before, ed0a7367ddb1e0b765537475ead90331c06aedb6 after | No rule, no verdict and no number: the same cells, each with its file and place; no value moves a row (the test that moves every value). The second render's tables (0a380c43) stay in the record |
| A10 | 2026-11-30 | The long tables in their TSVs only, by the coordinating session's word of 2026-11-30: T6, T8, T9c and T10, and any other table of more than 500 rows (benchmark/confirm/tables.py's MD_MAX_ROWS), are named in tables.md with their file, rows and columns and not printed there, as T4 and T5b are. The merge of stage-e-a10 at da8c7f3d (be88541f), the `benchmark/` tree ed0a7367ddb1e0b765537475ead90331c06aedb6 before, f0d8e303b097962ec41540c6442a2f1a8838bae7 after | No rule, no verdict and no cell: tables.md's layout alone; every TSV and the provenance unchanged |
| A11 | 2026-12-01 | The decision's own rows printed in tables.md, by the coordinating session's word of 2026-12-01: the estimates of each dataset outside every verdict move from T9 to T9e, and claim 3's real-data estimates per entrant (claim3_real's entrants) from T9d to T9f, both TSV only; T9 keeps each claim's verdict, reason and labels, the datasets of each claim and CREST's line. The merge of stage-e-a11 at 1e925736 (7a564419), the `benchmark/` tree f0d8e303b097962ec41540c6442a2f1a8838bae7 before, b4161876d890eed5b3296a94d732e55939c9fd45 after | No rule, no verdict and no number: the same cells, moved between tables |
| A12 | 2026-12-01 | The report's figures, by the coordinating session's design of 2026-12-01, under the tables' rules: `benchmark/confirm/plots.py` plots F1 (accuracy), F2 (claim 1, with each dataset's L interval as its scores hold it: the clones' bootstrap, draws held fixed, ruling R9's form), F3 (claim 2), F4 (claim 3), F5 (stability) and F6 (cost) from decision.json, scores/<id>.json, simulations.json and the run records alone; every plotted value copied (F6's elapsed text plotted in seconds, the one conversion, tested), each figure's provenance beside it, the protocol's reference lines named as definitions; no selection by value, the fixed order; the validated palette's first three slots; `benchmark/confirm/plots_dev.py` with its development outputs and `benchmark/tests/test_plots.py`. Read and accepted by the coordinating session (2026-12-01); the merge of stage-e-figures at 25b25c60 (b6d969bb), the `benchmark/` tree b4161876d890eed5b3296a94d732e55939c9fd45 before, 8c42f9b69dca38923da348f837799324dbcb80e8 after | No rule, no verdict and no number: values copied into figures. Written after the first reading |
| A13 | 2026-12-01 | Corrections to the figures after the first plot of the confirmation data (70c17239), from this session's viewing and the coordinating session's reading of 2026-12-01, folded in before the install. (1) F1 grouped tier 1b's B1, B2, B6, B9 and B11 with the datasets in the verdicts, because the decision lists only tier 1's outside every verdict; this was a fault. F1 now groups its panels by the decision's list and each dataset's scores (tier): the datasets in the verdicts, Watermelon beside, those the decision lists outside, then tier 1b, on which no claim's verdict rests (section 2.2). Each title names section 2.3's point 4 where the scores record it as not met, and each group's panels share a y-axis of their own. (2) F2 draws its paired ratios on a log axis (section 9.1 takes their log). In the per-draw panels, as in the top one, a dataset on which no verdict rests is drawn open, with its words beneath its name (C1 outside every verdict; C5 and T2 not eligible; C7 beside). A run whose spread is below 0.01 in a space is named 'flat spread', its spreads copied (Palantir on C7, whose ratios near 10^4 come from it). The top panel's note says that tier 2 has no clones, so no interval (variance s_d^2 / n), and that its draws stand alone. (3) F3 draws C8 (not eligible: the reference condition does not hold) and C7 (beside) open, with the decision's reasons in the note. (4) F5 colours each panel on a log scale, over the datasets the matrix names for its kind (their scores hold it). The others are named over the panel as not in the matrix for this kind, not drawn as missing values. (5) F6 plots each run's peak memory from the scope's own peak (scope_memory_peak, the cgroup's), not from max_rss_kb, which for a run killed at its cap is the wrapper's view of one process (PBA's kills at 49,116 cells: about 1e5 KiB, the scope at its 32 GiB cap). The record writes it as systemd's text with a binary unit, so it is plotted in KiB, the unit of max_rss_kb: a second conversion, named in the provenance and tested. max_rss_kb is plotted only where the record has no scope peak, and each point's field is named in the provenance. A facet without a run says so. (6) Every figure names the entrants (CellRank, Palantir, PBA, FateCompass, StationaryOT, STEMNET, Slingshot, scRL, moscot, Waddington-OT, PRESCIENT) and labels each dataset with its id, the protocol's short name and first author; the provenance keeps the ids. (7) The test's check of a heatmap reads the mask whole. The merge of stage-e-figures-a13 at 369c7ae6 (aff403be), the `benchmark/` tree a8db489c93d72165d6b7dc46220a65c08697d1ac before, 5b3f733ccc4a5f3ccd294db9e489369ef4a19585 after | No rule, no verdict and no value. The marks are the same values, except that F6's peak memory takes the record's other field (scope_memory_peak) and F5 omits the rows of datasets the matrix does not name for a kind. The provenance follows. The first plot's figures (70c17239) stay in the record |
| A14 | 2026-12-01 | Analyses beside the frozen verdicts after the Codex review (`manuscript_benchmark/reviews/CODEX_2026-12-01.md`), by the coordinating session's request and its reading of 2026-12-01; their plan, with each item's effort and compute, written before any run (`notes/benchmark/BESIDE_2026-12-01.md`). `benchmark/beside/`: (1) a clone-mean constant cross-fitted on the reference's folds, against the reference and each entrant in the matched and native arms and the tuned setting, paired over the scorer's bootstrap draws (`constant.py`); (2) the references of section 3.3 that the matrix never ran on the confirmation data, the nearest-centroid and undirected-absorption floors on the twelve snapshots with clones and LineageOT on tier 1 and C7, with each claim entrant's c_ref against LineageOT, and the flags of rows that are not probabilities and of coverage under half (`references.py`); their absence from T2 and T4 was an omission of the matrix's plan (`benchmark/staged/real_plan.py`), found by the review; (3) the runs at L against the runs at 49,116 cells over L's cells, truth and fates, and later against true-size runs (`sizes.py`); (4) claim 1 again, a 2-D PCA control and draws 10-19 where few draws have a value (`claim1_more.sh`, `claim1_more.py`, read under the scorer's own guards). `benchmark/confirm/perturb.py` gains the space pca2 (the first two principal components of the same cells as the coordinates; no spec of the matrix uses it). The coordinating session's five findings (the flag's use of the grid and the tuned setting; claim1_more's guards; coverage in the size table; the c_ref section's reasons, Cov(reference, y), coverage and LineageOT's missing rows; runs at 0% in the coverage flag) and its cosmetics fixed at 2f1eb24c before the install. The merge of stage-f-beside at de735c75 (23e4f55c), the `benchmark/` tree 5b3f733ccc4a5f3ccd294db9e489369ef4a19585 before, 5efc265c9c7c927f710f016ae65a45b31dfbcb72 after | No rule, no verdict and no value of the frozen scores: every skill these scripts rebuild that the frozen scores hold equals them. The outputs are beside, in `results/benchmark/beside/`. The runs they read beyond the matrix's (item 2's, and item 3's and 4's to come) are named in the ledger before each, and the cytokine experiment's true size (65,075 cells) lies beyond section 2.7's 49,116, which binds the protocol's runs, not these |
| A15 | 2026-12-01 | Option B's box job, beside the frozen verdicts (BESIDE item 3), by the coordinating session's request and its reading of 2026-12-01: the true-size runs that exceed the laptop's caps, on the rented box. `results/benchmark/box/beside-optionB/RUNLIST.tsv` (Waddington-OT, CellRank and its remedy on the cytokine experiment at 65,075 cells; PBA and StationaryOT on cord blood at 24,885; StationaryOT on the cytokine experiment last; each heavy and alone, with its own cap); `benchmark/beside/box_run.sh` (the true-size snapshot built first where it is not, then run_real.sh under the run's cap and 8 times the job's time limit). `benchmark/stageb/run_capped.sh` accepts a cap above 32 GiB, a whole number, only as root beside the rented box's marker (/root/bench/out/.box), under the 32 GiB cap's rules; the laptop's caps 4, 8, 12 and 32 and every protocol run are unchanged. `benchmark/box/manifest.py` leaves a true-size snapshot's large files on the box as 'true-size input', a kind that is never a result; `benchmark/box/complete.py` reads the overall finished share, as each entrant's, only over 10 runs or more; `benchmark/beside/sizes.py --box-return` reads an entrant's box run where its laptop run is no result, once the box's snapshot is checked to be the laptop's. The merge of stage-f-box-b at 06a7dfb9 (2b16a37e), the `benchmark/` tree 5efc265c9c7c927f710f016ae65a45b31dfbcb72 before, fe8262fee56263a5c43b18c79a110684fa6380b8 after | No rule, no verdict and no value of the frozen scores. The cap above 32 GiB and the longer time limit bind the box's runs beside the verdicts alone; section 2.7's limits and section 8.3's caps still bind every protocol run. Nothing is rented by this row: a rental waits for the author's own words in the kit's form |
| A16 | 2026-12-01 | The report's additions beside the frozen verdicts, by the coordinating session's request and its reading of 2026-12-01: `benchmark/beside/report.py` writes results/benchmark/beside/report/: F1b (the frozen F1, drawn by benchmark/confirm/plots.py's f1 from the same files with its marks and axes kept, and beside its references the clone-mean constant, the nearest centroid, undirected absorption and LineageOT on its held-out clones, in the palette's third colour; a mark beyond F1's axis drawn at the panel's edge with its value), FS-sizes (skill at L against the larger runs), T2-beside (each entrant's frozen skill with its difference from the constant; the references as frozen and beside), S-flags and S-sizes, each with its provenance, manifest and record. The frozen tables' T2b is the per-fate calibration, so the table is T2-beside. The merge of stage-f-beside-report at a26ce1bb (22c9fa31), the `benchmark/` tree fe8262fee56263a5c43b18c79a110684fa6380b8 before, 39cce218516694d9689b44b9fd23c64118d8384f after | No rule, no verdict and no value: the frozen F1, T2 and every frozen figure and table are untouched; the additions are files of their own, every mark and cell a value of its source |
| A17 | 2026-12-01 | The timing simulation beside the frozen verdicts (BESIDE item 4), the design the author accepted (relayed verbatim, LEDGER 2026-12-01) and the coordinating session's reading: claim 2 in Wright-Fisher and the diffusion at four levels of early signal (hidden; half the calibrated, s 0.195 and v 0.295; calibrated; higher) and three clone depths (the later samples' fractions times 0.5, 1 and 2; the early sample's unchanged), seeds 1101-1110, base members alone (240 datasets), the seven claim entrants with rule 1's remedies (benchmark/beside/timing_sims.sh, as sims.sh). The generators gain --later-scale and --name (benchmark/sims/population.py later_scaled; wf_clones.py, branching_diffusion.py); at 1 and without the option every file is written as before. benchmark/beside/timing.py reads claim 2 through simulations.claim2 and score.c2_block_text under a list of every member and run. A clone is scored only with two later end cells, so depth changes the number of scored clones much more than the later cells per clone: the main readout across depths draws each depth's clones down to the smallest depth's count (ten fixed-seed draws, mean and spread), the unequalised reading beside it, the confound named. The merge of stage-f-timing at 3e0b4896 (e999fabc), the `benchmark/` tree 39cce218516694d9689b44b9fd23c64118d8384f before, 338d181b2c4c67a813a6b51de2b097bdfd0d3d1c after | No rule, no verdict and no value: claim 2's verdict (no verdict) stands; these simulations are beside it, on seeds never used, and nothing in them is read by the decision |
| A18 | 2026-12-01 | The report's additions, Figure 2's panel, by the coordinating session's request and reading of 2026-12-01: `benchmark/beside/report.py` adds F2b, (a) each claim-1 dataset's L on the 2-D PCA (BESIDE item 4) beside its L on the 2-D UMAP as frozen, each against the 50 principal components, with every draw's value, and (b) the 2-D UMAP's L over the ten draws as frozen and over twenty on C4, T4 and T5; FS-sizes in rows of three, with the laptop's true-size panels (C8 at 24,885 cells, C2 at 65,075). Every point a value of its file, the frozen L's the frozen scores'. The merge of stage-f-beside-f2b at 9bdecf56 (9619ddc7), the `benchmark/` tree 338d181b2c4c67a813a6b51de2b097bdfd0d3d1c before, 71c25d5cce15783f0e020a6bbc85eba801e382d7 after | No rule, no verdict and no value: the frozen F2 and every frozen figure untouched; claim 1's verdict is the frozen one |
| A19 | 2026-12-01 | Claim 3's state-only references beside its entrants (round 2, item 3; `notes/benchmark/BESIDE_ROUND2_2026-12-01.md`), by the coordinating session's request after the second Codex review and its reading of 2026-12-01: `benchmark/beside/state_only.py` reads the three references each calibrated triplet's frozen score file holds (the reader of the truth of section 9.3, the positive control; the state-only transfer reference of section 6.4; the reference trained on each member's own clones, reported, not checked), per family (Wright-Fisher, LineageSim) and seed (1001-1045), with decide.claim3_entrant's record over the seeds where both values are defined (the references predict every progenitor, so the entrants' coverage rule has nothing to read); before anything is written, the seven entrants are rebuilt from the same files and checked against decision.json (14 records, to 1e-12). `benchmark/beside/report.py` adds F4b: F4 as plots.f4 draws it, each reference's mean \|R_B\| and mean R_P in each family's panel, LineageSim's axes widened to hold the reader of the truth, and two of F4's labels moved where they ran into a label or a mark. The merge of stage-f-f4b at a48173bf (b81bf401), the `benchmark/` tree 71c25d5cce15783f0e020a6bbc85eba801e382d7 before, 66c01592450cdfbc3133d10165afb762994e9500 after | No rule, no verdict and no value: the frozen F4 and every frozen figure untouched; claim 3's verdict is the frozen one |
| A20 | 2026-12-01 | Round 2's items 1, 2, 4 and 5 beside the frozen verdicts (`notes/benchmark/BESIDE_ROUND2_2026-12-01.md`), by the coordinating session's request after the second Codex review and its reading of 2026-12-01. `benchmark/beside/horizons.py`: each entrant scored against the last-time-only clonal composition beside the pooled truth (score.truth's own construction over the last time point's end-state cells and strata), over the clones meeting the primary minimum there, the difference paired over the same draws, on C1, C2, C4 and C8 (C7 has one later time point). `lineageot_fair.py`: the k-NN reference of section 3.3 trained on exactly LineageOT's development clones, scored with LineageOT over its held-out cells. `cytokine.py`: C2's cytokine block copied and checked (the block, T9d, each slope rebuilt with score.media_pair), each pair's slope given a 95% interval computed here, beside, by section 5.7's rule for ratios (neither the frozen block nor T9d holds an interval; full cocktail \| G-csf unbounded for every entrant), and each entrant's coverage, skill, calibration and level per medium; a table and F-cytokine. `pairs.py`: claim 1's L in the 2-D UMAP and the 2-D PCA over identical entrant-draw pairs by decide.claim1_dataset itself (the entrants qualifying in both spaces by section 9.1's rule, a draw undefined where one of them has no ratio in either space), the plan's looser reading and the plain-number reading beside. 637 checks against frozen values, all equal. The merge of stage-f-round2 at 022a4d9e (6b7fdae4), the `benchmark/` tree 66c01592450cdfbc3133d10165afb762994e9500 before, e2a7e16e94f928d03b798cf987487894dfdda90e after. The runs the subagent made on the branch had no ledger line before them; the line was entered late and says so (LEDGER, aa635553) | No rule, no verdict and no value: every frozen file untouched; the verdicts are the frozen ones |
