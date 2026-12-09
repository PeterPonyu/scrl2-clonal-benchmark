# Sealed One-Time Protocol: Reserved-Clone Confirmation of Within-Cohort Recalibration (A3 Part 3)

**Status:** SEALED — PREPARED ONLY (2026-12-06). **Reserved clone outcomes have NOT been read or scored.** Only the author may authorize executing `run-reserved` once.

## 1. Purpose and Scope
The benchmark protocol (`notes/benchmark/PROTOCOL.md` §2.6) sets aside one quarter of qualifying clones (`SHA-256("<short>|<cohort>|<label>")[:8] % 4 == 0`) in every confirmation dataset for a single future confirmatory test of a method that did not exist when the primary protocol was frozen.

- **Candidate method:** Within-cohort linear shrinkage recalibration of each entrant's fate probabilities toward the cohort's open-split clone constant:
  $$\hat{p}_{d,m}(i) = c_d + \alpha_{d,m}\,\bigl(r_{d,m}(i) - c_d\bigr),$$
  where $c_d \in \Delta^{K_d - 1}$ is the equal-clone-weighted mean empirical fate composition fitted on all open (non-reserved) scored clones of cohort $d$, and $\alpha_{d,m} \in [0, 1]$ is the clone-weighted least-squares shrinkage coefficient fitted on the same open scored clones (`notes/benchmark/reserved_test_coefficients.json`).
- **Comparator:** The frozen open-split clone constant $c_d$ (no expression features).
- **Why scRL 3 Rule K is NOT tested here:** Rule K's undecided interval in scRL 3 is governed by cross-dataset heterogeneity ($\text{SD} = 0.167$ across five cohorts), not clone sample size within existing cohorts; opening the reserved quarter cannot settle Rule K.

## 2. Qualifying Family and Missing-Score Rules
- **Cohorts:** All Tier-1 cohorts passing the frozen §2.3 inclusion condition (`results/benchmark/confirm/scores/<id>.json`: `inclusion.condition_met == true`): **C2** (Weinreb cytokine), **C3** (CellTag-multi LSK), **C4** (CellTag-multi iEP), **C5** (CREST), and **C8** (CLADES cord blood).
- **Entrants & Rule 1 selection:** Frozen per cohort and method in `notes/benchmark/reserved_test_coefficients.json` (identical to the matched-input primary arm: default run, or rule-1 remedied run where default stopped). Entrants without a valid open-split run (3 on C5: `palantir`, `fatecompass`, `slingshot`) are excluded from the tested family and reported as missing, never imputed. This fixes the family size at **$M = 52$ `(cohort, method)` pairs**.
- **Missing cell estimates:** Identical to `notes/benchmark/PROTOCOL.md` (`benchmark/confirm/score.py` / `T.fill_missing`): any reserved scored cell lacking a finite entrant share vector receives the snapshot's abundance floor row `floor_row` (frozen in `reserved_test_coefficients.json`) before shrinkage is applied.
- **Reserved scored cells:** Early progenitor cells belonging to clones in `snapshot.dataset_set_aside(m)` that qualify at the primary minimum ($\ge 2$ later end-state cells over the snapshot's fates) and reside in the frozen 12,000-cell snapshot (Wait: check whether reserved clones' early cells were kept in the 12,000-cell snapshot — in `snapshot.py`, reserved clones are NOT forced into `scored`, so their early cells appear in the 12,000-cell snapshot at the snapshot's random background rate; only reserved clones with $\ge 1$ early progenitor cell present in the 12,000-cell snapshot and $\ge 2$ later end-state cells in the full file enter the reserved evaluation set. This exact count is recorded without reading outcomes when unsealed, and verified on the open-split self-test).

## 3. Estimand, Bootstrap Inference, and Decision Rule
- **Per-clone loss:** For each reserved clone $g$ in cohort $d$, raw multivariate Brier score averaged equally over its reserved scored cells $i \in g$, then averaged equally across all reserved clones $g \in \mathcal{G}_d^{\text{res}}$:
  $$\text{Brier}_d(P) = \frac{1}{|\mathcal{G}_d^{\text{res}}|}\sum_{g \in \mathcal{G}_d^{\text{res}}} \frac{1}{|g|}\sum_{i \in g} \|P_i - y_i\|_2^2.$$
- **Primary estimand:** Paired raw Brier gain of frozen recalibration over the frozen clone constant on reserved clones:
  $$\Delta_{d,m} = \text{Brier}_d(c_d) - \text{Brier}_d(\hat{p}_{d,m}).$$
  Positive $\Delta_{d,m}$ means recalibration lowers Brier error on reserved clones.
- **Secondary diagnostics (reported beside, not deciding):** Paired gain over the uncalibrated raw method output $\text{Brier}_d(r_{d,m}) - \text{Brier}_d(\hat{p}_{d,m})$ and reserved-clone coverage.
- **Bootstrap:** $B = 10{,}000$ paired clone resamples per cohort (seed 0, `np.random.default_rng(0)`), drawing $|\mathcal{G}_d^{\text{res}}|$ reserved clones with replacement.
  - **Per-pair 95% CI:** percentile interval $[q_{0.025}, q_{0.975}]$ of bootstrapped $\Delta_{d,m}$.
  - **One-sided bootstrap p-value:** $p_{d,m} = \frac{1 + \sum_{b=1}^{B}\mathbb{I}[\Delta_{d,m}^{(b)} \le 0]}{B + 1}$ (resolves down to $10^{-4}$, well below $\alpha / 52 = 9.6 \times 10^{-4}$).
  - **Family-wise control:** Holm–Bonferroni step-down adjustment across all $M = 52$ evaluated pairs at $\alpha_{\text{FWER}} = 0.05$.
- **Decision rules (pre-specified):**
  1. **Individual pair (nominal):** recalibration beats the clone constant on pair $(d, m)$ when its 95% clone-bootstrap CI lies wholly above 0 (`ci95[0] > 0`).
  2. **Individual pair (FWER-confirmed):** pair $(d, m)$ is confirmed under family-wise control when Holm-adjusted $p_{d,m}^{\text{Holm}} < 0.05$ **and** `ci95[0] > 0`.
  3. **Family-level summary:** Report the exact count and fraction of pairs passing (i) nominal 95% CI > 0, (ii) Holm-adjusted $p < 0.05$, (iii) positive point gain ($\Delta_{d,m} > 10^{-12}$), and (iv) negative point gain ($\Delta_{d,m} < -10^{-12}$), plus cohort-level medians. Every pair is reported without selection.

## 4. Integrity Seal
`notes/benchmark/RESERVED_TEST.sha256` locks the SHA-256 hashes of:
1. This protocol (`notes/benchmark/RESERVED_TEST_PROTOCOL.md`);
2. The sealed runner (`benchmark/beside/reserved_test.py`);
3. The frozen open-split coefficients (`notes/benchmark/reserved_test_coefficients.json`);
4. The frozen 12,000-cell snapshot manifests, frozen score files, and every entrant run file (`run_status.json` and shares).

`benchmark/beside/reserved_test.py run-reserved` verifies `RESERVED_TEST.sha256` before reading any reserved clone and refuses to run without an explicit author unsealing flag.
