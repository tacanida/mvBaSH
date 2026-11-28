# Best response subset: benchmark of the original script, Algorithm 1 and alternatives

Script: `benchmark_subsets.R` (results in `benchmark_subsets.rds`, log in
`benchmark_subsets.log`). Each dataset follows the heterogeneous designs of the
paper (section 5.1): n = 500, p = 100 SNPs in LD blocks of 5/10/20
(ρ within 0.6, between 0.3, MAF 0.24), compound-symmetric Σ (σ² = 8, ρ = 0.66).
Each causal SNP acts on a random subset of traits whose size is uniform on
1..q. One `mvbash()` fit per dataset (3000 iterations, 1000 burn-in), 40
datasets per setting. Rules are applied to the **true causal SNPs**, so that
only the subset step is evaluated. The score is exact recovery of the true
subset (Jaccard and Hamming distance in the log).

## What `refs/helper_funs.R` does

* **Reference distribution.** `find_permutation_set()` resamples the SNP rows
  of the coefficient draws with replacement and keeps only row 1. Each of the
  P "permutations" is therefore the subset-PIP vector of one randomly chosen
  SNP. The rows are kept intact, so this is not the manuscript's "randomly
  shuffle all elements in B̂", which breaks up rows. Resampling all p rows to
  use one costs most of the run time.
* **Subset PIP.** For |M| > 1, `find_permutation_set()` and `find_sets()` use
  `sum(all k in M nonzero) / #draws with model size 0 or >= |M|`. That is a
  conditional probability, not eq. (12). It raises the PIP of larger subsets.
  When no draw has size 0 or ≥ |M| the result is 0/0 = NaN.
* **Z-score.** Z = (PIP − mean)/sd against that shared reference. Subsets
  whose reference sd is 0 get Z = ±Inf or NaN; `order()` puts +Inf first.
* **Checked against the package.** `best_subset(method = "permutation",
  reference = "rows", type = "conditional")` reproduces the script. Given the
  same reference set, Z-scores agree to 2e-13 and the chosen subsets agree for
  all SNPs tested. The NaN case returns 0 in the package.

## Rules compared

| label | rule |
|---|---|
| user_script | `refs/helper_funs.R`, unmodified, P = 200 |
| perm_rows_cond | package re-implementation of the script |
| alg1_cells | Algorithm 1 as written: one random permutation of all p·q cells applied to every draw; eq. (12) subset PIP; R = 200 |
| perm_rows_eq12 | the script's row reference with the eq. (12) subset PIP |
| perm_cells_cond | cell permutation with the script's conditional subset PIP |
| **map** | posterior mode of the support pattern (package default) |
| bayes_factor | pattern with the largest posterior / prior odds (prior: independent Ber(π^(ω)) per trait) |
| median | traits with P(β_jk ≠ 0 \| SNP included) ≥ 0.5 |
| median_uncond | traits with P(β_jk ≠ 0) ≥ 0.5 (support of the paper's posterior median estimator) |

## Results: exact recovery of the true subset

| setting (causal SNPs) | user_script | perm_rows_cond | alg1_cells | perm_rows_eq12 | perm_cells_cond | **map** | bayes_factor | median | median_uncond |
|---|---|---|---|---|---|---|---|---|---|
| q=4, s²=0.015, 5 SNPs in 5 groups (200) | 0.180 | 0.185 | 0.145 | 0.230 | 0.145 | 0.245 | **0.270** | 0.240 | 0.205 |
| q=4, s²=0.05, 5 in 5 groups (200) | 0.180 | 0.175 | 0.180 | 0.275 | 0.165 | 0.325 | **0.330** | 0.320 | 0.320 |
| q=4, s²=0.05, 10 in 3 groups (400) | 0.238 | 0.235 | 0.160 | 0.372 | 0.152 | **0.385** | **0.385** | 0.348 | 0.350 |
| q=6, s²=0.05, 5 in 5 groups (200) | 0.135 | 0.120 | 0.095 | 0.240 | 0.095 | **0.290** | **0.290** | 0.265 | 0.275 |
| causal SNPs with PIP ≥ 0.9 (pooled) | 0.231 | 0.225 | 0.214 | 0.408 | 0.155 | 0.439 | **0.460** | 0.423 | 0.427 |

Chance level is 1/15 for q = 4 and 1/63 for q = 6. Jaccard and Hamming
distance give the same ranking (see the log).

**By true subset size** (all settings pooled):

| true size | user_script | alg1_cells | perm_rows_eq12 | map | bayes_factor | median |
|---|---|---|---|---|---|---|
| 1 | 0.40 | 0.03 | 0.53 | 0.55 | **0.58** | 0.48 |
| 2 | 0.27 | 0.23 | 0.33 | 0.28 | **0.36** | 0.27 |
| 3 | 0.07 | **0.29** | 0.19 | 0.14 | 0.21 | 0.15 |
| 4 | 0.09 | 0.07 | 0.17 | **0.35** | 0.23 | 0.32 |
| 5 (q=6) | 0.00 | 0.00 | **0.20** | 0.14 | **0.20** | 0.17 |
| 6 (q=6) | 0.03 | 0.00 | 0.14 | **0.59** | 0.17 | **0.59** |

**Time per dataset** (selection step only): user script 4.0 s (q = 4) and
17.1 s (q = 6); `alg1_cells` 0.3 s; `map` 0.17 s.

## Conclusions

1. **The permutation rules are biased by subset size, in opposite
   directions.**
   * The original script almost never chooses large subsets: 7% exact
     recovery at size 3, 0–9% at sizes 4–6. The conditional subset PIP
     raises large subsets, but dividing by the spread of whole random rows
     more than undoes that. The occasional causal SNP drawn into the
     reference inflates the sd of the large subsets most.
   * The manuscript's cell permutation does the reverse: 3% recovery at
     size 1. Its reference standard deviation for larger subsets is often 0
     (permuted cells rarely line up), so any positive PIP gets a huge Z.
2. **The script's choices are unstable.** Run twice with independent random
   references (P = 200), it chose the same subset for only 72% of SNPs.
   `map`, `bayes_factor` and `median` are deterministic given the draws.
3. **The best permutation variant is the script's row reference with the
   eq. (12) PIP** (`perm_rows_eq12`). It beats the original script by 5–14
   points in every setting, so the conditional PIP is what hurts. It still
   trails `map` and `bayes_factor`.
4. **The posterior-mode rules do best overall and need no tuning.**
   * `map` is the Bayes rule for exact recovery and comes with an
     interpretable confidence, P(support = subset | included).
   * `bayes_factor` is slightly better for small subsets and slightly worse
     for the full set.
   * `median` (conditional on inclusion) is close behind and matches the
     paper's posterior-median estimator.

   `map` is the package default. The permutation method is kept, with both
   references and all three subset PIP definitions, for reproducing the
   paper and the original script.
5. **Accuracy is limited by trait-level signal, not by the rule.** At
   s² = 0.05, about 40–45% exact recovery for high-PIP SNPs is close to what
   the trait-level PIPs support. Stronger signals, larger n, or tuning the s²
   prior (`mcem_nu()`) raise every rule.

## Other ideas (not implemented)

* **Loss-based selection.** Choose the subset that minimises expected
  Hamming loss, i.e. threshold the conditional trait PIPs at 0.5. This is
  what `median` does. A weighted loss (false trait vs. missed trait) gives
  thresholds other than 0.5.
* **Credible sets of subsets.** Report the smallest set of patterns whose
  posterior probabilities sum to at least 0.95, together with the
  coverage-weighted traits common to all of them. This shows the uncertainty
  that a single best subset hides. The `prob` attribute of `best_subset()`
  already holds the pattern probabilities.
* **Hierarchical prior on ω.** An exchangeable prior that lets π^(ω) vary by
  trait, or a "same as other traits" mixture, would let the model itself
  learn whether causal variants tend to hit all traits.
