# Pattern priors: benchmark

Scripts:

* `benchmark_patterns.R`: the 240 datasets of `diagnose_subsets.R`, with true
  subset sizes uniform on 1..q. Results are in `benchmark_patterns.rds`; the
  tables come from `summarize_benchmark_patterns.R` (full output in
  `benchmark_patterns_summary.md`).
* `benchmark_patterns_skew.R`: 240 further datasets with skewed true sizes.
  Results are in `benchmark_patterns_skew.rds` and `benchmark_patterns_skew.md`.

Each dataset gets one fit per model: 3000 iterations, 1000 burn-in,
`collapse_hyper = TRUE`, and the same seed for every model. The subset rule
is MAP. Scores are for causal SNPs selected at BFDR 5%, a common set across
models.

| model | prior on a predictor's trait pattern | sampler |
|---|---|---|
| paper | γ_j × independent Ber(π_ω) per trait (the paper) | single-trait flips, pattern frequencies |
| independent | P(excluded) = 1 − π_γ; given inclusion, truncated Binomial(π_ω) | joint 2^q update, Rao–Blackwellised probabilities |
| size | P(excluded) = 1 − π_γ; given inclusion, w_size / choose(q, size), w ~ Dirichlet(1) | joint 2^q update, Rao–Blackwellised probabilities |

## Uniform true sizes (the diagnostic designs)

| setting | paper | independent | size | oracle (diag slab) | oracle (full slab) |
|---|---|---|---|---|---|
| q4, s²=0.015, 5/5 | 0.464 | 0.500 | 0.500 | 0.393 | 0.714 |
| q4, s²=0.05, 5/5 | 0.396 | 0.458 | **0.510** | 0.417 | 0.531 |
| q4, s²=0.05, 10/3 | 0.465 | 0.461 | 0.461 | 0.469 | 0.508 |
| q6, s²=0.05, 5/5 | 0.372 | 0.357 | **0.411** | 0.349 | 0.450 |
| q4, indep effects | 0.359 | 0.359 | **0.430** | 0.469 | 0.391 |
| q6, indep effects | 0.248 | 0.262 | **0.331** | 0.317 | 0.276 |
| **pooled (780 SNPs)** | 0.383 | 0.391 | **0.431** | | |

The oracles use the true pattern prior and everything else at its true
value.

**Paired differences from paper, pooled:**
* independent: +0.008 (SE 0.006)
* size: **+0.047 (SE 0.012)**

The size prior gains in five of six settings (+4 to +11 points). With
independent effects it beats the full-slab oracle, and it comes close to
(q = 4) or beats (q = 6) the diagonal-slab one.

**Other measures:**

* **Jaccard** rises 0.01–0.06 in every setting.
* **By true size:** the gains come at size 1 (0.75 → 0.81), the full set
  (size 4: 0.32 → 0.43; size 6: 0.48 → 0.73), and through fewer
  over-calls for size 1 (mean chosen size 1.58 → 1.33). Sizes 2–3 are
  unchanged.
* **Calibration** (mean reported probability of the chosen subset vs
  observed exact recovery):

  | model | reported | observed |
  |---|---|---|
  | paper | 0.472 | 0.383 |
  | size | 0.448 | 0.431 |

  The size prior's reported probabilities are within 0.07 of the observed
  rate in every probability bin. Paper is overconfident from 0.3 upwards (for example 0.59
  reported vs 0.43 observed in the 0.5–0.7 bin).
* **Predictor-level detection is unchanged.** AUC, power and FDP at BFDR 5%
  agree within 0.01–0.02 for all three models.
* **The `bayes_factor` rule should not be combined with the size prior.**
  It divides the learned prior back out. Against MAP it loses 5–13 points
  in four settings and gains 1.5–3.6 in two.
* **Estimator:** Rao–Blackwellised and frequency-based probabilities give
  the same accuracy (size vs size_freq within ±1.2 points). The gain comes from
  the prior, not from the estimator or the joint update. The independent
  prior uses the same machinery and gains almost nothing.

## Skewed true sizes

40 datasets per setting. "mostly-one" means P(size 1) = 0.6; "mostly-all"
means P(size q) = 0.6.

| setting | paper | independent | size |
|---|---|---|---|
| q4, homogeneous (all traits) | 0.672 | 0.687 | 0.701 |
| q4, mostly-one | 0.667 | 0.667 | **0.720** |
| q4, mostly-all | 0.616 | 0.608 | 0.608 |
| q6, homogeneous | **0.882** | **0.894** | 0.839 |
| q6, mostly-one | 0.700 | 0.700 | 0.709 |
| q6, mostly-all | 0.557 | 0.557 | **0.627** |

**Paired differences from paper, pooled:**
* independent: +0.004 (SE 0.005)
* size: +0.016 (SE 0.013)

On all causal SNPs, the size prior's worst case is q6 homogeneous (0.79 vs
0.87). There the single π_ω of the paper and independent priors quickly
learns that causal SNPs hit every trait. The size weights, by contrast,
barely move from the uniform Dirichlet(1) prior: with only about 5 causal
SNPs per dataset they reach 0.27 on size 6, against a truth of 1. Power is
unchanged in every setting.

## Conclusions

1. **The size prior is the only change that improves best-subset recovery.**
   * It gains +4.7 points (about 4 SE) when causal SNPs hit varied numbers
     of traits, and it is markedly better calibrated there.
   * With skewed sizes it is neutral on average, at +1.6 ± 1.3. It loses
     4–8 points only when every causal SNP hits every trait and q is large.
   * Predictor-level selection is unaffected.
2. **The reparameterisation and the joint update add nothing by themselves**
   (independent ≈ paper). Their value is that they make the size prior
   possible.
3. **The size weights learn slowly from a handful of SNPs**, so the size
   prior behaves mostly like a fixed "uniform over sizes" prior. A smaller
   Dirichlet concentration (`size_conc` < 1), or fitting several loci
   jointly, should let it adapt to homogeneous loci. This is untested.
4. **Cost:** run time per fit rises by about 35–40% (median 6.6 s → 9.1–9.2 s
   in this benchmark, q = 4 and 6 pooled).
