# Credible response subsets benchmark

Script: `legacy/sim/benchmark_credible.R` (design in its header). Tables
from `summarize_benchmark_credible.R` (also in `benchmark_credible_tables.md`).
28 settings: the five pattern designs of `benchmark_size_trait.md` × q ∈ {4, 6}
× 5 or 15 causal SNPs, and the paper's Scenarios III and IV × q ∈ {4, 6} ×
s² ∈ {0.015, 0.05}. 30 datasets each (840), fitted with the default `"size"`
prior and with `"size_trait"`. Run time 7.9 min on 22 cores.

`credible_subset()` reports, for each predictor and given that it is
included, a **core** (traits it acts on) and a **possible** set (traits not
ruled out). `"pattern"` (default) builds them from the 95% highest-probability
set of patterns (intersection and union); `"marginal"` thresholds each trait's
conditional probability at 0.95 and 0.05. "Bracket" means
core ⊆ true traits ⊆ possible.

Unless stated, numbers are for the 4363 causal SNPs selected at BFDR 5%,
`"size"` prior, level 0.95.

## Findings

1. **The credible sets are calibrated.** The true pattern is in the 95%
   pattern set 95.3% of the time, against an average reported mass of
   96.4%. At levels 0.8 and 0.9, coverage is 81.8% and 90.9%. The worst
   group is the paper scenarios at q = 6, with 92.5%.
2. **The bracket almost always holds:** core ⊆ truth ⊆ possible for 99.0% of
   SNPs (pattern) and 98.6% (marginal). That's higher than coverage, since
   a missed pattern usually still lies between the core and the union.
3. **The core is reliable.** 99.2% of core traits are true traits.
   * It holds about half of them: 1.36 of 2.74 true traits per SNP on
     average, 49% of all true traits.
   * Detection depends on signal strength z = |b| √(x'x/Σ_kk). The core
     catches 95% of true traits with z ≥ 4, 45% with z of 2–3, and almost
     none with z < 2.
4. **The possible set is not informative: it is almost always every
   trait.** It averages 5.06 traits against q of 4 or 6.
   * Only 1.0% of the traits a causal SNP does not act on are excluded
     (pattern), or 2.7% (marginal).
   * Only 1–2% of SNPs are fully decided, with core = possible = truth.
   * The cause is in the posterior, not in how the set is built. A trait
     the SNP does not act on keeps a median P(trait | included) of 0.26,
     and only 2.7% fall below 0.05. True traits fall below 0.05 only 0.1%
     of the time.
   * This is the usual spike-and-slab asymmetry. Evidence for a nonzero
     effect grows exponentially with the signal. Evidence for an exact zero
     grows only like √(1 + n s²), so at n = 500 the data can't push a null
     trait's probability much below about 0.1–0.2.
5. **The undecided traits are a real mix:** 37% of them are true traits.
   Those are the small-effect cells (z < 2) that no method could resolve.
6. **"pattern" vs "marginal":** they are close. "marginal" has a slightly
   larger core (1.44 vs 1.36) and excludes more (2.7% vs 1.0% of null
   traits) at the same core precision (99.0%). Its bracket rate is slightly
   lower (98.6% vs 99.0%), and it comes with no guarantee for the set as a
   whole.
7. **A looser exclusion threshold** (marginal, core at P ≥ 0.95):

   | exclude at P < | null traits excluded | true traits excluded | excluded traits that are null |
   |---|---|---|---|
   | 0.05 | 2.7% | 0.1% | 96.8% |
   | 0.10 | 11.7% | 0.6% | 94.7% |
   | 0.20 | 35.4% | 3.9% | 88.5% |

   An asymmetric rule, such as core at 0.95 and exclusion at 0.1, would
   rule out more traits at a modest cost. It isn't a 95% statement, though.
8. **"size_trait"** gives a slightly larger core (1.41) and a smaller
   possible set (4.94), but its pattern coverage is 92.8%, below nominal.
9. **SNPs that are rarely included.** Over all causal SNPs, coverage is
   90.5%. The shortfall is at q = 6 for SNPs with PIP ≤ 0.1, where coverage
   is 59%. For q > 4 the sampler keeps no Rao–Blackwellised pattern
   probabilities, so the pattern given inclusion is estimated from a few
   draws. At q = 4 with Rao–Blackwellisation, the same band covers 92%.
   Credible sets of unselected SNPs should not be trusted at q > 4.

10. **The BFDR core (`method = "bfdr"`, added later) uses the error budget
    that the per-trait core leaves unused.** It ranks the trait PIPs of all
    selected SNPs, false positives included (152 of 4515 SNPs), and keeps
    the largest top set with mean null probability ≤ 1 − level:

    | level | per-trait core: true traits found | false among core | BFDR core: true traits found | false among core (pooled) | mean per-dataset FDP |
    |---|---|---|---|---|---|
    | 0.80 | 64.2% | 3.7% | 81.8% | 21.2% | 18.3% |
    | 0.90 | 57.4% | 1.9% | 70.9% | 10.1% | 7.9% |
    | 0.95 | 52.2% | 1.0% | 62.2% | 4.8% | 3.7% |

    At level 0.95 it finds 10 points more true traits (a fifth more), at the
    nominal 5% false-call rate. The gain is in the middle signal range:
    traits with z of 1–2 go from 17% to 32%, and z of 2–3 from 51% to 70%.
    `"size_trait"` finds 65.1% but overshoots slightly (6.4% false at 0.95,
    12.4% at 0.9). Its exclusions behave like the marginal ones: 4.0% of null
    cells are ruled out, and 3.1% of the excluded cells are true.
11. **The core is close to the best possible for one locus**
    (`oracle_core.md`). Ranked by the fitted trait probabilities, 66.9% of
    true traits are found at a realised 5% false-call rate. An oracle that
    knows every other effect, Σ and s² finds 70.4% with a flat size prior,
    and 75.8% with the true pattern prior. Estimating the nuisance
    parameters costs about 3.5 points; not knowing which traits causal SNPs
    tend to hit costs about 5.4 (6.5 in the pattern designs, 1.7 in the
    paper scenarios), which one locus cannot learn. About a quarter of true
    traits (z ≲ 2) stay out of reach even for the oracle.

## Takeaways

* Report the **BFDR core** (`method = "bfdr"`). It's calibrated, finds a
  fifth more true traits than the per-trait core, and is within a few
  points of an oracle. The per-trait core (`"pattern"` or `"marginal"`) is
  the conservative choice: about 1% false, with a per-SNP statement.
* At this sample size the **possible** set at 95% is effectively "all
  traits", so the honest summary of most SNPs is *core + undecided*.
* Exact recovery, under `best_subset()`'s MAP rule, is 44% for these SNPs.
  The credible set reaches 95% coverage by being wide, not by finding the
  pattern.

### Pattern credible sets, level 0.95, "size" prior (causal SNPs selected at BFDR 5%)

| setting | n | coverage | mass | bracket | true | core | possible | patterns | decided | fully decided & right | MAP exact |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| skewed, q4 | 330 | 0.979 | 0.972 | 0.994 | 2.05 | 1.23 | 3.97 | 5.85 | 0.314 | 0.015 | 0.479 |
| skewed, q6 | 393 | 0.939 | 0.957 | 0.995 | 2.71 | 1.39 | 5.97 | 16.02 | 0.237 | 0.003 | 0.366 |
| dominant, q4 | 282 | 0.968 | 0.964 | 0.989 | 1.30 | 0.95 | 3.88 | 5.62 | 0.270 | 0.014 | 0.794 |
| dominant, q6 | 271 | 0.982 | 0.955 | 0.996 | 1.60 | 1.14 | 5.95 | 14.31 | 0.197 | 0.000 | 0.720 |
| equal, q4 | 365 | 0.964 | 0.971 | 0.992 | 2.33 | 1.16 | 3.99 | 5.98 | 0.291 | 0.008 | 0.433 |
| equal, q6 | 418 | 0.940 | 0.958 | 0.986 | 3.30 | 1.58 | 5.98 | 15.19 | 0.266 | 0.005 | 0.304 |
| sizes, q4 | 378 | 0.960 | 0.973 | 0.992 | 2.69 | 1.28 | 3.99 | 5.61 | 0.322 | 0.026 | 0.500 |
| sizes, q6 | 437 | 0.957 | 0.959 | 0.989 | 3.82 | 1.55 | 6.00 | 15.70 | 0.258 | 0.009 | 0.352 |
| sizes_skewed, q4 | 376 | 0.965 | 0.971 | 0.989 | 2.56 | 1.34 | 4.00 | 5.54 | 0.336 | 0.040 | 0.476 |
| sizes_skewed, q6 | 426 | 0.934 | 0.960 | 0.993 | 3.70 | 1.66 | 5.95 | 14.66 | 0.284 | 0.014 | 0.387 |
| Scen. III, q4, s2=0.015 | 14 | 1.000 | 0.965 | 1.000 | 1.86 | 1.29 | 4.00 | 5.79 | 0.321 | 0.000 | 0.571 |
| Scen. III, q4, s2=0.05 | 55 | 0.945 | 0.972 | 1.000 | 2.15 | 1.29 | 4.00 | 5.45 | 0.323 | 0.000 | 0.509 |
| Scen. III, q6, s2=0.015 | 28 | 1.000 | 0.961 | 1.000 | 3.25 | 2.07 | 6.00 | 12.14 | 0.345 | 0.000 | 0.429 |
| Scen. III, q6, s2=0.05 | 100 | 0.920 | 0.961 | 0.980 | 3.51 | 1.84 | 6.00 | 12.93 | 0.307 | 0.000 | 0.300 |
| Scen. IV, q4, s2=0.015 | 33 | 0.879 | 0.972 | 0.939 | 2.52 | 1.15 | 4.00 | 5.73 | 0.288 | 0.000 | 0.273 |
| Scen. IV, q4, s2=0.05 | 174 | 0.943 | 0.970 | 0.977 | 2.10 | 1.04 | 3.99 | 6.22 | 0.261 | 0.000 | 0.379 |
| Scen. IV, q6, s2=0.015 | 73 | 0.959 | 0.958 | 1.000 | 3.37 | 1.30 | 6.00 | 17.01 | 0.217 | 0.000 | 0.274 |
| Scen. IV, q6, s2=0.05 | 210 | 0.905 | 0.958 | 0.990 | 3.29 | 1.45 | 6.00 | 16.07 | 0.242 | 0.000 | 0.338 |
| **pooled** | 4363 | 0.953 | 0.964 | 0.990 | 2.74 | 1.36 | 5.06 | 10.87 | 0.277 | 0.011 | 0.444 |

### Marginal (trait-by-trait) sets, level 0.95, "size" prior (causal SNPs selected at BFDR 5%)

| setting | n | bracket | true | core | possible | decided | core wrong | true missed | fully decided & right |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| skewed, q4 | 330 | 0.988 | 2.05 | 1.25 | 3.96 | 0.323 | 0.009 | 0.003 | 0.018 |
| skewed, q6 | 393 | 0.995 | 2.71 | 1.52 | 5.92 | 0.265 | 0.005 | 0.000 | 0.010 |
| dominant, q4 | 282 | 0.982 | 1.30 | 0.97 | 3.74 | 0.308 | 0.007 | 0.011 | 0.046 |
| dominant, q6 | 271 | 0.982 | 1.60 | 1.22 | 5.68 | 0.256 | 0.011 | 0.007 | 0.022 |
| equal, q4 | 365 | 0.989 | 2.33 | 1.18 | 3.99 | 0.298 | 0.011 | 0.000 | 0.008 |
| equal, q6 | 418 | 0.981 | 3.30 | 1.70 | 5.95 | 0.291 | 0.014 | 0.005 | 0.007 |
| sizes, q4 | 378 | 0.992 | 2.69 | 1.33 | 3.98 | 0.338 | 0.008 | 0.000 | 0.040 |
| sizes, q6 | 437 | 0.984 | 3.82 | 1.70 | 5.98 | 0.285 | 0.016 | 0.000 | 0.011 |
| sizes_skewed, q4 | 376 | 0.989 | 2.56 | 1.38 | 3.99 | 0.348 | 0.011 | 0.000 | 0.043 |
| sizes_skewed, q6 | 426 | 0.988 | 3.70 | 1.80 | 5.92 | 0.312 | 0.012 | 0.000 | 0.021 |
| Scen. III, q4, s2=0.015 | 14 | 1.000 | 1.86 | 1.29 | 4.00 | 0.321 | 0.000 | 0.000 | 0.000 |
| Scen. III, q4, s2=0.05 | 55 | 1.000 | 2.15 | 1.31 | 4.00 | 0.327 | 0.000 | 0.000 | 0.000 |
| Scen. III, q6, s2=0.015 | 28 | 1.000 | 3.25 | 2.11 | 6.00 | 0.351 | 0.000 | 0.000 | 0.000 |
| Scen. III, q6, s2=0.05 | 100 | 0.980 | 3.51 | 1.96 | 5.99 | 0.328 | 0.020 | 0.000 | 0.000 |
| Scen. IV, q4, s2=0.015 | 33 | 0.939 | 2.52 | 1.21 | 4.00 | 0.303 | 0.061 | 0.000 | 0.000 |
| Scen. IV, q4, s2=0.05 | 174 | 0.966 | 2.10 | 1.06 | 3.99 | 0.267 | 0.034 | 0.000 | 0.000 |
| Scen. IV, q6, s2=0.015 | 73 | 0.986 | 3.37 | 1.48 | 6.00 | 0.247 | 0.014 | 0.000 | 0.000 |
| Scen. IV, q6, s2=0.05 | 210 | 0.986 | 3.29 | 1.62 | 5.98 | 0.273 | 0.014 | 0.000 | 0.005 |
| **pooled** | 4363 | 0.986 | 2.74 | 1.44 | 5.01 | 0.301 | 0.012 | 0.002 | 0.019 |

### Pattern credible sets, level 0.95, "size" prior (all causal SNPs)

| setting | n | coverage | mass | bracket | true | core | possible | patterns | decided | fully decided & right | MAP exact |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| skewed, q4 | 600 | 0.965 | 0.967 | 0.997 | 1.92 | 0.74 | 3.98 | 8.10 | 0.188 | 0.008 | 0.377 |
| skewed, q6 | 600 | 0.845 | 0.959 | 0.972 | 2.58 | 0.98 | 5.86 | 18.09 | 0.187 | 0.005 | 0.290 |
| dominant, q4 | 600 | 0.967 | 0.961 | 0.993 | 1.27 | 0.51 | 3.94 | 7.73 | 0.141 | 0.007 | 0.633 |
| dominant, q6 | 600 | 0.905 | 0.961 | 0.952 | 1.44 | 0.60 | 5.67 | 15.08 | 0.156 | 0.005 | 0.557 |
| equal, q4 | 600 | 0.952 | 0.967 | 0.993 | 2.13 | 0.76 | 4.00 | 7.82 | 0.193 | 0.005 | 0.357 |
| equal, q6 | 600 | 0.873 | 0.959 | 0.973 | 3.09 | 1.14 | 5.92 | 17.85 | 0.202 | 0.005 | 0.243 |
| sizes, q4 | 600 | 0.953 | 0.969 | 0.992 | 2.51 | 0.88 | 4.00 | 7.43 | 0.220 | 0.017 | 0.408 |
| sizes, q6 | 600 | 0.900 | 0.959 | 0.980 | 3.46 | 1.17 | 5.92 | 17.91 | 0.207 | 0.010 | 0.313 |
| sizes_skewed, q4 | 600 | 0.963 | 0.968 | 0.992 | 2.40 | 0.90 | 4.00 | 7.49 | 0.226 | 0.025 | 0.397 |
| sizes_skewed, q6 | 600 | 0.897 | 0.960 | 0.980 | 3.43 | 1.20 | 5.89 | 17.65 | 0.218 | 0.010 | 0.330 |
| Scen. III, q4, s2=0.015 | 150 | 0.880 | 0.962 | 0.980 | 2.05 | 0.37 | 4.00 | 9.53 | 0.092 | 0.000 | 0.227 |
| Scen. III, q4, s2=0.05 | 150 | 0.933 | 0.965 | 1.000 | 1.93 | 0.61 | 4.00 | 8.29 | 0.153 | 0.000 | 0.313 |
| Scen. III, q6, s2=0.015 | 150 | 0.693 | 0.971 | 0.860 | 3.19 | 0.69 | 5.39 | 13.29 | 0.216 | 0.007 | 0.187 |
| Scen. III, q6, s2=0.05 | 150 | 0.827 | 0.964 | 0.940 | 3.16 | 1.32 | 5.90 | 14.21 | 0.237 | 0.000 | 0.267 |
| Scen. IV, q4, s2=0.015 | 300 | 0.893 | 0.963 | 0.990 | 2.08 | 0.29 | 4.00 | 10.07 | 0.073 | 0.000 | 0.210 |
| Scen. IV, q4, s2=0.05 | 300 | 0.947 | 0.966 | 0.987 | 1.97 | 0.67 | 4.00 | 8.03 | 0.168 | 0.000 | 0.327 |
| Scen. IV, q6, s2=0.015 | 300 | 0.720 | 0.965 | 0.877 | 2.95 | 0.42 | 5.57 | 18.92 | 0.142 | 0.000 | 0.150 |
| Scen. IV, q6, s2=0.05 | 300 | 0.863 | 0.958 | 0.983 | 2.99 | 1.04 | 5.95 | 18.95 | 0.182 | 0.000 | 0.277 |
| **pooled** | 7800 | 0.905 | 0.963 | 0.976 | 2.45 | 0.83 | 4.90 | 12.63 | 0.184 | 0.008 | 0.357 |

### Marginal (trait-by-trait) sets, level 0.95, "size" prior (all causal SNPs)

| setting | n | bracket | true | core | possible | decided | core wrong | true missed | fully decided & right |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| skewed, q4 | 600 | 0.993 | 1.92 | 0.75 | 3.98 | 0.194 | 0.005 | 0.002 | 0.010 |
| skewed, q6 | 600 | 0.972 | 2.58 | 1.08 | 5.82 | 0.210 | 0.012 | 0.023 | 0.010 |
| dominant, q4 | 600 | 0.988 | 1.27 | 0.52 | 3.88 | 0.161 | 0.007 | 0.005 | 0.022 |
| dominant, q6 | 600 | 0.940 | 1.44 | 0.68 | 5.50 | 0.196 | 0.027 | 0.047 | 0.015 |
| equal, q4 | 600 | 0.992 | 2.13 | 0.79 | 4.00 | 0.198 | 0.008 | 0.000 | 0.005 |
| equal, q6 | 600 | 0.967 | 3.09 | 1.24 | 5.90 | 0.224 | 0.013 | 0.020 | 0.007 |
| sizes, q4 | 600 | 0.992 | 2.51 | 0.92 | 3.98 | 0.234 | 0.008 | 0.000 | 0.025 |
| sizes, q6 | 600 | 0.973 | 3.46 | 1.29 | 5.91 | 0.230 | 0.015 | 0.015 | 0.012 |
| sizes_skewed, q4 | 600 | 0.992 | 2.40 | 0.93 | 3.99 | 0.234 | 0.008 | 0.000 | 0.027 |
| sizes_skewed, q6 | 600 | 0.975 | 3.43 | 1.32 | 5.88 | 0.241 | 0.010 | 0.015 | 0.015 |
| Scen. III, q4, s2=0.015 | 150 | 0.980 | 2.05 | 0.38 | 4.00 | 0.095 | 0.020 | 0.000 | 0.000 |
| Scen. III, q4, s2=0.05 | 150 | 1.000 | 1.93 | 0.63 | 4.00 | 0.157 | 0.000 | 0.000 | 0.000 |
| Scen. III, q6, s2=0.015 | 150 | 0.847 | 3.19 | 0.75 | 5.39 | 0.228 | 0.060 | 0.133 | 0.007 |
| Scen. III, q6, s2=0.05 | 150 | 0.933 | 3.16 | 1.44 | 5.89 | 0.258 | 0.033 | 0.033 | 0.000 |
| Scen. IV, q4, s2=0.015 | 300 | 0.990 | 2.08 | 0.30 | 4.00 | 0.076 | 0.010 | 0.000 | 0.000 |
| Scen. IV, q4, s2=0.05 | 300 | 0.980 | 1.97 | 0.69 | 4.00 | 0.174 | 0.020 | 0.000 | 0.000 |
| Scen. IV, q6, s2=0.015 | 300 | 0.870 | 2.95 | 0.52 | 5.56 | 0.159 | 0.020 | 0.127 | 0.000 |
| Scen. IV, q6, s2=0.05 | 300 | 0.977 | 2.99 | 1.17 | 5.93 | 0.207 | 0.017 | 0.013 | 0.003 |
| **pooled** | 7800 | 0.972 | 2.45 | 0.90 | 4.88 | 0.201 | 0.013 | 0.018 | 0.012 |

### Calibration by level (selected causal SNPs, "size" prior, pooled)

| level | pattern coverage | pattern mass | pattern bracket | pattern core | pattern possible | marginal bracket | marginal core | marginal possible |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.8 | 0.818 | 0.841 | 0.943 | 1.63 | 4.70 | 0.869 | 1.83 | 4.15 |
| 0.9 | 0.909 | 0.924 | 0.981 | 1.48 | 4.98 | 0.960 | 1.61 | 4.79 |
| 0.95 | 0.953 | 0.964 | 0.990 | 1.36 | 5.06 | 0.986 | 1.44 | 5.01 |

### Calibration by family and q, level 0.95 (selected causal SNPs, "size" prior)

| group | n | coverage | mass | pattern bracket | marginal bracket |
| --- | --- | --- | --- | --- | --- |
| paper scenarios, q4 | 276 | 0.938 | 0.970 | 0.978 | 0.971 |
| paper scenarios, q6 | 411 | 0.925 | 0.959 | 0.990 | 0.985 |
| pattern designs, q4 | 1731 | 0.967 | 0.970 | 0.991 | 0.988 |
| pattern designs, q6 | 1945 | 0.948 | 0.958 | 0.991 | 0.986 |

### Trait calls, level 0.95, "size" prior (selected causal SNPs, all designs)

| method | traits | core | undecided | excluded | n |
| --- | --- | --- | --- | --- | --- |
| pattern | true trait | 0.492 | 0.508 | 0.000 | 11966 |
| pattern | not a true trait | 0.005 | 0.985 | 0.010 | 10198 |
| marginal | true trait | 0.522 | 0.478 | 0.001 | 11966 |
| marginal | not a true trait | 0.006 | 0.967 | 0.027 | 10198 |

### Precision of the calls, level 0.95, "size" prior (selected causal SNPs)

| method | core traits that are true | excluded traits that are not true | undecided traits that are true |
| --- | --- | --- | --- |
| pattern | 0.992 | 0.981 | 0.377 |
| marginal | 0.990 | 0.968 | 0.367 |

### True traits by signal strength z = |b| sqrt(x'x / Sigma_kk), level 0.95, "size" prior (selected causal SNPs)

| z | n | pattern core | pattern excluded | marginal core | marginal excluded | mean P(trait) |
| --- | --- | --- | --- | --- | --- | --- |
| <1 | 2271 | 0.014 | 0.000 | 0.019 | 0.003 | 0.438 |
| 1-2 | 2234 | 0.131 | 0.000 | 0.165 | 0.001 | 0.634 |
| 2-3 | 2340 | 0.453 | 0.000 | 0.511 | 0.000 | 0.857 |
| 3-4 | 2113 | 0.765 | 0.000 | 0.812 | 0.000 | 0.957 |
| 4-6 | 2267 | 0.947 | 0.000 | 0.961 | 0.000 | 0.992 |
| >=6 | 741 | 0.999 | 0.000 | 1.000 | 0.000 | 1.000 |

### "size_trait" vs "size", level 0.95 (selected causal SNPs, pooled)

| model | method | n | coverage | bracket | core | possible | decided | fully decided & right | MAP exact |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| size | pattern | 4363 | 0.953 | 0.990 | 1.36 | 5.06 | 0.277 | 0.011 | 0.444 |
| size | marginal | 4363 |  | 0.986 | 1.44 | 5.01 | 0.301 | 0.019 | 0.444 |
| size_trait | pattern | 4429 | 0.928 | 0.987 | 1.41 | 4.94 | 0.313 | 0.019 | 0.449 |
| size_trait | marginal | 4429 |  | 0.977 | 1.52 | 4.79 | 0.359 | 0.039 | 0.449 |

### How far down do non-causal traits go? P(trait | included) for traits a selected causal SNP does not act on ("size" prior, marginal rows)

| group | n | 10% | median | 90% | < 0.05 | < 0.10 | < 0.20 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| paper scenarios, q4 | 511 | 0.113 | 0.302 | 0.669 | 0.002 | 0.080 | 0.262 |
| paper scenarios, q6 | 1087 | 0.128 | 0.311 | 0.612 | 0.005 | 0.052 | 0.272 |
| pattern designs, q4 | 3052 | 0.085 | 0.274 | 0.588 | 0.032 | 0.128 | 0.337 |
| pattern designs, q6 | 5548 | 0.087 | 0.246 | 0.578 | 0.030 | 0.127 | 0.388 |
| pooled | 10198 | 0.091 | 0.263 | 0.591 | 0.027 | 0.117 | 0.354 |

For comparison, true traits of the same SNPs below each threshold:

| < 0.05 | < 0.10 | < 0.20 |
| --- | --- | --- |
| 0.001 | 0.006 | 0.039 |

### Asymmetric marginal calls: core at P >= 0.95, excluded at P < t (selected causal SNPs, "size" prior)

| t | non-causal traits excluded | true traits excluded | excluded traits that are not true |
| --- | --- | --- | --- |
| 0.05 | 0.027 | 0.001 | 0.968 |
| 0.1 | 0.117 | 0.006 | 0.947 |
| 0.2 | 0.354 | 0.039 | 0.885 |
| 0.3 | 0.566 | 0.091 | 0.841 |

### BFDR core (method = "bfdr") vs the per-pair core, by level

"bfdr" runs on all SNPs selected at BFDR 5%, false positives included; the per-pair
("marginal") rows cover the selected causal SNPs only. "true traits found" is over the
selected causal SNPs for both.

| model | level | per-pair: true traits found | per-pair: false among core | bfdr: true traits found | bfdr: false among core (pooled) | bfdr: mean per-dataset FDP | bfdr: SNPs | bfdr: false-positive SNPs |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| size | 0.8 | 0.642 | 0.037 | 0.818 | 0.212 | 0.183 | 4515 | 152 |
| size | 0.9 | 0.574 | 0.019 | 0.709 | 0.101 | 0.079 | 4515 | 152 |
| size | 0.95 | 0.522 | 0.010 | 0.622 | 0.048 | 0.037 | 4515 | 152 |
| size_trait | 0.8 | 0.673 | 0.053 | 0.855 | 0.234 | 0.199 | 4589 | 160 |
| size_trait | 0.9 | 0.604 | 0.021 | 0.743 | 0.124 | 0.098 | 4589 | 160 |
| size_trait | 0.95 | 0.550 | 0.011 | 0.651 | 0.064 | 0.049 | 4589 | 160 |

### BFDR exclusions (level 0.95, "size"): cells of selected SNPs

| null cells excluded | true cells excluded | true among excluded | null cells in core | true cells in core |
| --- | --- | --- | --- | --- |
| 0.040 | 0.001 | 0.031 | 0.034 | 0.622 |

### BFDR core: true traits found by signal strength z (level 0.95, "size", causal SNPs)

| z | n | per-pair core | bfdr core |
| --- | --- | --- | --- |
| <1 | 2271 | 0.019 | 0.084 |
| 1-2 | 2234 | 0.165 | 0.324 |
| 2-3 | 2340 | 0.511 | 0.697 |
| 3-4 | 2113 | 0.812 | 0.910 |
| 4-6 | 2267 | 0.961 | 0.986 |
| >=6 | 741 | 1.000 | 1.000 |

