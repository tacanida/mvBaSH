# Size x trait-weight pattern prior benchmark

Script: `legacy/sim/benchmark_size_trait.R` (design in its header). Tables
from `summarize_benchmark_size_trait.R`. 20 settings (5 pattern designs x
q in {4, 6} x 5 or 15 causal SNPs), 30 datasets each, 5 models per dataset.
The first four designs use the same datasets as `benchmark_trait_rates.md`.

## Findings

1. **`"size_trait"` is the robust option.** Exact recovery of all causal
   SNPs, paired against `"size"`:
   * skewed rates: +6.0 points (SE 1.0)
   * one dominant trait: +11.3 (1.3)
   * uniform sizes with skewed traits: +3.4 (1.0)
   * equal rates: −1.8 (0.7)
   * uniform sizes: −1.8 (0.8)

   Pooled: +3.4 (0.5). Its worst case against `"size"` is about −2 points,
   where `"trait"` loses 8.
2. **Against `"trait"`, it trades peak gains for robustness.** It is 4.3
   points worse in the skewed design (SE 1.0), which is `"trait"`'s own
   model, and 1.8 worse with a dominant trait. It is 6.6 better with uniform
   sizes and 2.1 better (SE 1.5) in the mixed design. Pooled, the two tie
   (+0.2).

   `"trait"` gains more in its own designs for a reason. There the number of
   traits a SNP hits carries information about the rates, and `"trait"`
   uses that link. `"size_trait"` learns the size distribution and the
   weights separately.
3. **In the mixed design it was built for, the gain is modest:** +3.4 vs
   `"size"`. The cause is the default `trait_sd = 1`, which shrinks the
   weights hard. A true weight of 0.82 is estimated at 0.43 with 15 causal
   SNPs.
4. **`trait_sd = 1` is too tight for these designs; 2 is better calibrated,
   and 2 is now the default.** Findings 1–3 and tables 1–9 use 1 (model
   `size_trait`); table 10 has `size_trait_sd2`.
   * The 95% intervals of the weights cover the truth 65% of the time with
     `trait_sd = 1`, and 0% in the dominant design, whose true weight ratio
     of about 170 is far outside the prior.
   * With `trait_sd = 2`, coverage is 97%. Exact recovery rises by 1.8–2.7
     points in the three skewed designs, falls by 2.7 with equal rates, and
     gains +0.6 (SE 0.4) pooled.
   * `trait_sd = 0.5` is worse everywhere except equal rates (pooled −1.6).
   * The designs here are deliberately extreme. With milder real trait
     differences the gap between 1 and 2 would shrink.
   * With `trait_sd = 2`, the paired differences in exact recovery (SE in
     brackets) are:

     | design | vs `"size"` | vs `"trait"` |
     |---|---|---|
     | one dominant trait | +14.0 (1.3) | +0.9 (0.8) |
     | skewed rates | +7.8 (1.3) | −2.5 (1.0) |
     | uniform sizes, skewed traits | +5.6 (1.3) | +4.3 (1.5) |
     | uniform sizes | −2.5 (1.1) | +5.9 (1.4) |
     | equal rates | −4.5 (1.0) | −4.3 (1.0) |
     | pooled | +4.1 (0.6) | |

     Its worst case against `"size"` is equal rates, where the looser prior
     lets the weights chase noise.
5. **Predictor-level selection is unchanged:** AUC 0.932 vs 0.929, power
   0.588 vs 0.584, FDP 0.022 vs 0.022. Cell-level AUC is 0.940 vs 0.932.
   Single-trait SNPs are recovered best by `"size_trait"` (0.75, against
   0.67 and 0.69).
6. **Calibration.** Its reported subset probabilities are closest to its
   achieved accuracy in the uniform-size designs: 0.39 reported, 0.35
   achieved, and 0.43 vs 0.41. Like `"trait"`, it under-states its accuracy
   with a dominant trait (0.59 reported, 0.72 achieved).
7. **Mixing and cost.** The median minimum ESS of the weights is 590 per
   2000 draws (314 with `trait_sd = 2`), with no MH step and no tuning. The
   size weights and s² mix as under `"size"`. Run time is the same as
   `"size"`.

Datasets: 600; causal SNPs per model: 6000 (3676 in the common set selected by "size" at BFDR 5%).

### 1. Exact recovery (MAP), all causal SNPs

| | size | trait | size_trait |
|---|---|---|---|
| skewed, q4, 5 causal | 0.460 | 0.560 | 0.493 |
| skewed, q4, 15 causal | 0.349 | 0.513 | 0.484 |
| skewed, q6, 5 causal | 0.313 | 0.380 | 0.320 |
| skewed, q6, 15 causal | 0.282 | 0.362 | 0.347 |
| dominant, q4, 5 causal | 0.593 | 0.727 | 0.707 |
| dominant, q4, 15 causal | 0.647 | 0.842 | 0.796 |
| dominant, q6, 5 causal | 0.620 | 0.633 | 0.693 |
| dominant, q6, 15 causal | 0.536 | 0.718 | 0.653 |
| equal, q4, 5 causal | 0.347 | 0.320 | 0.333 |
| equal, q4, 15 causal | 0.360 | 0.351 | 0.333 |
| equal, q6, 5 causal | 0.233 | 0.240 | 0.213 |
| equal, q6, 15 causal | 0.247 | 0.267 | 0.233 |
| sizes, q4, 5 causal | 0.400 | 0.347 | 0.373 |
| sizes, q4, 15 causal | 0.411 | 0.338 | 0.402 |
| sizes, q6, 5 causal | 0.327 | 0.207 | 0.293 |
| sizes, q6, 15 causal | 0.309 | 0.220 | 0.307 |
| sizes_skewed, q4, 5 causal | 0.487 | 0.513 | 0.493 |
| sizes_skewed, q4, 15 causal | 0.367 | 0.436 | 0.418 |
| sizes_skewed, q6, 5 causal | 0.313 | 0.280 | 0.340 |
| sizes_skewed, q6, 15 causal | 0.336 | 0.327 | 0.389 |
| **pooled** | 0.391 | 0.433 | 0.434 | 

### 2. Exact recovery (MAP), common set of selected causal SNPs

| | size | trait | size_trait |
|---|---|---|---|
| skewed, q4, 5 causal | 0.565 | 0.623 | 0.551 |
| skewed, q4, 15 causal | 0.456 | 0.598 | 0.544 |
| skewed, q6, 5 causal | 0.463 | 0.575 | 0.500 |
| skewed, q6, 15 causal | 0.342 | 0.444 | 0.396 |
| dominant, q4, 5 causal | 0.794 | 0.841 | 0.841 |
| dominant, q4, 15 causal | 0.795 | 0.868 | 0.836 |
| dominant, q6, 5 causal | 0.827 | 0.773 | 0.840 |
| dominant, q6, 15 causal | 0.679 | 0.781 | 0.730 |
| equal, q4, 5 causal | 0.522 | 0.522 | 0.522 |
| equal, q4, 15 causal | 0.413 | 0.416 | 0.389 |
| equal, q6, 5 causal | 0.290 | 0.323 | 0.280 |
| equal, q6, 15 causal | 0.308 | 0.338 | 0.289 |
| sizes, q4, 5 causal | 0.597 | 0.468 | 0.532 |
| sizes, q4, 15 causal | 0.475 | 0.405 | 0.472 |
| sizes, q6, 5 causal | 0.343 | 0.232 | 0.333 |
| sizes, q6, 15 causal | 0.355 | 0.263 | 0.340 |
| sizes_skewed, q4, 5 causal | 0.592 | 0.605 | 0.592 |
| sizes_skewed, q4, 15 causal | 0.447 | 0.490 | 0.480 |
| sizes_skewed, q6, 5 causal | 0.387 | 0.333 | 0.398 |
| sizes_skewed, q6, 15 causal | 0.387 | 0.378 | 0.426 |
| **pooled** | 0.461 | 0.478 | 0.478 | 

### 3. Paired difference in exact recovery, all causal SNPs (mean, SE over datasets)

| | size_trait - size | se | size_trait - trait | se | trait - size | se |
|---|---|---|---|---|---|---|
| skewed | 0.060 | 0.010 | -0.043 | 0.010 | 0.103 | 0.012 |
| dominant | 0.113 | 0.013 | -0.018 | 0.010 | 0.131 | 0.015 |
| equal | -0.018 | 0.007 | -0.016 | 0.010 | -0.002 | 0.011 |
| sizes | -0.018 | 0.008 | 0.066 | 0.012 | -0.084 | 0.014 |
| sizes_skewed | 0.034 | 0.010 | 0.021 | 0.015 | 0.013 | 0.018 |
| all | 0.034 | 0.005 | 0.002 | 0.006 | 0.032 | 0.007 | 

Same, common set of selected causal SNPs:

| | size_trait - size | se | size_trait - trait | se |
|---|---|---|---|---|
| skewed | 0.041 | 0.011 | -0.055 | 0.014 |
| dominant | 0.038 | 0.011 | 0.012 | 0.017 |
| equal | -0.013 | 0.011 | -0.032 | 0.019 |
| sizes | -0.016 | 0.012 | 0.083 | 0.022 |
| sizes_skewed | 0.028 | 0.012 | 0.024 | 0.021 |
| all | 0.015 | 0.005 | 0.007 | 0.009 | 

### 4. Mean Jaccard (MAP), all causal SNPs, by design

| | size | trait | size_trait |
|---|---|---|---|
| skewed | 0.610 | 0.708 | 0.681 |
| dominant | 0.697 | 0.858 | 0.822 |
| equal | 0.600 | 0.593 | 0.588 |
| sizes | 0.643 | 0.607 | 0.642 |
| sizes_skewed | 0.636 | 0.691 | 0.678 |
| **pooled** | 0.637 | 0.692 | 0.682 | 

### 5. Cell-level AUC of P(B_jk != 0), by design

| | size | trait | size_trait |
|---|---|---|---|
| skewed | 0.924 | 0.941 | 0.938 |
| dominant | 0.886 | 0.923 | 0.916 |
| equal | 0.939 | 0.937 | 0.935 |
| sizes | 0.958 | 0.955 | 0.956 |
| sizes_skewed | 0.953 | 0.955 | 0.955 |
| **pooled** | 0.932 | 0.942 | 0.940 | 

### 6. Predictor level, pooled over settings

| | auc | power | fdp | n_sel |
|---|---|---|---|---|
| size | 0.929 | 0.584 | 0.022 | 6.352 |
| trait | 0.935 | 0.593 | 0.025 | 6.463 |
| size_trait | 0.932 | 0.588 | 0.022 | 6.427 | 

### 7. Calibration: mean reported P(chosen subset) vs. exact rate, all causal SNPs

| | size prob | trait prob | size_trait prob | size exact | trait exact | size_trait exact |
|---|---|---|---|---|---|---|
| skewed | 0.388 | 0.455 | 0.430 | 0.333 | 0.446 | 0.413 |
| dominant | 0.485 | 0.615 | 0.592 | 0.595 | 0.755 | 0.718 |
| equal | 0.378 | 0.360 | 0.379 | 0.300 | 0.302 | 0.281 |
| sizes | 0.385 | 0.349 | 0.389 | 0.361 | 0.278 | 0.349 |
| sizes_skewed | 0.396 | 0.416 | 0.432 | 0.363 | 0.385 | 0.407 | 

### 8. Exact recovery by true subset size, all causal SNPs, pooled

| | size | trait | size_trait |
|---|---|---|---|
| 1 | 0.669 | 0.686 | 0.753 |
| 2 | 0.310 | 0.422 | 0.342 |
| 3 | 0.191 | 0.314 | 0.221 |
| 4 | 0.270 | 0.223 | 0.288 |
| 5 | 0.057 | 0.138 | 0.085 |
| 6 | 0.592 | 0.136 | 0.559 | 

### 9. Recovery of the relative trait weights lambda_k / sum(lambda)

For "trait", the normalised odds of its rates. Mean absolute error of the posterior mean and 95% interval coverage, by design and number of causal SNPs:

| | trait abs err | trait coverage | size_trait abs err | size_trait coverage | size_trait_sd2 abs err | size_trait_sd2 coverage |
|---|---|---|---|---|---|---|
| skewed, 5 causal | 0.158 | 0.987 | 0.184 | 0.590 | 0.154 | 0.997 |
| skewed, 15 causal | 0.117 | 0.993 | 0.145 | 0.670 | 0.111 | 0.993 |
| dominant, 5 causal | 0.176 | 0.883 | 0.233 | 0.000 | 0.167 | 0.887 |
| dominant, 15 causal | 0.084 | 0.963 | 0.153 | 0.023 | 0.084 | 0.950 |
| equal, 5 causal | 0.088 | 0.980 | 0.048 | 1.000 | 0.090 | 0.983 |
| equal, 15 causal | 0.092 | 0.943 | 0.062 | 0.997 | 0.106 | 0.940 |
| sizes, 5 causal | 0.086 | 1.000 | 0.046 | 1.000 | 0.087 | 1.000 |
| sizes, 15 causal | 0.085 | 0.963 | 0.056 | 1.000 | 0.097 | 0.967 |
| sizes_skewed, 5 causal | 0.180 | 0.950 | 0.198 | 0.560 | 0.181 | 0.977 |
| sizes_skewed, 15 causal | 0.131 | 0.977 | 0.152 | 0.657 | 0.119 | 0.987 | 

Posterior mean weights by trait, q = 4 ("size_trait", trait_sd = 1 and 2):

skewed

| | trait1 | trait2 | trait3 | trait4 |
|---|---|---|---|---|
| true | 0.82 | 0.14 | 0.04 | 0.01 |
| size_trait, 5 causal | 0.34 | 0.25 | 0.22 | 0.18 |
| size_trait, 15 causal | 0.45 | 0.31 | 0.14 | 0.11 |
| size_trait_sd2, 5 causal | 0.42 | 0.24 | 0.20 | 0.13 |
| size_trait_sd2, 15 causal | 0.55 | 0.32 | 0.08 | 0.05 |

dominant

| | trait1 | trait2 | trait3 | trait4 |
|---|---|---|---|---|
| true | 0.98 | 0.01 | 0.01 | 0.01 |
| size_trait, 5 causal | 0.42 | 0.20 | 0.19 | 0.20 |
| size_trait, 15 causal | 0.66 | 0.12 | 0.11 | 0.11 |
| size_trait_sd2, 5 causal | 0.56 | 0.16 | 0.13 | 0.15 |
| size_trait_sd2, 15 causal | 0.81 | 0.06 | 0.06 | 0.06 |

sizes_skewed

| | trait1 | trait2 | trait3 | trait4 |
|---|---|---|---|---|
| true | 0.82 | 0.14 | 0.04 | 0.01 |
| size_trait, 5 causal | 0.32 | 0.26 | 0.23 | 0.19 |
| size_trait, 15 causal | 0.43 | 0.30 | 0.16 | 0.11 |
| size_trait_sd2, 5 causal | 0.39 | 0.26 | 0.21 | 0.14 |
| size_trait_sd2, 15 causal | 0.52 | 0.31 | 0.11 | 0.06 |

### 10. Sensitivity to trait_sd

Exact recovery (MAP), all causal SNPs, by design:

| | size_trait_sd05 | size_trait | size_trait_sd2 |
|---|---|---|---|
| skewed | 0.379 | 0.413 | 0.430 |
| dominant | 0.671 | 0.718 | 0.747 |
| equal | 0.296 | 0.281 | 0.253 |
| sizes | 0.351 | 0.349 | 0.335 |
| sizes_skewed | 0.379 | 0.407 | 0.427 |
| **pooled** | 0.415 | 0.434 | 0.438 | 

Paired differences against trait_sd = 1:

| | sd 0.5 - sd 1 | se | sd 2 - sd 1 | se |
|---|---|---|---|---|
| skewed | -0.023 | 0.008 | 0.018 | 0.008 |
| dominant | -0.054 | 0.010 | 0.027 | 0.008 |
| equal | 0.013 | 0.006 | -0.027 | 0.007 |
| sizes | 0.004 | 0.007 | -0.007 | 0.009 |
| sizes_skewed | -0.023 | 0.008 | 0.022 | 0.009 |
| all | -0.016 | 0.004 | 0.006 | 0.004 |

Weight recovery pooled over designs:

| | abs_err | coverage |
|---|---|---|
| size_trait_sd05 | 0.140 | 0.508 |
| size_trait | 0.128 | 0.650 |
| size_trait_sd2 | 0.120 | 0.968 |

### 11. Mixing and cost (median per fit)

| | ESS s2 /2000 | ESS w1 /2000 | min ESS of rates/weights /2000 | run time (s) |
|---|---|---|---|---|
| size | 735.7 | 475.9 | NA | 4.2 |
| trait | 769.2 | 431.7 | 382.3 | 4.2 |
| size_trait | 738.4 | 474.8 | 590.2 | 4.2 |
| size_trait_sd05 | 749.8 | 484.2 | 1030.7 | 4.1 |
| size_trait_sd2 | 711.7 | 476.5 | 313.8 | 4.3 | 

Run time by q (median, s):

| | size | trait | size_trait |
|---|---|---|---|
| 4 | 3.03 | 3.09 | 3.10 |
| 6 | 5.92 | 6.01 | 6.04 | 
