# Trait-rate pattern prior benchmark

Script: `legacy/sim/benchmark_trait_rates.R` (design in its header); tables
from `summarize_benchmark_trait_rates.R`. 16 settings (4 pattern designs x
q in {4, 6} x 5 or 15 causal SNPs), 30 datasets each, 6 models per dataset.

## Findings

1. **When the traits differ in how often they are hit, `"trait"` is much
   better.** Exact recovery of all causal SNPs, paired against `"size"`:
   +10.3 points (SE 1.2) in the skewed design and +13.1 (SE 1.5) in the
   dominant-trait design. Jaccard improves by 0.06–0.19 there.
   Cell-level AUC rises by 0.01–0.04. The gain is larger with 15 causal SNPs
   than with 5, because the rates are learned from the causal SNPs.
2. **With equal rates it is neutral** (−0.2 points, SE 1.1, vs `"size"`).
   Learning q rates instead of one costs nothing measurable.
3. **It loses when sizes are uniform on 1..q**, by −8.4 points (SE 1.4) vs
   `"size"` and −4.1 vs `"independent"`. A product of Bernoullis cannot give
   high probability both to one-trait patterns and to all-trait patterns,
   and it shrinks all-trait SNPs towards smaller subsets: exact recovery at
   true size 6 is 0.17 vs 0.62 for `"size"` (table 8).
4. **Pooled over these four designs:** +3.7 points (SE 0.8) vs `"size"`,
   +3.8 vs `"independent"`, +4.1 vs `"paper"`. This pooled number depends on
   the mix of designs, which here is two favourable, one neutral and one
   unfavourable, so it should not be read as a general gain.
5. **Predictor-level selection is unchanged or slightly better:** AUC 0.932
   vs 0.926, power 0.583 vs 0.572, FDP 0.024 vs 0.021. The posterior of s²
   does not depend on the pattern prior.
6. **The rates are interpretable, but only with enough causal SNPs.** With
   15 causal SNPs the posterior means rank the traits correctly. They are
   shrunk towards 0.5: a true 0.95 is estimated at 0.76–0.80, and a true
   0.10 at 0.17–0.24. With 5 causal SNPs the 95% intervals are about 0.8
   wide, so the rates are mostly prior. Coverage of the generating rate is
   94–100%.
7. **The Beta prior on the rates hardly matters for recovery.** Pooled exact
   recovery is 0.437, 0.445 and 0.443 under Beta(0.5, 0.5), Beta(1, 1) and
   Beta(2, 2). Beta(2, 2) under-covers the rates with 5 causal SNPs (87%).
   Beta(0.5, 0.5) mixes worst (median min ESS 254 per 2000). Beta(1, 1)
   stays the default.
8. **The data augmentation mixes well and costs nothing.** The median
   minimum ESS of the rates is 383 per 2000 draws, against 504 for the size
   weights and 154 for `"independent"`'s π_ω under its MH step. Run time
   equals `"size"`'s. It has no tuning parameters and no MH step.
9. **Calibration.** `"trait"` under-states its own accuracy where it does
   well: in the dominant design it reports 0.62 and achieves 0.76. It
   over-states it in the sizes design (0.35 reported, 0.28 achieved).
   `"paper"` and `"independent"` over-state theirs in the skewed design
   (0.45 reported, 0.35 achieved).

Datasets: 480; causal SNPs per model: 4800 (2874 in the common set selected by "size" at BFDR 5%).

### 1. Exact recovery (MAP), all causal SNPs

| | paper | independent | size | trait |
|---|---|---|---|---|
| skewed, q4, 5 causal | 0.420 | 0.460 | 0.460 | 0.560 |
| skewed, q4, 15 causal | 0.369 | 0.360 | 0.349 | 0.513 |
| skewed, q6, 5 causal | 0.313 | 0.313 | 0.313 | 0.380 |
| skewed, q6, 15 causal | 0.313 | 0.316 | 0.282 | 0.362 |
| dominant, q4, 5 causal | 0.613 | 0.600 | 0.593 | 0.727 |
| dominant, q4, 15 causal | 0.660 | 0.660 | 0.647 | 0.842 |
| dominant, q6, 5 causal | 0.633 | 0.653 | 0.620 | 0.633 |
| dominant, q6, 15 causal | 0.527 | 0.544 | 0.536 | 0.718 |
| equal, q4, 5 causal | 0.320 | 0.333 | 0.347 | 0.320 |
| equal, q4, 15 causal | 0.376 | 0.378 | 0.360 | 0.351 |
| equal, q6, 5 causal | 0.253 | 0.267 | 0.233 | 0.240 |
| equal, q6, 15 causal | 0.264 | 0.264 | 0.247 | 0.267 |
| sizes, q4, 5 causal | 0.380 | 0.373 | 0.400 | 0.347 |
| sizes, q4, 15 causal | 0.380 | 0.358 | 0.411 | 0.338 |
| sizes, q6, 5 causal | 0.273 | 0.273 | 0.327 | 0.207 |
| sizes, q6, 15 causal | 0.276 | 0.269 | 0.309 | 0.220 |
| **pooled** | 0.397 | 0.398 | 0.397 | 0.445 | 

### 2. Exact recovery (MAP), common set of selected causal SNPs

| | paper | independent | size | trait |
|---|---|---|---|---|
| skewed, q4, 5 causal | 0.551 | 0.551 | 0.565 | 0.623 |
| skewed, q4, 15 causal | 0.467 | 0.479 | 0.456 | 0.598 |
| skewed, q6, 5 causal | 0.500 | 0.500 | 0.463 | 0.575 |
| skewed, q6, 15 causal | 0.383 | 0.380 | 0.342 | 0.444 |
| dominant, q4, 5 causal | 0.810 | 0.794 | 0.794 | 0.841 |
| dominant, q4, 15 causal | 0.808 | 0.808 | 0.795 | 0.868 |
| dominant, q6, 5 causal | 0.813 | 0.840 | 0.827 | 0.773 |
| dominant, q6, 15 causal | 0.709 | 0.709 | 0.679 | 0.781 |
| equal, q4, 5 causal | 0.522 | 0.507 | 0.522 | 0.522 |
| equal, q4, 15 causal | 0.436 | 0.433 | 0.413 | 0.416 |
| equal, q6, 5 causal | 0.323 | 0.333 | 0.290 | 0.323 |
| equal, q6, 15 causal | 0.323 | 0.326 | 0.308 | 0.338 |
| sizes, q4, 5 causal | 0.519 | 0.519 | 0.597 | 0.468 |
| sizes, q4, 15 causal | 0.449 | 0.425 | 0.475 | 0.405 |
| sizes, q6, 5 causal | 0.283 | 0.283 | 0.343 | 0.232 |
| sizes, q6, 15 causal | 0.322 | 0.311 | 0.355 | 0.263 |
| **pooled** | 0.473 | 0.470 | 0.469 | 0.490 | 

### 3. Paired difference in exact recovery, all causal SNPs (mean, SE over datasets)

| | trait - size | se | trait - independent | se | trait - paper | se |
|---|---|---|---|---|---|---|
| dominant | 0.131 | 0.015 | 0.116 | 0.015 | 0.122 | 0.016 |
| equal | -0.002 | 0.011 | -0.016 | 0.012 | -0.009 | 0.011 |
| sizes | -0.084 | 0.014 | -0.041 | 0.014 | -0.049 | 0.013 |
| skewed | 0.103 | 0.012 | 0.092 | 0.013 | 0.100 | 0.014 |
| all | 0.037 | 0.008 | 0.038 | 0.007 | 0.041 | 0.008 | 

### 4. Mean Jaccard (MAP), all causal SNPs

| | paper | independent | size | trait |
|---|---|---|---|---|
| skewed, q4, 5 causal | 0.637 | 0.663 | 0.671 | 0.732 |
| skewed, q4, 15 causal | 0.610 | 0.602 | 0.601 | 0.740 |
| skewed, q6, 5 causal | 0.615 | 0.607 | 0.623 | 0.673 |
| skewed, q6, 15 causal | 0.605 | 0.608 | 0.595 | 0.680 |
| dominant, q4, 5 causal | 0.707 | 0.696 | 0.688 | 0.822 |
| dominant, q4, 15 causal | 0.739 | 0.736 | 0.731 | 0.912 |
| dominant, q6, 5 causal | 0.734 | 0.751 | 0.735 | 0.785 |
| dominant, q6, 15 causal | 0.634 | 0.652 | 0.654 | 0.841 |
| equal, q4, 5 causal | 0.566 | 0.581 | 0.599 | 0.553 |
| equal, q4, 15 causal | 0.621 | 0.630 | 0.620 | 0.609 |
| equal, q6, 5 causal | 0.575 | 0.585 | 0.581 | 0.569 |
| equal, q6, 15 causal | 0.602 | 0.601 | 0.586 | 0.598 |
| sizes, q4, 5 causal | 0.628 | 0.619 | 0.654 | 0.631 |
| sizes, q4, 15 causal | 0.662 | 0.651 | 0.674 | 0.631 |
| sizes, q6, 5 causal | 0.615 | 0.622 | 0.633 | 0.571 |
| sizes, q6, 15 causal | 0.607 | 0.595 | 0.612 | 0.588 |
| **pooled** | 0.635 | 0.636 | 0.638 | 0.692 | 

### 5. Cell-level AUC of P(B_jk != 0), all p x q cells

| | paper | independent | size | trait |
|---|---|---|---|---|
| skewed, q4, 5 causal | 0.916 | 0.915 | 0.910 | 0.932 |
| skewed, q4, 15 causal | 0.922 | 0.923 | 0.923 | 0.944 |
| skewed, q6, 5 causal | 0.919 | 0.925 | 0.922 | 0.936 |
| skewed, q6, 15 causal | 0.944 | 0.945 | 0.942 | 0.954 |
| dominant, q4, 5 causal | 0.868 | 0.866 | 0.870 | 0.901 |
| dominant, q4, 15 causal | 0.921 | 0.921 | 0.917 | 0.952 |
| dominant, q6, 5 causal | 0.888 | 0.887 | 0.873 | 0.910 |
| dominant, q6, 15 causal | 0.897 | 0.894 | 0.881 | 0.929 |
| equal, q4, 5 causal | 0.877 | 0.892 | 0.893 | 0.895 |
| equal, q4, 15 causal | 0.950 | 0.948 | 0.949 | 0.945 |
| equal, q6, 5 causal | 0.959 | 0.954 | 0.957 | 0.955 |
| equal, q6, 15 causal | 0.957 | 0.955 | 0.957 | 0.952 |
| sizes, q4, 5 causal | 0.943 | 0.949 | 0.949 | 0.944 |
| sizes, q4, 15 causal | 0.956 | 0.956 | 0.958 | 0.955 |
| sizes, q6, 5 causal | 0.960 | 0.954 | 0.956 | 0.957 |
| sizes, q6, 15 causal | 0.970 | 0.966 | 0.969 | 0.964 |
| **pooled** | 0.928 | 0.928 | 0.927 | 0.939 | 

### 6. Predictor level, pooled over settings

| | auc | power | fdp | n_sel |
|---|---|---|---|---|
| paper | 0.926 | 0.572 | 0.021 | 6.179 |
| independent | 0.926 | 0.575 | 0.025 | 6.269 |
| size | 0.926 | 0.572 | 0.021 | 6.198 |
| trait | 0.932 | 0.583 | 0.024 | 6.344 | 

### 7. Calibration: mean reported P(chosen subset) vs. exact rate, all causal SNPs, by design

| | paper prob | independent prob | size prob | trait prob | paper exact | independent exact | size exact | trait exact |
|---|---|---|---|---|---|---|---|---|
| skewed | 0.453 | 0.430 | 0.388 | 0.455 | 0.347 | 0.350 | 0.333 | 0.446 |
| dominant | 0.585 | 0.569 | 0.485 | 0.615 | 0.601 | 0.608 | 0.595 | 0.755 |
| equal | 0.400 | 0.389 | 0.378 | 0.360 | 0.312 | 0.316 | 0.300 | 0.302 |
| sizes | 0.386 | 0.378 | 0.385 | 0.349 | 0.328 | 0.316 | 0.361 | 0.278 | 

### 8. Exact recovery by true subset size, all causal SNPs, pooled over designs and q

| | paper | independent | size | trait |
|---|---|---|---|---|
| 1 | 0.663 | 0.666 | 0.674 | 0.709 |
| 2 | 0.315 | 0.317 | 0.314 | 0.407 |
| 3 | 0.216 | 0.215 | 0.186 | 0.288 |
| 4 | 0.252 | 0.250 | 0.249 | 0.214 |
| 5 | 0.122 | 0.110 | 0.061 | 0.140 |
| 6 | 0.374 | 0.374 | 0.617 | 0.165 | 

### 9. Trait-rate recovery ("trait" model, Beta(1, 1))

| | err | width | cov_true | cov_real | rmse |
|---|---|---|---|---|---|
| skewed, q4, 5 causal | -0.006 | 0.818 | 0.983 | 0.667 | 0.234 |
| skewed, q4, 15 causal | -0.008 | 0.616 | 0.975 | 0.892 | 0.161 |
| skewed, q6, 5 causal | 0.030 | 0.792 | 1.000 | 0.628 | 0.210 |
| skewed, q6, 15 causal | 0.004 | 0.553 | 0.978 | 0.833 | 0.152 |
| dominant, q4, 5 causal | 0.097 | 0.796 | 0.942 | 0.342 | 0.271 |
| dominant, q4, 15 causal | 0.010 | 0.512 | 0.992 | 0.592 | 0.147 |
| dominant, q6, 5 causal | 0.144 | 0.759 | 0.961 | 0.356 | 0.244 |
| dominant, q6, 15 causal | 0.075 | 0.549 | 0.961 | 0.639 | 0.165 |
| equal, q4, 5 causal | -0.002 | 0.830 | 0.992 | 0.925 | 0.153 |
| equal, q4, 15 causal | 0.018 | 0.696 | 0.967 | 0.983 | 0.152 |
| equal, q6, 5 causal | -0.011 | 0.819 | 1.000 | 0.922 | 0.152 |
| equal, q6, 15 causal | 0.036 | 0.667 | 0.989 | 0.994 | 0.160 | 

Posterior mean of each rate by trait (skewed and dominant designs, Beta(1, 1)):

skewed, q = 4

| | trait1 | trait2 | trait3 | trait4 |
|---|---|---|---|---|
| true | 0.90 | 0.60 | 0.30 | 0.10 |
| 5 causal | 0.64 | 0.49 | 0.43 | 0.33 |
| 15 causal | 0.73 | 0.60 | 0.31 | 0.23 |

skewed, q = 6

| | trait1 | trait2 | trait3 | trait4 | trait5 | trait6 |
|---|---|---|---|---|---|---|
| true | 0.90 | 0.70 | 0.50 | 0.30 | 0.15 | 0.05 |
| 5 causal | 0.68 | 0.58 | 0.50 | 0.38 | 0.36 | 0.28 |
| 15 causal | 0.76 | 0.66 | 0.50 | 0.36 | 0.21 | 0.14 |

dominant, q = 4

| | trait1 | trait2 | trait3 | trait4 |
|---|---|---|---|---|
| true | 0.95 | 0.10 | 0.10 | 0.10 |
| 5 causal | 0.66 | 0.33 | 0.31 | 0.34 |
| 15 causal | 0.76 | 0.18 | 0.17 | 0.18 |

dominant, q = 6

| | trait1 | trait2 | trait3 | trait4 | trait5 | trait6 |
|---|---|---|---|---|---|---|
| true | 0.95 | 0.10 | 0.10 | 0.10 | 0.10 | 0.10 |
| 5 causal | 0.73 | 0.32 | 0.30 | 0.29 | 0.35 | 0.31 |
| 15 causal | 0.80 | 0.24 | 0.24 | 0.20 | 0.22 | 0.21 |

### 10. Sensitivity to the Beta prior on the rates

Exact recovery (MAP), all causal SNPs:

| | trait_b05 | trait | trait_b22 |
|---|---|---|---|
| skewed, q4, 5 causal | 0.580 | 0.560 | 0.560 |
| skewed, q4, 15 causal | 0.520 | 0.513 | 0.509 |
| skewed, q6, 5 causal | 0.393 | 0.380 | 0.340 |
| skewed, q6, 15 causal | 0.362 | 0.362 | 0.353 |
| dominant, q4, 5 causal | 0.720 | 0.727 | 0.707 |
| dominant, q4, 15 causal | 0.836 | 0.842 | 0.820 |
| dominant, q6, 5 causal | 0.707 | 0.633 | 0.640 |
| dominant, q6, 15 causal | 0.722 | 0.718 | 0.669 |
| equal, q4, 5 causal | 0.293 | 0.320 | 0.347 |
| equal, q4, 15 causal | 0.313 | 0.351 | 0.367 |
| equal, q6, 5 causal | 0.253 | 0.240 | 0.253 |
| equal, q6, 15 causal | 0.209 | 0.267 | 0.262 |
| sizes, q4, 5 causal | 0.333 | 0.347 | 0.367 |
| sizes, q4, 15 causal | 0.342 | 0.338 | 0.362 |
| sizes, q6, 5 causal | 0.207 | 0.207 | 0.267 |
| sizes, q6, 15 causal | 0.196 | 0.220 | 0.222 |
| **pooled** | 0.437 | 0.445 | 0.443 | 

Rate recovery pooled over the product-Bernoulli designs, by number of causal SNPs:

| | abs_err | width | cov_true |
|---|---|---|---|
| trait_b05, 5 causal | 0.175 | 0.831 | 0.983 |
| trait, 5 causal | 0.180 | 0.800 | 0.981 |
| trait_b22, 5 causal | 0.193 | 0.713 | 0.866 |
| trait_b05, 15 causal | 0.131 | 0.604 | 0.972 |
| trait, 15 causal | 0.126 | 0.597 | 0.977 |
| trait_b22, 15 causal | 0.139 | 0.565 | 0.924 | 

### 11. Mixing and cost (median per fit)

| | ESS s2 /2000 | ESS pi_omega /2000 | min ESS pi_k /2000 | run time (s) |
|---|---|---|---|---|
| paper | 925.0 | 125.9 | NA | 3.2 |
| independent | 815.2 | 153.6 | NA | 4.2 |
| size | 754.9 | 504.1 | NA | 4.2 |
| trait | 779.3 | 418.0 | 383.5 | 4.2 |
| trait_b05 | 758.1 | 300.4 | 254.3 | 4.3 |
| trait_b22 | 790.0 | 607.9 | 544.2 | 4.3 | 

Run time by q (median, s):

| | paper | independent | size | trait |
|---|---|---|---|---|
| 4 | 2.42 | 3.12 | 3.09 | 3.19 |
| 6 | 4.65 | 6.05 | 5.98 | 6.07 | 

Posterior mean s2 (median over fits) by design:

| | paper | independent | size | trait |
|---|---|---|---|---|
| dominant | 0.0508 | 0.0473 | 0.0463 | 0.0458 |
| equal | 0.0331 | 0.0335 | 0.0329 | 0.0336 |
| sizes | 0.0309 | 0.0309 | 0.0314 | 0.0312 |
| skewed | 0.0364 | 0.0361 | 0.0360 | 0.0352 | 
