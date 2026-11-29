# Slab options: benchmark

Script: `benchmark_slabs.R`. Results are in `benchmark_slabs.rds` and all
tables in `benchmark_slabs_tables.md`.

**Design.**
* 8 settings × 40 datasets: n = 500, p = 100, residual correlation 0.66,
  true subset sizes uniform on 1..q.
* How the causal effects are correlated across traits:
  * **sigma**: like the residuals (0.66), the simulator's default.
  * **indep**: uncorrelated.
  * **partial**: correlation 0.3.
* Settings 1–6 are the datasets of `diagnose_subsets.R`.
* Each dataset gets one fit per slab (`"sigma"`, `"diag"`, `"mix"`), all with
  the default `"size"` pattern prior: 3000 iterations, 1000 burn-in, the same
  seed.
* Scoring: MAP best subsets, on the causal SNPs selected at BFDR 5% by the
  `"sigma"` fit.

## Exact recovery (selected causal SNPs)

| setting | sigma | diag | mix | λ (mix), posterior mean |
|---|---|---|---|---|
| q4, s²=0.015, 5/5, sigma | **0.500** | 0.458 | **0.500** | 0.55 |
| q4, s²=0.05, 5/5, sigma | **0.515** | 0.454 | 0.464 | 0.62 |
| q4, s²=0.05, 10/3, sigma | **0.488** | 0.417 | 0.457 | 0.73 |
| q6, s²=0.05, 5/5, sigma | **0.420** | 0.359 | 0.374 | 0.72 |
| q4, s²=0.05, 5/5, indep | **0.425** | 0.417 | 0.417 | 0.52 |
| q6, s²=0.05, 5/5, indep | **0.359** | 0.297 | 0.331 | 0.56 |
| q4, s²=0.05, 5/5, partial | 0.405 | 0.450 | **0.468** | 0.59 |
| q6, s²=0.05, 5/5, partial | **0.311** | 0.291 | 0.305 | 0.64 |

**Paired differences from sigma** (mean, SE over 1,040 SNPs):

| slab | pooled | sigma effects | indep effects | partial effects |
|---|---|---|---|---|
| diag | −0.039 (0.010) | −0.065 | −0.037 | +0.008 |
| mix | −0.017 (0.007) | −0.038 | −0.018 | +0.023 |

Jaccard and calibration show the same ordering. Calibration, as mean
reported vs observed: sigma 0.446 / 0.422, mix 0.431 / 0.405, diag
0.423 / 0.383. Across the slabs, predictor-level AUC agrees within 0.022, power within
0.032 and FDP within 0.013. `"mix"` costs about 18% more run time
(median).

## Conclusions

1. **The paper's slab, `"sigma"`, stays the best default.**
   * It is best or tied in 7 of 8 settings, including both with
     uncorrelated effects.
   * `"diag"` loses 3.9 points pooled, mostly at intermediate subset sizes
     (size 3: 0.16 vs 0.21; size 5: 0.00 vs 0.07).
   * `"mix"` loses 1.7 points pooled. It beats `"sigma"` only when effects
     are partially correlated (+6 points at q = 4, −1 at q = 6).
2. **This contradicts the oracle in `diagnose_subsets.md`.** With every other
   effect, Σ and s² known, the diagonal slab gained 4–8 points on
   independent effects.
   * In the fitted model, the uncertainty about the other effects, Σ and s²
     changes the picture.
   * One visible difference: with independent effects, the fitted s² is
     larger under `"sigma"` (median 0.058) than under `"diag"` (0.038).
   * The exact mechanism is not resolved.
3. **λ is barely identified at a single locus.**
   * Its posterior median is 0.53 with independent effects and 0.64 with
     Σ-correlated effects, against true values of about 0 and 1.
   * The 10–90% range is 0.45–0.81 everywhere, close to the uniform prior.
   * About 5 causal SNPs carry too little information about effect
     correlation. A λ, or a full U, shared across many loci, or estimated
     externally, would be needed for `"mix"` to pay off.

`"diag"` and `"mix"` are kept as options: they are exact (reference and
Geweke tests) and documented. The default is unchanged.
