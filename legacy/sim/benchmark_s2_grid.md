# s² benchmark: learned vs fixed vs scale grid (explored, not merged)

**Status (2026-11-29): explored and rejected.** The package keeps one shared
s² with the IG(1, 0.1) prior, learned with the collapsed step of
`docs/derivations.md` §4.5b. Neither a fixed s² nor the scale grid was
included, not even as an option:
* fixing s² gave no gain;
* the grid's gains were small (2–3 points), and it inflated non-causal PIPs
  and ran slower.

The grid implementation was never merged. It is kept as `scale_grid.patch`,
which applies to commit 3b2ce84 with `git apply legacy/sim/scale_grid.patch`.
The patch holds:
* the C++ kernel, R reference, API and docs (§2d, 4.2d, 4.5d);
* the tests, including Geweke tests, all of which passed.

Files:
* `benchmark_s2_grid.R` and `summarize_benchmark_s2_grid.R`. Without the
  patch, the benchmark script emulates fixed s² as IG(10⁶, 10⁶·s₀) and skips
  the grid methods.
* `benchmark_s2_grid.rds` (results) and `benchmark_s2_grid_tables.md` (all
  tables).
* The pilot `s2_fixed_pilot.{R,rds}`.

## Background and pilot

**Why s² looked hard to estimate.** Mixing is not the issue: `collapse_hyper`
raised the ESS of s² from about 25 to 1259 per 2000 draws. The trouble is
information. Only the few active cells inform s², and s² trades off with π
as a control on model size. For one trait, a predictor enters roughly when

z² > (1 + 1/(ns²))·(log(1 + ns²) + 2·log((1 − π)/π)).

Once π is sparse, this threshold is almost flat in s². The real risk of a
small s² is shrinkage: strong effects shrink by ns²/(1 + ns²), and the
leftover signal leaks to SNPs in LD with them.

**Pilot** (`s2_fixed_pilot.R`; Scenario III, q = 4, 5 datasets for each of
two effect sizes):
* With a weak signal, the learned s² was bimodal. With an empty model it
  drifted into the tail of IG(1, 0.1). In a many-tiny-effects mode it
  collapsed.
* MCEM for ν (`mcem_nu()`) cost 2.5× the run time and pushed s² down. That
  inflated the model size (about 20 against 10.6 true cells) with no gain in
  true positives. A faster EM, such as stochastic approximation during
  burn-in, would converge to the same estimate, so it was not pursued.
* Fixing s² at about 0.05 (ns² ≈ 25) matched the default.

## Design

There are six designs, with 30 datasets each:
- n = 500, p = 100, ρ_Y = 0.66.
- Heterogeneous effects, with subset sizes uniform on 1..q.
- Four designs have heavy-tailed effect sizes:
  - **one-strong:** one causal SNP's effects are multiplied by 4.
  - **mixed:** each causal SNP has s² = 0.2 with probability 0.3, and 0.01 otherwise.
  - **ld-cluster:** 10 causal SNPs in 3 LD groups, two of them multiplied by 4.
  - **q6-mixed:** like mixed, with q = 6, so it uses single-trait updates.

Each dataset gets one fit per method: 3000 iterations, 1000 of them burn-in, one chain.

| method | prior on the slab scale |
|---|---|
| IG(1,0.1) | the current default: one shared s², learned |
| IG(2,0.1) | the same with shape 2 |
| g = 5…100 | s² fixed at g/(n−1) (`s2_grid = g / 499`) |
| grid | `s2_grid = "auto"`: per-SNP scales on g = 1, 2, 4, … with Dirichlet weights |
| grid g≥5, g≥10 | the same with `s2_grid_min = 5` or `10` |

Stage 1 ran the learned and fixed methods on the pre-grid code, with fixed s²
emulated as IG(10⁶, 10⁶·s₀). Its tables agree with the fixed one-point-grid
fits here to within Monte Carlo noise (for example, the paired power
difference of g = 5 was +0.045 there and +0.041 here).

## Results (pooled over designs; paired differences vs IG(1,0.1), mean and SE)

| method | AUC | power at BFDR 5% | false positives per dataset | largest non-causal PIP | exact subset, selected SNPs | exact subset, all causal SNPs | time per fit |
|---|---|---|---|---|---|---|---|
| IG(1,0.1) | 0.862 | 0.317 | 0.02 | 0.21 | 0.589 | 0.307 | 8.9 s |
| IG(2,0.1) | +0.006 (0.005) | +0.005 (0.004) | +0.00 (0.01) | 0.24 | −0.006 (0.009) | −0.013 | 9.0 s |
| g = 5 | +0.019 (0.005) | +0.041 (0.007) | +0.06 (0.02) | 0.46 | −0.042 (0.020) | −0.006 | 10.6 s |
| g = 10 | +0.012 (0.004) | +0.025 (0.005) | +0.03 (0.02) | 0.34 | −0.021 (0.016) | −0.008 (0.007) | 10.4 s |
| g = 25 | −0.001 (0.004) | −0.002 (0.004) | −0.01 (0.01) | 0.21 | −0.021 (0.013) | −0.020 | 10.2 s |
| g = 50 | −0.013 (0.005) | −0.023 (0.005) | −0.02 (0.01) | 0.15 | −0.024 (0.015) | −0.027 | 10.0 s |
| g = 100 | −0.018 (0.005) | −0.040 (0.007) | −0.02 (0.01) | 0.10 | −0.036 (0.019) | −0.030 | 9.9 s |
| **grid** | +0.010 (0.005) | +0.021 (0.006) | +0.02 (0.01) | 0.36 | −0.018 (0.011) | **+0.029 (0.011)** | 11.3 s |
| grid g≥5 | +0.009 (0.004) | +0.013 (0.005) | +0.00 (0.01) | 0.27 | −0.018 (0.010) | −0.001 (0.007) | 10.9 s |
| grid g≥10 | +0.005 (0.004) | −0.001 (0.005) | −0.01 (0.01) | 0.22 | −0.012 (0.010) | — | 10.7 s |

Empirical FDP at BFDR 5% stayed at or below 2% for every method (pooled:
0.7% for the default, 1.0% for the grid, 1.9% for g = 5).

## Conclusions

1. **Fixing s² gives no free gain.** The default IG(1,0.1) behaves like a
   fixed g ≈ 25. Moving g only trades power against false positives along one
   frontier:
   * g = 5 gains 4 points of power and 2 of AUC. It also has 3× the false
     positives, a largest non-causal PIP of 0.46, and 4 points less exact
     recovery on the selected SNPs.
   * g ≥ 50 is the reverse.

   No fixed value dominates the default, and every alternative loses some
   exact recovery on the selected SNPs.
2. **The grid is the only variant that improves on that frontier.** At about
   the power of g = 10 (+2.1 points) it has half the extra false positives
   (+0.02 per dataset). It is also the only method that raises exact-subset
   recovery over all causal SNPs (+2.9 points, about 2.6 SE). The gain comes
   mostly from weak causal SNPs now found with the right pattern:
   * mixed +6.0 points, homog-weak +7.3, ld-cluster +4.3, one-strong +2.7;
   * homog-strong −5.3, where one shared s² is the true model.
3. **The grid's costs.**
   * The largest non-causal PIP rises from 0.21 to 0.36, because the small-g
     components make weak null signals cheaper to include. FDP still stays
     around 1%.
   * Exact recovery among the SNPs the default selects drops 1.8 points
     (1.6 SE).
   * It is about 27% slower at q = 4. At q = 6 it is about 7% faster, because
     the reduced eigen form replaces a q × q Cholesky.
4. **Strong effects were not over-shrunk under the default.** Their mean PIP
   was 0.89 under every method. The learned s² rose to fit them, so the
   failure mode that motivated the grid did not show up in these designs.
   Raising `s2_grid_min` to 5 or 10 gives back the null-PIP inflation and the
   gains with it.
5. **Shape 2 for the s² prior changes nothing measurable.**
