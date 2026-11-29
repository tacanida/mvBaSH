# Oracle ceiling for the core

Script: `legacy/sim/oracle_core.R`, run after `benchmark_credible.R` on the
same 840 datasets (regenerated from their seeds; no MCMC).

For each causal SNP the oracle knows every other effect, Σ and s² (the
generating values), integrates b_j out under the generating slab
N(0, s²Σ), and computes exact trait probabilities given inclusion. It uses
either a flat size prior (the kind the default `"size"` model starts from)
or the true pattern prior of the design. Rankings are compared on the cells
of causal SNPs selected at BFDR 5% by the fitted model, by the share of true
traits found at a realised false-call rate of 5%. That isolates ranking from
calibration.

## Findings

* **The fitted ranking is close to the ceiling for one locus:** 66.9% of
  true traits, against 70.4% for the flat-prior oracle and 75.8% for the
  true-prior oracle.
* **Estimation costs about 3.5 points:** the gap to the flat-prior oracle
  comes from not knowing the other effects (LD), Σ and s².
* **Prior knowledge costs about 5.4 points:** 6.5 in the pattern designs,
  where which traits causal SNPs hit is strongly skewed, and 1.7 in the
  paper scenarios. `"size_trait"` doesn't close it (same 66.9%): one locus
  holds too few causal SNPs to learn it. Pooling the pattern prior across
  loci is the only route to that gain.
* **About a quarter of true traits are unreachable,** even for the
  true-prior oracle: the cells with z ≲ 2.
* **A non-local (MOM) slab would not help the core:** for one trait it maps
  the same z-score to a different probability, so it ranks cells the same
  way and selects the same cells at a fixed FDR.
* In practice, the BFDR core (`credible_subset(method = "bfdr")`) finds
  62.2% at 4.8% false on all selected SNPs, false positives included (see
  `benchmark_credible.md`, finding 10).

### Share of true traits found at a realised false-call rate of 5% (cells of selected causal SNPs)

| model | designs | cells | fitted | oracle, flat prior | oracle, true prior | AUC fitted | AUC oracle (true prior) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| size | all | 22164 | 0.669 | 0.704 | 0.758 | 0.895 | 0.938 |
| size | pattern designs | 18594 | 0.675 | 0.708 | 0.773 | 0.900 | 0.945 |
| size | paper scenarios | 3570 | 0.638 | 0.659 | 0.676 | 0.868 | 0.897 |
| size_trait | all | 22504 | 0.669 | 0.702 | 0.758 | 0.907 | 0.939 |
| size_trait | pattern designs | 18904 | 0.684 | 0.708 | 0.775 | 0.915 | 0.946 |
| size_trait | paper scenarios | 3600 | 0.599 | 0.651 | 0.662 | 0.856 | 0.895 |

### Share of true traits with P >= 0.95, by signal strength z ("size", same cells)

| z | n | fitted | oracle, true prior |
| --- | --- | --- | --- |
| <1 | 2271 | 0.019 | 0.053 |
| 1-2 | 2234 | 0.165 | 0.266 |
| 2-3 | 2340 | 0.511 | 0.655 |
| 3-4 | 2113 | 0.812 | 0.898 |
| 4-6 | 2267 | 0.961 | 0.985 |
| >=6 | 741 | 1.000 | 1.000 |

