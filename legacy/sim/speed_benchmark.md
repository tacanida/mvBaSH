# Speed: MBIVS 1.0 (legacy/R) vs mvbash 2.0

Script: `benchmark_speed.R` (results in `benchmark_speed.rds`). Data come from
`simulate_mvbash()` with LD blocks of 10 SNPs and 5 heterogeneous causal SNPs.
Times are milliseconds per Gibbs iteration on one core (Apple silicon, R 4.5.1).

| n | p | q | v1.0 | v2.0 collapsed | v2.0 conditional |
|---|---|---|---|---|---|
| 500 | 100 | 4 | 64.2 | 1.34 (48×) | 0.73 (88×) |
| 500 | 100 | 8 | 200.6 | 2.78 (72×) | 1.19 (168×) |
| 300 | 500 | 4 | 1450 | 6.30 (230×) | 3.48 (417×) |

At these rates the 7,500-iteration default run of v1.0 at p = 500 takes about
3 hours, and the collapsed sampler about 50 seconds.

Where the time went in v1.0: every indicator update recomputed `X %*% (Z * b)`
(O(npq)) and an n × q × q trace, which is O(np²q²) per iteration for ω alone.
The b update built and Cholesky-factorized a dense pq × pq matrix
(O(p³q³)). In v2.0 every update works from X'X and a running X'E, so after
setup the cost does not depend on n (see `mvbash/docs/derivations.md`, §5).

**Mixing.** Scenario IV, q = 4, 6000 iterations; mean of 4 data sets.

| sampler | ESS of model size | ESS of uncertain SNP indicators | ESS / s, size | ESS / s, indicators |
|---|---|---|---|---|
| collapsed | 204 | 477 | 19 | 44 |
| conditional | 120 | 252 | 29 | 61 |

The collapsed sampler gives 1.5–2× the ESS per iteration at about twice the
cost per iteration. Its advantage is robustness: from an empty start it found
all causal SNPs within 1–8 iterations (one at 125). The conditional
(Kuo–Mallick) sampler needed 20–390 iterations and, in one of four data sets,
had still not found 5 of the 10 causal SNPs after 400.
