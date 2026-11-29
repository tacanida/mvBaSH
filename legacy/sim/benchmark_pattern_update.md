# Single-trait vs joint pattern updates (size prior)

### Exact recovery, MAP, selected causal SNPs (first run)

| | joint | single |
|---| ---|--- |
| q4, s2=0.015, 5/5 | 0.500 | 0.464 |
| q4, s2=0.05, 5/5 | 0.500 | 0.521 |
| q4, s2=0.05, 10/3 | 0.476 | 0.469 |
| q6, s2=0.05, 5/5 | 0.419 | 0.426 |
| q4, s2=0.05, 5/5, indep | 0.406 | 0.406 |
| q6, s2=0.05, 5/5, indep | 0.331 | 0.324 |
| q4, homogeneous | 0.701 | 0.716 |
| q4, mostly-one | 0.720 | 0.720 |
| q4, mostly-all | 0.616 | 0.592 |
| q6, homogeneous | 0.851 | 0.832 |
| q6, mostly-one | 0.709 | 0.718 |
| q6, mostly-all | 0.620 | 0.614 |

Paired difference single - joint: pooled -0.003 (SE 0.004); uniform -0.001; skewed -0.005

### Run-to-run TV of the pattern probabilities used (joint: RB, single: frequencies)

| | joint | single |
|---| ---|--- |
| q4, s2=0.015, 5/5 | 0.016 | 0.042 |
| q4, s2=0.05, 5/5 | 0.016 | 0.039 |
| q4, s2=0.05, 10/3 | 0.020 | 0.047 |
| q6, s2=0.05, 5/5 | 0.016 | 0.059 |
| q4, s2=0.05, 5/5, indep | 0.016 | 0.038 |
| q6, s2=0.05, 5/5, indep | 0.016 | 0.060 |
| q4, homogeneous | 0.013 | 0.034 |
| q4, mostly-one | 0.012 | 0.035 |
| q4, mostly-all | 0.012 | 0.031 |
| q6, homogeneous | 0.014 | 0.052 |
| q6, mostly-one | 0.014 | 0.051 |
| q6, mostly-all | 0.014 | 0.056 |

### Same MAP subset in both runs

| | joint | single |
|---| ---|--- |
| q4, s2=0.015, 5/5 | 0.964 | 0.964 |
| q4, s2=0.05, 5/5 | 0.979 | 0.948 |
| q4, s2=0.05, 10/3 | 0.965 | 0.921 |
| q6, s2=0.05, 5/5 | 0.969 | 0.953 |
| q4, s2=0.05, 5/5, indep | 0.984 | 0.953 |
| q6, s2=0.05, 5/5, indep | 0.979 | 0.931 |
| q4, homogeneous | 0.985 | 0.955 |
| q4, mostly-one | 0.973 | 0.973 |
| q4, mostly-all | 0.984 | 0.944 |
| q6, homogeneous | 0.975 | 0.944 |
| q6, mostly-one | 0.991 | 0.982 |
| q6, mostly-all | 1.000 | 0.949 |

### Run-to-run TV of pattern frequencies (both updates)

| | joint | single |
|---| ---|--- |
| q4, s2=0.015, 5/5 | 0.036 | 0.042 |
| q4, s2=0.05, 5/5 | 0.031 | 0.039 |
| q4, s2=0.05, 10/3 | 0.036 | 0.047 |
| q6, s2=0.05, 5/5 | 0.046 | 0.059 |
| q4, s2=0.05, 5/5, indep | 0.032 | 0.038 |
| q6, s2=0.05, 5/5, indep | 0.047 | 0.060 |
| q4, homogeneous | 0.024 | 0.034 |
| q4, mostly-one | 0.026 | 0.035 |
| q4, mostly-all | 0.024 | 0.031 |
| q6, homogeneous | 0.041 | 0.052 |
| q6, mostly-one | 0.044 | 0.051 |
| q6, mostly-all | 0.042 | 0.056 |

### Calibration, selected causal SNPs (pooled)

| | reported | observed |
|---| ---|--- |
| joint | 0.486 | 0.567 |
| single | 0.486 | 0.564 |

### Median ESS per 2000 draws

| | joint | single |
|---| ---|--- |
| ess_s2 | 1287 | 1072 |
| ess_w1 | 887 | 809 |

### Run time per fit (s, median of 4, sequential), by q

| | paper | joint | single |
|---| ---|---|--- |
| 4 | 4.94 | 6.59 | 5.70 |
| 6 | 7.95 | 21.39 | 11.27 |
| 8 | 10.44 | 75.79 | 15.80 |
| 10 | 16.01 |  NA | 24.45 |
