# Size prior concentration

Reproducibility: c = 1 matches the stored size fits for 100.0% of selected SNPs.

### Exact recovery, MAP, selected causal SNPs

| | paper | c=0.1 | c=0.25 | c=0.5 | c=1 | c=2 |
|---| ---|---|---|---|---|--- |
| q4, s2=0.015, 5/5 | 0.464 | 0.500 | 0.500 | 0.500 | 0.500 | 0.500 |
| q4, s2=0.05, 5/5 | 0.396 | 0.427 | 0.510 | 0.510 | 0.510 | 0.510 |
| q4, s2=0.05, 10/3 | 0.465 | 0.417 | 0.433 | 0.449 | 0.461 | 0.465 |
| q6, s2=0.05, 5/5 | 0.372 | 0.372 | 0.388 | 0.403 | 0.411 | 0.434 |
| q4, s2=0.05, 5/5, indep | 0.359 | 0.297 | 0.352 | 0.375 | 0.430 | 0.414 |
| q6, s2=0.05, 5/5, indep | 0.248 | 0.262 | 0.317 | 0.317 | 0.331 | 0.297 |
| q4, homogeneous | 0.672 | 0.724 | 0.739 | 0.716 | 0.701 | 0.701 |
| q4, mostly-one | 0.667 | 0.707 | 0.693 | 0.733 | 0.720 | 0.720 |
| q4, mostly-all | 0.616 | 0.568 | 0.576 | 0.584 | 0.608 | 0.592 |
| q6, homogeneous | 0.882 | 0.876 | 0.882 | 0.870 | 0.839 | 0.789 |
| q6, mostly-one | 0.700 | 0.682 | 0.718 | 0.709 | 0.709 | 0.709 |
| q6, mostly-all | 0.557 | 0.557 | 0.589 | 0.589 | 0.627 | 0.608 |

### Paired difference vs paper (mean, SE)

| c | uniform sizes | skewed sizes | all | worst setting |
|---|---|---|---|---|
| 0.1 | -0.018 (0.014) | +0.001 (0.011) | -0.008 (0.009) | -0.062 (q4, s2=0.05, 5/5, indep) |
| 0.25 | +0.019 (0.013) | +0.017 (0.012) | +0.018 (0.009) | -0.040 (q4, mostly-all) |
| 0.5 | +0.031 (0.012) | +0.014 (0.012) | +0.023 (0.009) | -0.032 (q4, mostly-all) |
| 1 | +0.047 (0.012) | +0.016 (0.013) | +0.032 (0.009) | -0.043 (q6, homogeneous) |
| 2 | +0.044 (0.013) | -0.001 (0.014) | +0.021 (0.010) | -0.093 (q6, homogeneous) |

### Calibration (selected causal SNPs): mean reported probability / observed exact recovery

c = 0.1  uniform 0.483 / 0.365   skewed 0.619 / 0.688
c = 0.25 uniform 0.465 / 0.403   skewed 0.584 / 0.704
c = 0.5  uniform 0.454 / 0.414   skewed 0.552 / 0.701
c = 1    uniform 0.448 / 0.431   skewed 0.525 / 0.702
c = 2    uniform 0.445 / 0.427   skewed 0.507 / 0.685

### Fitted size distribution (mean over datasets), selected settings

q4, s2=0.05, 5/5     c = 0.1  0.18 0.29 0.27 0.26
q4, s2=0.05, 5/5     c = 0.25 0.22 0.27 0.26 0.25
q4, s2=0.05, 5/5     c = 0.5  0.24 0.26 0.25 0.25
q4, s2=0.05, 5/5     c = 1    0.25 0.26 0.25 0.25
q4, s2=0.05, 5/5     c = 2    0.25 0.25 0.25 0.25
q6, homogeneous      c = 0.1  0.06 0.05 0.08 0.11 0.19 0.52
q6, homogeneous      c = 0.25 0.09 0.08 0.10 0.13 0.19 0.41
q6, homogeneous      c = 0.5  0.11 0.11 0.12 0.14 0.18 0.33
q6, homogeneous      c = 1    0.13 0.13 0.14 0.15 0.18 0.27
q6, homogeneous      c = 2    0.15 0.14 0.15 0.16 0.17 0.22
q4, mostly-one       c = 0.1  0.43 0.22 0.17 0.18
q4, mostly-one       c = 0.25 0.41 0.22 0.18 0.19
q4, mostly-one       c = 0.5  0.37 0.23 0.20 0.20
q4, mostly-one       c = 1    0.33 0.24 0.21 0.22
q4, mostly-one       c = 2    0.30 0.25 0.23 0.23
q6, mostly-all       c = 0.1  0.10 0.11 0.13 0.14 0.17 0.36
q6, mostly-all       c = 0.25 0.12 0.12 0.13 0.14 0.17 0.31
q6, mostly-all       c = 0.5  0.14 0.14 0.14 0.15 0.17 0.26
q6, mostly-all       c = 1    0.15 0.15 0.15 0.16 0.17 0.22
q6, mostly-all       c = 2    0.16 0.15 0.16 0.16 0.17 0.20
