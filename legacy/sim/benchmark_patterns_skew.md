done in 9.3 min
# Pattern priors with skewed true subset sizes

### Exact recovery, MAP, causal SNPs selected at BFDR 5% (paper fit)

| | paper | independent | size |
|---| ---|---|--- |
| q4, homogeneous | 0.672 | 0.687 | 0.701 |
| q4, mostly-one | 0.667 | 0.667 | 0.720 |
| q4, mostly-all | 0.616 | 0.608 | 0.608 |
| q6, homogeneous | 0.882 | 0.894 | 0.839 |
| q6, mostly-one | 0.700 | 0.700 | 0.709 |
| q6, mostly-all | 0.557 | 0.557 | 0.627 |

### Exact recovery, MAP, all causal SNPs

| | paper | independent | size |
|---| ---|---|--- |
| q4, homogeneous | 0.670 | 0.715 | 0.640 |
| q4, mostly-one | 0.470 | 0.500 | 0.540 |
| q4, mostly-all | 0.515 | 0.530 | 0.495 |
| q6, homogeneous | 0.870 | 0.880 | 0.790 |
| q6, mostly-one | 0.550 | 0.575 | 0.590 |
| q6, mostly-all | 0.495 | 0.510 | 0.560 |

### Mean Jaccard, selected causal SNPs

| | paper | independent | size |
|---| ---|---|--- |
| q4, homogeneous | 0.828 | 0.838 | 0.840 |
| q4, mostly-one | 0.849 | 0.848 | 0.880 |
| q4, mostly-all | 0.805 | 0.804 | 0.803 |
| q6, homogeneous | 0.943 | 0.951 | 0.910 |
| q6, mostly-one | 0.847 | 0.848 | 0.872 |
| q6, mostly-all | 0.801 | 0.798 | 0.825 |

### Calibration, selected causal SNPs (pooled)

| | reported | observed |
|---| ---|--- |
| paper | 0.565 | 0.687 |
| independent | 0.560 | 0.691 |
| size | 0.525 | 0.702 |

### Power at BFDR 5% (own PIPs)

| | paper | independent | size |
|---| ---|---|--- |
| q4, homogeneous | 0.670 | 0.665 | 0.665 |
| q4, mostly-one | 0.375 | 0.390 | 0.375 |
| q4, mostly-all | 0.625 | 0.615 | 0.605 |
| q6, homogeneous | 0.805 | 0.815 | 0.800 |
| q6, mostly-one | 0.550 | 0.550 | 0.555 |
| q6, mostly-all | 0.790 | 0.785 | 0.780 |

Paired difference in exact recovery vs paper, selected SNPs (mean, SE):
  independent  pooled +0.004 (0.005); by setting: +0.015 +0.000 -0.008 +0.012 +0.000 +0.000
  size         pooled +0.016 (0.013); by setting: +0.030 +0.053 -0.008 -0.043 +0.009 +0.070

Fitted size distribution (mean over datasets):
  paper  q4, homogeneous    0.15 0.18 0.26 0.42
  paper  q4, mostly-one     0.49 0.23 0.15 0.12
  paper  q4, mostly-all     0.18 0.20 0.26 0.36
  paper  q6, homogeneous    0.02 0.04 0.08 0.15 0.26 0.45
  paper  q6, mostly-one     0.41 0.22 0.14 0.10 0.07 0.06
  paper  q6, mostly-all     0.07 0.10 0.13 0.17 0.22 0.31
  size   q4, homogeneous    0.20 0.21 0.24 0.34
  size   q4, mostly-one     0.33 0.24 0.21 0.22
  size   q4, mostly-all     0.22 0.24 0.23 0.31
  size   q6, homogeneous    0.13 0.13 0.14 0.15 0.18 0.27
  size   q6, mostly-one     0.25 0.19 0.15 0.14 0.14 0.14
  size   q6, mostly-all     0.15 0.15 0.15 0.16 0.17 0.22
