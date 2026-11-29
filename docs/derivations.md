# mvBaSH Gibbs sampler: model, full conditionals and corrections

This document records the model implemented in mvbash (version 2.0 and the
development changes since: the pattern priors of §2b, the slab options of §2c
and the collapsed hyperparameter steps) and derives every full conditional of
its two Gibbs samplers. It also lists where the
implementation differs from the published supplementary material ("Gibbs
Sampler", section 1) and from the original code (MBIVS 1.0), and why. Section
numbers in the code comments (`src/mvbash_kernels.cpp`, `R/reference.R`) refer
to section 4 below.

References: **[M]** Canida, Ke, Chen, Ye and Ma (2025), *Multivariate Bayesian
variable selection for multi-trait genetic fine mapping*, JRSS-C 74(2):331–351;
**[S]** its supplementary material; **[KM]** Kuo and Mallick (1998);
**[vDP]** van Dyk and Park (2008), *Partially collapsed Gibbs samplers*, JASA
103:790–796; **[AC]** Albert and Chib (1993); **[N]** Newton et al. (2004).

---

## 1. Notation

| Symbol | Code | Dimension | Meaning |
|---|---|---|---|
| $n, p, q, G$ | `n`, `p`, `q`, `G` | | samples, predictors, traits, groups |
| $Y$, $X$ | `Y`, `X` | $n\times q$, $n\times p$ | centred traits; centred (and by default unit-variance) predictors |
| $x_j$, $c_j = x_j^\top x_j$ | `X[, j]`, `XtX[j, j]` | | predictor $j$ (we index predictors by $j$ and write $g(j)$ for its group) |
| $b$, $b_j$ | `b` | $p\times q$, $q$ | effect sizes; $b_j$ is row $j$ as a column vector |
| $Z$, $z_j$ | `B != 0` | $p\times q$ | $z_{jk}=\alpha_{g(j)}\gamma_j\omega_{jk}$; $D_j=\mathrm{diag}(z_j)$ |
| $B = Z\odot b$ | `B` | $p\times q$ | coefficients |
| $\alpha_g,\gamma_j,\omega_{jk}$ | `alpha`, `gamma`, `omega` | | group, predictor, predictor-by-trait indicators |
| $\pi^{(\alpha)},\pi^{(\gamma)}_j,\pi^{(\omega)}$ | `pi_alpha`, `pi_gamma`, `pi_omega` | | inclusion probabilities (shared, see §2) |
| $d=(d_0,d_1)$, $\xi_j$, $A_j$ | `d`, `chi`, `A` | | probit coefficients, latent variables, annotation |
| $s^2$ | `s2` (`bsigma` in 1.0) | | slab scale |
| $U$, $\lambda$ | `U`, `lambda` | $q\times q$, scalar | slab shape ($U=\Sigma$ by default) and its mixing weight (§2c) |
| $M$, $p(M)$, $w$ | `w` | pattern, $q$ | a non-empty trait pattern, its prior given inclusion, and the size weights (§2b) |
| $\Sigma$, $\Omega=\Sigma^{-1}$ | `Sigma`, `Omega` | $q\times q$ | residual covariance and precision |
| $E = Y - XB$, $W = X^\top E$ | `W` | $n\times q$, $p\times q$ | residuals and their cross-product with $X$ |
| $R_S = X_S^\top(Y - X_{-S}B_{-S})$ | | $|S|\times q$ | partial residual cross-products of rows $S$ |

## 2. Model

$$
\begin{aligned}
Y &\sim MN_{n\times q}(XB,\ I_n\otimes\Sigma), \qquad B = Z\odot b,\qquad z_{jk}=\alpha_{g(j)}\,\gamma_j\,\omega_{jk},\\
b_j &\overset{iid}{\sim} N_q(0,\ s^2\Sigma),\qquad s^2\sim IG(a_s, b_s),\qquad \Sigma\sim IW(\nu_0,\Psi),\\
\alpha_g &\sim Ber(\pi^{(\alpha)}),\quad \gamma_j\sim Ber(\pi^{(\gamma)}_j),\quad \omega_{jk}\sim Ber(\pi^{(\omega)}),\\
\pi^{(\alpha)} &\sim Beta(a_\alpha,b_\alpha),\quad \Phi^{-1}(\pi^{(\gamma)}_j) = d_0 + d_1A_j,\quad d\sim N(m_d,\mathrm{diag}(v_d)),\quad \pi^{(\omega)}\sim Beta(a_\omega,b_\omega).
\end{aligned}
$$

**The inclusion probabilities are shared.** [M] eq. (8) and [S1.4] write
$\pi^{(\gamma)}_g$ and $\pi^{(\omega)}_{gj}$, which suggests one probability per
group and one per predictor. The original code and this package instead use
one $\pi^{(\alpha)}$ for all groups and one $\pi^{(\omega)}$ for all
predictor-trait pairs. $\pi^{(\gamma)}_j$ depends on $j$ only through its
annotation $A_j$, via the probit model of [M] eq. (9). Without annotations,
$\pi^{(\gamma)}=\Phi(d_0)$ is shared too. The Beta updates in §4.7 and §4.9
therefore pool all groups and all pairs.

**Singletons.** Following [M] Remark 7, a group with one predictor has
$\alpha_g\equiv 1$, so its predictor is selected by $\gamma_j$ alone.
Singletons do not enter the update of $\pi^{(\alpha)}$. Version 1.0 forced
them to 1 but still counted them, which biased $\pi^{(\alpha)}$ upwards.

**Defaults.** $a_s=1$, $b_s=0.1$ ($X$ standardized); $Beta(1,1)$ for both
probabilities; $m_d=(0,\mu_d)$ with $\mu_d=0$; $v_d=(5,5)$; $\nu_0=q$,
$\Psi=I_q$ as in [M]. $a_s=b_s=0$ gives the improper prior
$p(s^2)\propto 1/s^2$ of version 1.0. [M] uses $IG(1,\nu)$ with $\nu$ chosen
by Monte Carlo EM, which is available as `mcem_nu()`. See §7 for why this
choice matters.

This is the model of `mvbash_priors(pattern = "paper")`. The package default
replaces the prior on $(\gamma_j,\omega_{j\cdot})$ by the `"size"` pattern
prior of §2b, with $c=1$; the default slab is the one above,
$b_j\sim N(0,s^2\Sigma)$ (§2c).

## 2b. Pattern priors (`mvbash_priors(pattern = "independent" | "size" | "trait" | "size_trait")`)

`"size"` is the default. `"paper"` is the model of §2.

In §2 a predictor is included when $\gamma_j=1$ and $\omega_{j\cdot}\ne0$.
The two pattern priors instead put the prior on the trait pattern
$z_j\in\{0,1\}^q$ of each predictor directly (within a group with
$\alpha_{g(j)}=1$):

$$
P(z_j=\emptyset)=1-\pi^{(\gamma)}_j,\qquad P(z_j=M)=\pi^{(\gamma)}_j\,p(M)\quad(M\ne\emptyset),
\qquad \textstyle\sum_{M\ne\emptyset}p(M)=1.
$$

The state keeps $\gamma_j=1(z_j\ne\emptyset)$ and $\omega_{j\cdot}=z_j$, so
$\omega_{j\cdot}=0$ whenever $\gamma_j=0$. The pattern prior given inclusion is

* **independent:**
  $p(M)=\pi_\omega^{|M|}(1-\pi_\omega)^{q-|M|}/\{1-(1-\pi_\omega)^q\}$, with
  $\pi_\omega\sim Beta(a_\omega,b_\omega)$. This is the paper's pattern
  prior given inclusion. The difference from §2 is the prior probability of
  inclusion: $\pi^{(\gamma)}_j$ here, but
  $\pi^{(\gamma)}_j\{1-(1-\pi_\omega)^q\}$ in §2.
* **size:** $p(M)=w_{|M|}/\binom{q}{|M|}$ with
  $w\sim Dirichlet(c,\dots,c)$ over the sizes $1..q$. Patterns of the same
  size are equally likely, and the size distribution is learned.
* **trait:** one rate per trait,
  $p(M)=\prod_k\pi_k^{z_k}(1-\pi_k)^{1-z_k}\big/\{1-\prod_k(1-\pi_k)\}$ with
  $\pi_k\overset{iid}\sim Beta(a_\omega,b_\omega)$. This is **independent**
  with $\pi_\omega$ replaced by a vector. The model learns which traits
  causal predictors act on; patterns are not exchangeable across traits, and
  the size distribution is the zero-truncated Poisson-binomial of the rates.
  The zero truncation makes the rates non-conjugate; §4.9c removes it by data
  augmentation.
* **size_trait:** the size from **size**, and which traits from trait weights:
  $$p(M)=w_{|M|}\,\frac{\prod_{k\in M}\lambda_k}{e_{|M|}(\lambda)},\qquad
  \lambda_k=e^{\theta_k},\quad\theta_k\overset{iid}\sim N(0,\tau^2),$$
  with $w\sim Dirichlet(c,\dots,c)$ as for **size**, $\tau$ = `trait_sd` (default 2), and
  $e_m(\lambda)=\sum_{|S|=m}\prod_{k\in S}\lambda_k$ the elementary symmetric
  polynomial. Given its size $m$, a pattern is a product of
  Bernoulli($\lambda_k/(1+\lambda_k)$) draws conditioned to have $m$ traits
  (a conditional Bernoulli), so conditional on size this is **trait** with
  odds $\lambda$, while the size distribution stays free. With equal weights
  it is exactly **size**. $p(M)$ is unchanged when every $\theta_k$ is shifted
  by the same constant, so only the relative weights
  $\lambda_k/\sum_l\lambda_l$ are identified. The sampler stores those
  (`draws$trait_weight`). The $e_m$ are computed by
  $e_m\leftarrow e_m+\lambda_ie_{m-1}$ over the traits, on
  $\lambda/\max\lambda$ to avoid overflow.

There are two consequences:

* $\gamma_j$ is now the inclusion indicator, so the probit layer (§4.8) acts
  on inclusion itself.
* The redundant state ($\gamma_j=1$, $\omega_{j\cdot}=0$), which is
  indistinguishable from $\gamma_j=0$ in the likelihood, no longer exists.

In §2, the self-reinforcing, slow-mixing $\pi^{(\omega)}$ gave an
over-dispersed effective prior on patterns that favoured sizes 1 and $q$
(`legacy/sim/diagnose_subsets.md`, section 3). The size prior instead models
the size distribution explicitly.

## 2c. Slab options (`mvbash_priors(slab = )`)

§2 uses $b_j\sim N(0,s^2\Sigma)$: a priori, effects are correlated across
traits exactly like the residuals. In general,

$$
b_j\overset{iid}\sim N_q(0,\ s^2U),\qquad
U=\begin{cases}\Sigma & \texttt{"sigma"}\ (\text{§2})\\ D & \texttt{"diag"}\\ (1-\lambda)D+\lambda S_Y & \texttt{"mix"}\end{cases}
$$

Here $S_Y=Y^\top Y/(n-1)$ is the sample covariance of the centred traits,
computed once from the data, and $D=\mathrm{diag}(S_Y)$. For `"mix"`,
$\lambda$ has a uniform prior on $\{0,0.05,\dots,1\}$. Using $S_Y$ is an
empirical-Bayes choice. Its diagonal keeps $s^2$ on roughly the scale of §2
(effect variance relative to the trait variance, which is close to the
residual variance when the region explains little of it), and it does not
involve $\Sigma$. As a result:

* everywhere in §4, the prior precision $\Omega/s^2$ of $b_j$ becomes
  $U^{-1}/s^2$, $V=s^2\Sigma$ in §4.2b becomes $s^2U$, and $\Sigma_{MM}$ and
  $\Omega$ in §4.5b become $U_{MM}$ and $U^{-1}$;
* the prior of $b$ drops out of the $\Sigma$ update (§4.6b).

In `legacy/sim/diagnose_subsets.md`, the right slab mattered as much as
anything else, and in both directions. With an oracle (every other effect,
$\Sigma$ and $s^2$ known), the diagonal slab lost 4–32 points of exact subset
recovery when effects really were correlated like $\Sigma$, and gained 4–8
points when they were independent. The fitted model did not reproduce that
gain (`legacy/sim/benchmark_slabs.md`). `"diag"` lost 3.9 points pooled and
`"mix"` 1.7, even with independent effects, and `"mix"` won only when effects
were partially correlated. A single locus barely identifies $\lambda$: its
posterior stayed close to the uniform prior. `"sigma"` therefore stays the
default.

## 3. Joint posterior

$$
\begin{aligned}
p(\cdot\mid Y) \propto{}& |\Sigma|^{-n/2}\exp\{-\tfrac12\mathrm{tr}(\Omega E^\top E)\}
\times \prod_{j=1}^p (s^2)^{-q/2}|\Sigma|^{-1/2}\exp\{-\tfrac1{2s^2}b_j^\top\Omega b_j\}\\
&\times (s^2)^{-a_s-1}e^{-b_s/s^2}\times|\Sigma|^{-(\nu_0+q+1)/2}e^{-\frac12\mathrm{tr}(\Psi\Omega)}
\times \prod_g (\pi^{(\alpha)})^{\alpha_g}(1-\pi^{(\alpha)})^{1-\alpha_g}\\
&\times\prod_j (\pi^{(\gamma)}_j)^{\gamma_j}(1-\pi^{(\gamma)}_j)^{1-\gamma_j}
\times\prod_{j,k}(\pi^{(\omega)})^{\omega_{jk}}(1-\pi^{(\omega)})^{1-\omega_{jk}}\times p(\pi^{(\alpha)})\,p(d)\,p(\pi^{(\omega)}).
\end{aligned}
$$

[S1.1] writes the prior of $b_{gj}$ with the factor $s^{-1}$. Since $b_j$ is
$q$-dimensional with covariance $s^2\Sigma$, the factor is $s^{-q}$, which is
what the $s^2$ update [S1.3] (shape $pq/2$) implicitly uses.

## 4. Full conditionals

### 4.1 Effect row $b_j$ (both samplers)

Fix everything except $b_j$. Let $r_j = x_j^\top R_{(j)}$ with
$R_{(j)} = Y - X_{-j}B_{-j}$, so that $E = R_{(j)} - x_j(D_jb_j)^\top$. Then

$$
-\tfrac12\mathrm{tr}(\Omega E^\top E) = \text{const} - \tfrac12 c_j\, b_j^\top D_j\Omega D_j b_j + b_j^\top D_j\Omega r_j,
$$

and adding the prior term $-\frac1{2s^2}b_j^\top\Omega b_j$ gives

$$
\boxed{\,b_j\mid\text{rest}\sim N_q\!\left(P_j^{-1}h_j,\ P_j^{-1}\right),\qquad
P_j = c_j\,\Omega\odot(z_jz_j^\top) + \Omega/s^2,\qquad h_j = z_j\odot(\Omega r_j).\,}
$$

In code, $r_j = W_j^\top + c_jB_j^\top$, because $W_j = x_j^\top E = r_j - c_jB_j$.

**Comparison with [S1.2].** [S1.2] gives the mean
$M_{j,k}=z_{jk}(c_j+s^{-2})^{-1}x_j^\top R_{(j),k}$ and covariance
$\Sigma_{j,kk'} = (1+c_js^2)^{-(z_{jk}+z_{jk'})/2}s^2\Sigma_{kk'}$, that is
$s^2 F\Sigma F$ with $F=\mathrm{diag}((1+c_js^2)^{-z_{jk}/2})$. The two agree
when $z_j$ is all ones ($P_j=(c_j+s^{-2})\Omega$) or all zeros, or when
$\Sigma$ is diagonal. They differ whenever some but not all traits are
selected and the traits are correlated, which is exactly the case the method
is built for:

* **The mean ignores the residuals of the other traits.** For a selected
  trait $k$ the exact linear term is $(\Omega r_j)_k=\sum_{k'}\Omega_{kk'}x_j^\top R_{(j),k'}$.
  It borrows strength from the residuals of all traits, as in seemingly
  unrelated regressions. [S1.2] uses $x_j^\top R_{(j),k}$ only.
* **The precision of a selected trait is too small.** The likelihood
  contributes $c_j\Omega_{kk}$, not $c_j/\Sigma_{kk}$. Note that
  $\Omega_{kk}\ge 1/\Sigma_{kk}$, with equality only when $k$ is uncorrelated
  with the other traits.
* **Unselected traits get the wrong prior conditional.** An unselected trait
  ($z_{jk}=0$) is not in the likelihood. Its conditional is the prior
  conditional given the selected components,
  $N(\Sigma_{k,S}\Sigma_{S,S}^{-1}b_{j,S},\ s^2\Sigma_{k\cdot S})$. [S1.2]
  uses the marginal prior $N(0, s^2\Sigma_{kk})$.

Numerical example ($n=200$, $q=3$, $s^2=0.5$, correlations 0.7/0.4/0.6,
$z_j=(1,0,1)$):

| | exact | [S1.2] |
|---|---|---|
| variances | 0.0029, 0.195, 0.0037 | 0.0058, 0.500, 0.0058 |
| means | −0.074, −0.029, 0.030 | −0.021, 0, 0.075 |

The exact form was verified against finite-difference Hessians and gradients
of the log full conditional (`tests/testthat/test-conditionals.R`). The Geweke
test in §6 detects the [S1.2] version with $|z|>8$.

**Version 1.0** sampled all rows at once, with mean
$Z\odot[(X^\top X+s^{-2}I)^{-1}X^\top Y]$ and the block-diagonal [S1.2]
covariance. The mean is a ridge fit on *all* predictors that ignores the
current $B_{-j}$, so it is not the full conditional of anything in the model.
With LD the block-diagonal covariance is also inconsistent with that mean.
Building and factorizing the dense $pq\times pq$ matrix cost $O(p^3q^3)$ per
iteration.

### 4.2 Collapsed predictor step: $(\gamma_j,\omega_{j\cdot})$ with $b_j$ integrated out

Integrating $b_j$ out of the expression in §4.1 against its prior
$N(0,s^2\Sigma)$ gives

$$
p(Y\mid z_j,\ \text{rest}\setminus b_j) = C\cdot |P_j|^{-1/2}\exp\{\tfrac12 h_j^\top P_j^{-1}h_j\},
$$

where $C$ does not depend on $z_j$ (it contains $|s^2\Sigma|^{-1/2}$ and the
residual term). So with
$\ell_j(z) = \frac12 h_j(z)^\top P_j(z)^{-1}h_j(z) - \frac12\log|P_j(z)|$ and
$\ell_j(0) = -\frac12\log|\Omega/s^2|$:

$$
\mathrm{logit}\,P(\gamma_j=1\mid\cdot) = \mathrm{logit}\,\pi^{(\gamma)}_j + \ell_j(\alpha_{g(j)}\omega_j) - \ell_j(0),
$$

$$
\mathrm{logit}\,P(\omega_{jk}=1\mid\cdot) = \mathrm{logit}\,\pi^{(\omega)} + \ell_j(z^{k\to1}) - \ell_j(z^{k\to0}),\qquad z = \alpha_{g(j)}\gamma_j\omega_j.
$$

The code computes $\ell_j$ from one $q\times q$ Cholesky factor $P=U^\top U$:
$y=U^{-\top}h$, $\ell = \frac12\|y\|^2 - \sum\log U_{kk}$. If
$\alpha_{g(j)}\gamma_j=0$, $\omega_{jk}$ does not enter the likelihood and is
drawn from its prior. The step ends by drawing $b_j$ from §4.1 under the new
$z_j$. `block_lml_cpp()` is checked against the exact Gaussian marginal of
$\mathrm{vec}(Y)$ in the tests.

### 4.2b Joint pattern step (pattern priors)

With $b_j$ integrated out, let $M$ be a pattern, $I$ its complement, and
$V=s^2\Sigma$ the slab covariance ($s^2U$ in general, §2c). Integrating $b_{j,I}$ out of the prior
leaves $b_{j,M}\sim N(0,V_{MM})$, and the likelihood involves only
$b_{j,M}$, through $b_{j,M}^\top h_M-\frac12c_j\,b_{j,M}^\top\Omega_{MM}b_{j,M}$
with $h=\Omega r$. So

$$
\ell_j(M)=\tfrac12h_M^\top P_M^{-1}h_M-\tfrac12\log|P_M|-\tfrac12\log|V_{MM}|,\qquad
P_M=c_j\Omega_{MM}+V_{MM}^{-1},
$$

with $\ell_j(\emptyset)=0$. This equals the $q\times q$ form of §4.2, and the
tests check it against that form. Only $|M|\times|M|$ systems are needed, and
$V_{MM}^{-1}$, $\log|V_{MM}|$ and $\Omega_{MM}$ are computed once per sweep
for all $2^q-1$ patterns. For a predictor in a group with $\alpha_{g(j)}=1$:

$$
P(z_j=\emptyset\mid\cdot)\propto1-\pi^{(\gamma)}_j,\qquad
P(z_j=M\mid\cdot)\propto\pi^{(\gamma)}_j\,p(M)\,e^{\ell_j(M)}.
$$

$z_j$ is drawn from these $2^q$ probabilities with one uniform, and then
$b_j$ is drawn as in §4.1. This is the same "marginalize, then draw $b_j$"
argument as §4.2, with the whole pattern as one block. In a group with
$\alpha_{g(j)}=0$, $z_j$ is drawn from its prior.

**Rao–Blackwellised pattern probabilities.** The normalised probabilities
above are the exact conditional distribution of $z_j$ given the rest of the
state. For $\alpha_{g(j)}=0$ the conditional puts mass 1 on $\emptyset$
(as far as $B$ is concerned). Their average over post-burn-in iterations
estimates $P(z_j=M\mid Y)$ with less Monte Carlo error than the frequency of
$M$ among the draws. The sampler keeps the running sum (`state$rb_sum`,
`state$rb_n`), so `update()` and several chains combine correctly, and
`fit$pattern_rb` holds the average.

Cost: $\sum_k\binom qk O(k^3)$ per predictor, which is modest for
$q\le 6$. The joint step is limited to $q\le10$; §4.2c has no limit.

### 4.2c Single-trait pattern step (`pattern_update = "single"`)

The joint step of §4.2b evaluates all $2^q$ patterns per predictor. The
single-trait step targets the same conditional $p(z_j\mid\cdot)$ by Gibbs
updates of one coordinate at a time. For $k=1..q$, with $z^{(1)}$ and
$z^{(0)}$ the current pattern with trait $k$ in and out:

$$
\mathrm{logit}\,P(z_{jk}=1\mid z_{j,-k},\cdot)=
\log\pi(z^{(1)})+\ell_j(z^{(1)})-\log\pi(z^{(0)})-\ell_j(z^{(0)}),
$$

where:

* $\log\pi(\emptyset)=\log(1-\pi^{(\gamma)}_j)$, so emptying the pattern
  excludes the predictor;
* $\log\pi(M)=\log\pi^{(\gamma)}_j+\log p(M)$;
* $\ell_j$ is the $q\times q$ marginal of §4.2.

The step then draws $b_j$ as in §4.1. Each step is a Gibbs update of the
pattern conditional on everything but $b_j$, so the block is valid by the
argument of §4.2.

It costs $q+1$ Cholesky factorisations per predictor, like the paper's
sampler, needs no pattern cache, and works for any $q$.

Patterns of predictors in excluded groups are drawn from $p(M)$ without
enumeration: first the size, from $P(|z|=k\mid z\ne\emptyset)$ with one
uniform, then a uniformly random subset of that size, with one uniform per
trait. For **trait** the draw goes trait by trait with one uniform each.
Until a trait is in, trait $k$ is in with probability
$\pi_k/\{1-\prod_{l\ge k}(1-\pi_l)\}$ (the probability that it is in given
that traits $k..q$ are not all out); after that with probability $\pi_k$.
The product of these factors is $p(M)$. For **size_trait** the size comes from
$w$ (one uniform), then the traits trait by trait (one uniform each): with
$r$ traits still to choose among traits $i..q$, trait $i$ is in with
probability $\lambda_ie_{r-1}(\lambda_{i+1..q})/e_r(\lambda_{i..q})$. No Rao–Blackwellised probabilities are kept, so `best_subset()` uses
pattern frequencies.

`pattern_update = "auto"` (the default) uses §4.2b for $q\le4$ and §4.2c
otherwise. On the benchmark designs both were equally accurate. The joint
step was more stable from run to run, but cost 1.2–4.8× more at $q=4$–$8$
(`legacy/sim/benchmark_pattern_update.md`).

### 4.3 Collapsed group step: $(\alpha_g, b_S)$ for a group $S$

For a group with rows $S$ ($m=|S|$), stack $v=\mathrm{vec}_{row}(b_S)$ (entry
$aq+k$ is predictor $S_a$, trait $k$) and $\zeta=\mathrm{vec}_{row}(Z_S)$ with
$Z_S$ evaluated at $\alpha_g=1$. Since
$E = (Y-X_{-S}B_{-S}) - X_S(Z_S\odot b_S)$, the same argument as in §4.1 gives

$$
P_S = (X_S^\top X_S\otimes\Omega)\odot(\zeta\zeta^\top) + I_m\otimes\Omega/s^2,\qquad
h_S = \zeta\odot\mathrm{vec}_{row}(R_S\Omega),\qquad R_S = W_S + X_S^\top X_SB_S.
$$

Then
$\mathrm{logit}\,P(\alpha_g=1\mid\cdot) = \mathrm{logit}\,\pi^{(\alpha)} + \ell_S(\zeta) - m\,\ell_j(0)$.
Given $\alpha_g=1$, $v\sim N(P_S^{-1}h_S,P_S^{-1})$ is drawn from the same
factorization. Given $\alpha_g=0$, the rows are drawn from the prior. The cost
is $O((mq)^3)$, so groups with $mq>$ `max_block` (default 400) use the
conditional update of §4.4 instead.

### 4.4 Indicators given $b$ (conditional sampler; group fallback)

If rows $S$ of $B$ move by $\Delta$, then $E\to E-X_S\Delta$ and

$$
\ell(B+\Delta)-\ell(B) = \mathrm{tr}(\Omega\Delta^\top W_S) - \tfrac12\mathrm{tr}(\Omega\Delta^\top X_S^\top X_S\Delta).
$$

Each indicator is drawn by comparing its "on" and "off" values
$B^{(1)}, B^{(0)}$:
$\mathrm{logit}\,P(\cdot=1) = \mathrm{logit}\,\pi + [\ell(B^{(1)})-\ell(B)] - [\ell(B^{(0)})-\ell(B)]$.
For $\omega_{jk}$ this reduces to a scalar $\delta$ in cell $(j,k)$:
$\delta(W_j\Omega)_k - \frac12c_j\Omega_{kk}\delta^2$.

[S1.7] writes the $\omega$ odds with $\Sigma^{-1}_{kk}$ ("the $k$th diagonal
element of $\Sigma$") and column $k$ of the residual only. The correct
expression uses $\Omega_{kk}$ and the cross-trait term
$\sum_{k'}\Omega_{kk'}W_{jk'}$. Version 1.0 computed the full trace with
$\Omega$, so its code was correct here, unlike [S1.7]. [S1.5]–[S1.6] are
correct.

### 4.5 Slab scale $s^2$

$$
s^2\mid\cdot\sim IG\!\left(a_s+\tfrac{pq}2,\ b_s+\tfrac12\mathrm{tr}(b\,\Omega\, b^\top)\right).
$$

All $p$ rows of $b$ enter, including those with $z_j=0$, because the prior is
on $b$ and not on $B$.

### 4.5b Collapsed slab scale: $(s^2, b_{\text{inactive}})$ as one block (`collapse_hyper = TRUE`)

The update in §4.5 mixes very slowly. Only the active cells $z_{jk}=1$ of $b$
carry information about $s^2$. The other cells, usually more than 95% of the
$pq$, were drawn from $N(0,s^2\Sigma)$ given the *previous* $s^2$, so they
pull each new draw back towards the old one. In the paper's designs this
gave an ESS of 10–40 per 2000 draws (`legacy/sim/diagnose_subsets.md`).

The inactive cells do not enter the likelihood. Draw them together with
$s^2$. For row $j$ let $M_j=\{k: z_{jk}=1\}$ and $I_j$ its complement.
Integrating $b_{j,I_j}$ out of $N(0,s^2\Sigma)$ leaves
$b_{j,M_j}\sim N(0, s^2\Sigma_{M_jM_j})$, so

$$
s^2\mid b_{\text{active}}, Z, \Sigma \sim IG\!\left(a_s+\tfrac12\textstyle\sum_j|M_j|,\
b_s+\tfrac12\sum_j b_{j,M_j}^\top\Sigma_{M_jM_j}^{-1}b_{j,M_j}\right),
$$

and then, from the prior given the active cells, with precision $\Omega/s^2$,

$$
b_{j,I_j}\mid b_{j,M_j}, s^2,\Sigma \sim N\!\left(-\Omega_{I_jI_j}^{-1}\Omega_{I_jM_j}b_{j,M_j},\
s^2\,\Omega_{I_jI_j}^{-1}\right)
$$

($N(0,s^2\Sigma)$ for rows with $M_j=\emptyset$). This is an exact draw from
$p(s^2, b_{\text{inactive}}\mid\text{rest})$, so it leaves the posterior
invariant. Nothing about $B$ or $W$ changes.

With no active cells, the $s^2$ conditional is the prior, so the step needs a
proper prior. It is skipped (§4.5 is used) for the Jeffreys prior
$a_s=b_s=0$.

### 4.5c Slab mixing weight $\lambda$ (`slab = "mix"`)

On the grid $\Lambda$,

$$
P(\lambda\mid\cdot)\propto\prod_j N\!\left(b_{j,M_j};\ 0,\ s^2U_{M_jM_j}(\lambda)\right),\qquad\lambda\in\Lambda.
$$

When §4.5b is used (`collapse_hyper = TRUE` with a proper $s^2$ prior),
$M_j$ is the active set of row $j$. The inactive cells are integrated out, as
for $s^2$ in §4.5b, and redrawn from $N(0,s^2U(\lambda))$ given the active
ones afterwards. Otherwise $M_j=\{1..q\}$ for all rows. Either way, it is an exact draw from a
discrete conditional, using one uniform.

### 4.6 Residual covariance $\Sigma$

Collecting the powers of $|\Sigma|$ ($n$ from the likelihood, $p$ from the
prior of $b$, $\nu_0+q+1$ from the prior):

$$
\Sigma\mid\cdot\sim IW\!\left(\nu_0+n+p,\ \Psi + E^\top E + s^{-2}b^\top b\right).
$$

[S1.8] writes $s^2B^\top B$ for the last term. The prior is on $b$ with
covariance $s^2\Sigma$, so the term is $s^{-2}b^\top b$; version 1.0 had this
right. The code computes $E^\top E = Y^\top Y - (X^\top Y)^\top B - B^\top W$
and draws $\Omega\sim\mathcal W(\nu, S^{-1})$ by the Bartlett decomposition.

### 4.6b $\Sigma$ with `slab = "diag"` or `"mix"`

$U$ does not involve $\Sigma$, so the prior of $b$ drops out:
$\Sigma\mid\cdot\sim IW(\nu_0+n,\ \Psi+E^\top E)$.

### 4.7 $\pi^{(\alpha)}$

$Beta(a_\alpha + \sum_{g\in\mathcal G}\alpha_g,\ b_\alpha+\sum_{g\in\mathcal G}(1-\alpha_g))$,
with $\mathcal G$ the non-singleton groups.

### 4.8 Probit layer for $\pi^{(\gamma)}$ [AC]

Introduce $\xi_j\sim N(\mu_j,1)$ with $\mu_j=d_0+d_1A_j$, $\gamma_j=1(\xi_j>0)$. Then:

* $\xi_j\mid\gamma_j=1\sim N(\mu_j,1)$ truncated to $(0,\infty)$, and
  $\xi_j\mid\gamma_j=0$ truncated to $(-\infty,0)$. These are drawn by the
  inverse CDF on the log scale,
  $t = -\Phi^{-1}(\log u + \log\Phi(\mu_j))$ for $\gamma_j=1$ and
  $t=\Phi^{-1}(\log u+\log\Phi(-\mu_j))$ for $\gamma_j=0$, with $\xi_j=\mu_j+t$;
  this is stable for any $\mu_j$.
* $d\mid\xi\sim N(\Lambda^{-1}(V_d^{-1}m_d + \mathbf A^\top\xi),\ \Lambda^{-1})$
  with $\Lambda = V_d^{-1}+\mathbf A^\top\mathbf A$ and $\mathbf A=[\mathbf 1, A]$.
* $\pi^{(\gamma)}_j=\Phi(d_0+d_1A_j)$.

[S] writes $\mathbf A = [\vec 0, \vec A]$ and $\Sigma_dM_d$. The first column
must be ones (the intercept), and the prior mean enters as $\Sigma_d^{-1}M_d$.
**Version 1.0 drew $\xi_j$ as $\pm|N(\mu_j,1)|$**, a folded normal. That
equals the truncated normal only when $\mu_j=0$, so $d$ and $\pi^{(\gamma)}$
were biased. The Geweke test in §6 detects the folded version.

### 4.8b Collapsed probit step (`collapse_hyper = TRUE`)

$\gamma_j$ enters the likelihood only through $z_j=\alpha_{g(j)}\gamma_j\omega_j$.
Let $\mathcal J_\gamma=\{j:\alpha_{g(j)}=1,\ \omega_{j\cdot}\ne 0\}$. For
$j\notin\mathcal J_\gamma$, $\gamma_j$ is a draw from its own prior given
the previous $d$, and §4.8 lets these draws dominate the update of $d$. The
collapsed step draws $(\xi, d, \gamma_{\notin\mathcal J_\gamma})$ instead:

* $\xi_j$ for $j\in\mathcal J_\gamma$ as in §4.8;
* $d\mid\xi_{\mathcal J_\gamma}$ as in §4.8, with $\mathbf A$ restricted to
  the rows in $\mathcal J_\gamma$;
* for $j\notin\mathcal J_\gamma$: $\xi_j\sim N(\mathbf A_jd, 1)$ and
  $\gamma_j=1(\xi_j>0)$, i.e. $\gamma_j\sim Ber(\pi^{(\gamma)}_j)$.

The first two steps are the Albert–Chib Gibbs step for
$p(d\mid\gamma_{\mathcal J_\gamma})$. The last is an exact draw of the
integrated-out indicators given $d$.

### 4.9 $\pi^{(\omega)}$

$Beta(a_\omega+\sum_{j,k}\omega_{jk},\ b_\omega+\sum_{j,k}(1-\omega_{jk}))$.

### 4.9b Collapsed $\pi^{(\omega)}$ (`collapse_hyper = TRUE`)

$\omega_{j\cdot}$ enters the likelihood only if $\alpha_{g(j)}\gamma_j=1$.
With $\mathcal J_\omega=\{j:\alpha_{g(j)}\gamma_j=1\}$, draw
$(\pi^{(\omega)}, \omega_{\notin\mathcal J_\omega})$ as one block:

$$
\pi^{(\omega)}\mid\omega_{\mathcal J_\omega}\sim Beta\!\left(a_\omega+\textstyle\sum_{j\in\mathcal J_\omega,k}\omega_{jk},\
b_\omega+\sum_{j\in\mathcal J_\omega,k}(1-\omega_{jk})\right),\qquad
\omega_{jk}\overset{iid}\sim Ber(\pi^{(\omega)})\ \ (j\notin\mathcal J_\omega).
$$

A predictor with $\gamma_j=1$ but $\omega_{j\cdot}=0$ is in $\mathcal J_\omega$
and counts $q$ zeros. That is the model as written. The state
$(\gamma_j=1,\omega_{j\cdot}=0)$ is indistinguishable from $\gamma_j=0$ in
the likelihood, and it is the main reason $\pi^{(\omega)}$ still mixes more
slowly than $s^2$.

### 4.8c, 4.9c Probit and pattern hyperparameters (pattern priors)

For pattern priors, $\gamma_j$ enters the likelihood whenever
$\alpha_{g(j)}=1$. The variables that do not enter it are
$(\gamma_j,\omega_{j\cdot})$ for $\alpha_{g(j)}=0$. They are always
integrated out, whatever `collapse_hyper` is (§4.5b still follows that
flag):

1. **Probit.** Draw $(\xi,d)$ as in §4.8 from the predictors with
   $\alpha_{g(j)}=1$ only.
2. **Pattern hyperparameters**, from the included predictors $\mathcal I$
   ($\alpha_{g(j)}\gamma_j=1$) only:
   * *independent:* the conditional density of $\pi_\omega$ is proportional
     to $Beta(a_\omega+n_1,\ b_\omega+n_0)\times\{1-(1-\pi_\omega)^q\}^{-|\mathcal I|}$.
     Here $n_1$ counts the selected traits over $\mathcal I$ and
     $n_0=q|\mathcal I|-n_1$. The sampler takes five independence
     Metropolis–Hastings steps with the Beta factor as the proposal, so the
     acceptance ratio is
     $\{(1-(1-\pi_\omega)^q)/(1-(1-\pi_\omega^\ast)^q)\}^{|\mathcal I|}$.
   * *size:* $w\sim Dirichlet(c+n_1,\dots,c+n_q)$, where $n_k$ is the
     number of included patterns of size $k$. `pi_omega` then records
     $\sum_kk\,w_k/q$, the mean share of traits per included predictor.
   * *trait:* data augmentation, with no Metropolis–Hastings step. Read each
     included pattern $z_j$ as the first non-empty draw in a sequence of
     independent product-Bernoulli($\pi$) draws, and let $R_j$ be the number
     of empty draws before it. With $P_0=\prod_k(1-\pi_k)$,
     $$p(z_j,R_j\mid\pi)=P_0^{R_j}\prod_k\pi_k^{z_{jk}}(1-\pi_k)^{1-z_{jk}},$$
     and summing over $R_j\ge0$ gives back $p(z_j\mid\pi)$, the zero-truncated
     product, because $\sum_rP_0^r=1/(1-P_0)$. So $R_j\mid\pi\sim Geometric(1-P_0)$,
     independent of $z_j$. Its sum is
     $R=\sum_{j\in\mathcal I}R_j\sim NegBin(|\mathcal I|,\,1-P_0)$.
     Each empty draw adds one zero to every trait, so
     $P_0^{R}=\prod_k(1-\pi_k)^R$, and given $R$ the rates are independent and
     conjugate:
     $$\pi_k\mid R,z\sim Beta\!\left(a_\omega+n_{1k},\ b_\omega+|\mathcal I|-n_{1k}+R\right),$$
     with $n_{1k}$ the number of included predictors acting on trait $k$. The
     sampler alternates $R\mid\pi$ and $\pi\mid R$ five times per sweep (they
     cost $O(q)$). Both are exact conditional draws, so the pair is a Gibbs
     block for $\pi$ with $R$ discarded. Mixing slows only when $P_0$ is
     close to 1 (all rates small), because then $R$ is large and the latent
     zeros dominate the counts. `pi_omega` records the mean rate, and the
     rates are stored in `draws$pi_trait`. The size probabilities in
     `draws$size_prob` are the zero-truncated Poisson-binomial, by the usual
     $O(q^2)$ recursion.
   * *size_trait:* $w$ as for *size*, and then the log weights $\theta$ by
     Pólya–Gamma augmentation, with no Metropolis–Hastings step. Write
     $e^{(-i)}_m$ for the elementary symmetric polynomials of the other
     weights. Then $e_m(\lambda)=\lambda_ie^{(-i)}_{m-1}+e^{(-i)}_m$, so for an
     included predictor $j$ of size $m_j$,
     $$\frac{\prod_{k\in M_j}\lambda_k}{e_{m_j}(\lambda)}\ \propto_{\theta_i}\
     \frac{e^{\theta_iz_{ji}}}{1+e^{\theta_i+c_j}}\ \propto\
     \sigma(\theta_i+c_j)^{z_{ji}}\{1-\sigma(\theta_i+c_j)\}^{1-z_{ji}},\qquad
     c_j=\log e^{(-i)}_{m_j-1}-\log e^{(-i)}_{m_j}.$$
     The conditional of $\theta_i$ is therefore a logistic regression with
     one intercept and known offsets $c_j$. Predictors with $m_j=q$ have
     $e^{(-i)}_q=0$ and carry no information, so they are skipped. With
     $\omega_j\sim PG(1,\theta_i+c_j)$ (Polson, Scott and Windle, 2013),
     $$\theta_i\mid\omega\sim N\!\left(V\textstyle\sum_j(z_{ji}-\tfrac12-\omega_jc_j),\ V\right),\qquad
     V=\big(\tau^{-2}+\textstyle\sum_j\omega_j\big)^{-1}.$$
     The sampler updates $\theta_1,\dots,\theta_q$ in turn. The likelihood
     depends on $\theta$ only through its contrasts, and under the iid
     $N(0,\tau^2)$ prior the mean $\bar\theta$ is independent of them. So
     $\bar\theta$ is then redrawn from its exact conditional,
     $N(0,\tau^2/q)$, which stops the unidentified level from drifting. The
     $PG(1,c)$ draws use Devroye's method with the alternating-series accept
     step (Polson, Scott and Windle, 2013, §4), which is exact.
3. **Excluded groups.** For $\alpha_{g(j)}=0$, redraw $\xi_j\sim N(\mathbf A_jd,1)$,
   $\gamma_j=1(\xi_j>0)$, and $z_j\sim p(M)$ if $\gamma_j=1$.

Steps 1 and 2 are conditionally independent given the included-group
predictors. Step 3 is an exact draw of the integrated-out variables given
the new hyperparameters. Together they are one exact block update.

### 4.10 Sweep order and validity

Both samplers run the selection block (below), then $s^2$, $\lambda$ (for
`slab = "mix"`, §4.5c), $\Sigma$, $\pi^{(\alpha)}$, and the probit and pattern
hyperparameters:

* **paper model:** $(\xi,d,\pi^{(\gamma)})$ (§4.8), then $\pi^{(\omega)}$
  (§4.9). With `collapse_hyper = TRUE` (the default), §4.5b, §4.8b and §4.9b
  replace §4.5, §4.8 and §4.9; the $s^2$ part only with a proper prior.
* **pattern priors:** the probit step and the pattern hyperparameters of
  §4.8c–4.9c, then the redraw of the predictors in excluded groups. §4.5b
  replaces §4.5 under the same rule as above.

Each is an exact draw of a block of the joint posterior, so the sweep stays
valid for either selection block. The pseudo-prior draws they refresh ($b$
with $z_{jk}=0$, $\gamma_j$ and $\omega_{jk}$ outside the likelihood) only
enter later steps as proposals, through the $\alpha_g$ step and the
conditional sampler's indicator steps. Those steps condition on whatever
values the state holds, so they stay exact.

* **Conditional sampler [KM].** The selection block is: $b_j$ for
  $j=1..p$ (§4.1); $\alpha_g$ for non-singleton groups, then every $\gamma_j$,
  then every $\omega_{jk}$, each given $b$ (§4.4). This is the scheme of [S].
* **Collapsed sampler [vDP].** For each non-singleton group,
  $(\alpha_g,b_S)$ is drawn as a block from
  $p(\alpha_g\mid\cdot\setminus b_S)\,p(b_S\mid\alpha_g,\cdot)$ (§4.3). Then,
  for each predictor, $\gamma_j$ and $\omega_{j1},\dots,\omega_{jq}$ are drawn
  from their conditionals with $b_j$ integrated out (§4.2), followed by $b_j$
  given everything (§4.1).

  With a pattern prior, the predictor step draws $z_j$ instead, either from
  all $2^q$ patterns at once (§4.2b) or one trait at a time (§4.2c), again
  followed by $b_j$. `pattern_update = "auto"` picks §4.2b for $q\le4$.

  The predictor step is valid because the steps on $(\gamma_j,\omega_{j\cdot})$
  (or $z_j$) form a Gibbs sampler on
  $p(\gamma_j,\omega_{j\cdot}\mid\cdot\setminus b_j)$, or draw from it
  exactly. Nothing in between conditions on $b_j$, and the step ends with an
  exact draw of $b_j$. Each block therefore leaves the posterior invariant
  ([vDP], "marginalize, permute, trim").

## 5. Computation on sufficient statistics

After forming $X^\top X$, $X^\top Y$ and $Y^\top Y$ once, the sampler never
touches $X$ again. It keeps $W=X^\top(Y-XB)$ up to date: when rows $S$ of $B$
change by $\Delta$, $W\leftarrow W - X^\top X_{\cdot S}\Delta$, which costs
$O(p|S|q)$. Every quantity above comes from $W$, $X^\top X$ and $\Omega$:

* $r_j$ and $R_S$
* indicator log-odds, at $O(q)$ for $\omega$ (conditional), $O(q^2)$ for
  $\gamma$, and $O(q^3)$ per evaluation when collapsed
* $E^\top E$

$W$ is recomputed from scratch every `refresh` iterations to remove floating
point drift. Version 1.0 recomputed $X(Z\odot b)$, at $O(npq)$, for every
indicator, which is $O(np^2q^2)$ per iteration for $\omega$ alone.

Measured per-iteration times of the version 2.0 samplers (paper model,
`collapse_hyper = FALSE`; `legacy/sim/speed_benchmark.md`). The collapsed
hyperparameter steps add about 10%. Against the paper model, the pattern
priors add 15–55% with single-trait updates (q = 4–10). Joint updates add
about 35% at q = 4 but 2.7× at q = 6 (`legacy/sim/benchmark_pattern_update.md`).

| n | p | q | v1.0 | collapsed | conditional |
|---|---|---|---|---|---|
| 500 | 100 | 4 | 64 ms | 1.3 ms (48×) | 0.7 ms (88×) |
| 500 | 100 | 8 | 201 ms | 2.8 ms (72×) | 1.2 ms (168×) |
| 300 | 500 | 4 | 1450 ms | 6.3 ms (230×) | 3.5 ms (417×) |

## 6. Verification (`tests/testthat`)

1. **C++ = R reference.** `R/reference.R` implements one sweep directly: it
   recomputes residuals from $X$ and $Y$, builds group precisions with
   Kronecker products, and uses full log-likelihoods for the conditional
   indicator updates. It draws random numbers in exactly the order used by
   the C++ code. From the same seed the two agree to about $10^{-13}$
   (relative) over chained sweeps, for both samplers and the large-group
   fallback. The tests use a tolerance of $10^{-8}$.
2. **Brute force.**
   * $P_j$ and $h_j$ (§4.1) match finite-difference Hessians and gradients of
     the log full conditional.
   * The collapsed marginal (§4.2–4.3) matches the exact Gaussian density of
     $\mathrm{vec}(Y)$.
   * The probit latent variables have the truncated-normal mean.
3. **Geweke (2004) joint-distribution test** of the full sweep, with a
   correlated $\Sigma$ prior and test functions that include cross-trait
   products of $b$. The collapsed sampler passes (max $|z|=1.65$ over 16
   statistics; the tests allow 3.5). Two negative controls fail:
   * the [S1.2] $b$ update ($|z|$ up to 8.6, in $s^2$, $\Sigma_{12}$ and $b_{12}^2$)
   * the folded-normal probit draws ($|z|$ up to 8.0, in $d_0$, $d_1$ and
     $\sum_j\gamma_j$)

   This shows the test has power against both errors.
4. **Sampler agreement.** The conditional sampler mixes too slowly in the
   joint Geweke chain for a sharp test. Its posterior agrees with the
   collapsed sampler's on fixed data (1.6M draws each, all $|z|<1.7$).
5. **Collapsed hyperparameters and pattern priors.**
   * The C++ and R reference sweeps agree for every combination of
     `collapse_hyper`, the pattern prior and the large-group fallback. For
     pattern priors the reference evaluates each pattern through the full
     $q\times q$ system and the C++ through the reduced one of §4.2b. The two
     are also compared directly.
   * Geweke tests pass with the collapsed hyperparameter steps, for both
     samplers, and for the independent and size pattern priors, including
     the large-group fallback.
   * The Rao–Blackwellised pattern probabilities agree with the pattern
     frequencies of a long run.
6. **Single-trait pattern updates.** The C++ and R reference sweeps agree
   for both pattern priors, crossed with the slab, collapse options and
   large-group fallback. Single and joint updates give the same pattern
   frequencies on a long run, and Geweke tests pass.
7. **Slab options.**
   * The C++ and R reference sweeps agree for `"diag"` and `"mix"`, crossed
     with the pattern priors, the collapse options, the large-group fallback
     and the conditional sampler.
   * Geweke tests (with a fixed $S_Y$) pass for both slabs.
8. **Trait rates (`pattern = "trait"`).**
   * The C++ and R reference sweeps agree, for joint and single-trait
     updates, crossed with the collapse options, slab and large-group
     fallback. The reference draws $R$ and $\pi$ with `stats::rnbinom()` and
     `stats::rbeta()` in the C++ order.
   * The direct prior draw of §4.2c matches $p(M\mid z\ne0)$ (40000
     draws), and the size probabilities match the enumerated pattern prior.
   * Geweke tests pass for joint updates and for single-trait updates with
     the large-group fallback. Their test functions include $\pi_1$, $\pi_2$
     and the per-trait counts $\sum_j\omega_{j1}$, $\sum_j\omega_{j2}$.
9. **Size × trait weights (`pattern = "size_trait"`).**
   * The C++ and R reference sweeps agree, crossed as for the other pattern
     priors. The reference has its own Pólya–Gamma sampler and computes the
     elementary symmetric polynomials by brute force over subsets.
   * The prior sums to 1, its size margin is $w$, it is invariant to
     shifting $\theta$, and it reduces to **size** at $\theta=0$. The direct
     prior draw matches it (40000 draws).
   * The $PG(1,c)$ draws have the exact mean $\tanh(c/2)/(2c)$ and variance
     $(\sinh c-c)/(4c^3\cosh^2(c/2))$, and pass Kolmogorov–Smirnov tests
     against the exact density (from its series, 300000 draws; $c=0,1.7,4$).
   * Geweke tests pass for joint updates and for single-trait updates with
     the large-group fallback. Their test functions include $\theta_1$ and
     $\theta_1-\theta_2$.

## 7. Sensitivity to the $s^2$ prior

The posterior of $s^2$ is informed only by the currently selected effects:
the others do not enter the likelihood, and §4.5b integrates them out. With
a few selected effects it is therefore strongly tied to its prior, and
through it so is the model size. A small $s^2$ makes the slab narrow enough
for many small effects to enter.

On paper Scenario III ($q=4$, true $s^2=0.05$ on the genotype scale), mean
over 5 datasets with the current defaults (`"size"` pattern prior,
`collapse_hyper = TRUE`; `legacy/sim/s2_prior_sensitivity.R`):

| prior on $s^2$ | $E[s^2\mid Y]$ | model size | max non-causal PIP | SNP AUC |
|---|---|---|---|---|
| $1/s^2$ (v1.0) | 0.018 | 17.3 | 0.51 | 0.885 |
| $IG(1, 0.01)$ | 0.015 | 16.9 | 0.54 | 0.882 |
| $IG(1, 0.1)$ (default) | 0.057 | 8.6 | 0.37 | 0.877 |
| $IG(1, 0.5)$ | 0.589 | 5.7 | 0.29 | 0.870 |

The true models have 10.6 nonzero coefficients on average. The vague priors
roughly double the model size and raise the largest non-causal PIP to about
0.5, while the ranking of SNPs (AUC) barely changes. With the version 2.0
sampler the effect was larger: on one dataset the vague priors gave a model
size of 42 and a largest non-causal PIP of 0.85, against 16 and 0.38 under
the default. The paper's remedy is Monte Carlo
EM for $\nu$ in $IG(1,\nu)$: $\nu^{(m)}=1/E_{\nu^{(m-1)}}[s^{-2}\mid Y]$
(`mcem_nu()`).

**Alternatives explored and rejected (Nov 2026).**
`legacy/sim/benchmark_s2_grid.md` compares the default with these options,
on six designs that include heavy-tailed effect sizes, 30 datasets each:
* **MCEM:** it pushed $s^2$ down and inflated the model size.
* **A fixed $s^2$:** it only traded power against false positives. The
  default behaved like a fixed $ns^2\approx25$.
* **A per-predictor scale mixture on a fixed grid** (ash/mashr style, exact
  Gibbs). It gained 2 points of power and 3 of exact-subset recovery over
  all causal SNPs. The largest non-causal PIP rose from 0.21 to 0.36 and the
  run time by 27%.

None was included. The grid code is kept, unmerged, in
`legacy/sim/scale_grid.patch`.

## 8. Posterior inference

* **PIP** ([M] eq. 10): $P(\bigcup_k\{\beta_{jk}\neq0\}\mid Y)$. **Trait
  PIP:** $P(\beta_{jk}\ne0\mid Y)$. **Group PIP:** at least one coefficient in
  the group is nonzero. The individual indicators are not identified when
  their product is zero ([M] Remark 5), so all PIPs use
  $z_{jk}=1(B_{jk}\ne0)$.
* **BFDR** ([M] eq. 11, [N]): select the largest set of top-ranked predictors
  with $\mathrm{mean}(1-PIP)\le\alpha$. Version 1.0 picked the grid threshold
  whose BFDR was *closest* to $\alpha$, which can exceed it.
* **Subset PIP** ([M] eq. 12): $P(\beta_{jk}\ne0\ \forall k\in M\mid Y)$.
* **Pattern probabilities.** With a pattern prior and joint pattern updates
  (§4.2b; the default for $q\le4$), `subset_pip()` and `best_subset()` use
  the Rao–Blackwellised probabilities (`estimator = "auto"`). Otherwise, and
  with `estimator = "freq"`, they use the pattern frequencies of the stored
  draws.
  `fit$draws$size_prob` holds $P(|z_j|=k\mid z_j\ne\emptyset)$ for each draw,
  under every model. `"bayes_factor"` divides by its average.
* **Best subset.** `best_subset()` offers `"map"` (posterior mode of the
  support pattern, the Bayes rule for exact recovery; default),
  `"bayes_factor"`, `"median"`, and `"permutation"` (Algorithm 1 of [M], with
  the manuscript's cell permutation or the authors' original row-resampling
  reference). See `legacy/sim/benchmark_subsets.md` for the comparison.
* **Credible subsets.** `credible_subset()` reports a set instead of one
  pattern, using $P(z_j=M\mid z_j\ne\emptyset,Y)$. With `"pattern"`
  (default) it keeps the most probable patterns until their total reaches
  the level (a highest-posterior-density set). The *core* is their
  intersection and the *possible* traits their union, so the posterior
  probability that core $\subseteq$ true support $\subseteq$ possible is at
  least the level. With `"marginal"` the core is
  $\{k:P(z_{jk}=1\mid z_j\ne\emptyset)\ge\text{level}\}$ and the possible
  traits $\{k:P(\cdot)>1-\text{level}\}$. See
  `legacy/sim/benchmark_credible.md`. With `"bfdr"` the core is the
  largest set of top-ranked predictor-trait pairs, over all predictors
  shown, whose mean of $1-P(\beta_{jk}\ne0\mid Y)$ is at most
  $1-\text{level}$ (the BFDR rule above applied to trait PIPs), and a trait
  is excluded when it is in the largest bottom-ranked set whose mean trait
  PIP is at most $1-\text{level}$.

## 9. Differences from [S] and from version 1.0

| Item | [S] | v1.0 code | v2.0 |
|---|---|---|---|
| $b_j$ mean | misses $\Omega_{kk'}$ cross-trait residual terms | ridge on all of $X$, masked by $Z$; ignores $B_{-j}$ | exact (§4.1) |
| $b_j$ covariance | $s^2F\Sigma F$ | same, as dense block-diagonal $pq\times pq$ | $P_j^{-1}$ (§4.1) |
| $\omega$ odds | $\Sigma_{kk}^{-1}$, column $k$ only | full $\Omega$ (correct) | full $\Omega$ |
| prior factor of $b_j$ | $s^{-1}$ | — | $s^{-q}$ |
| $\Sigma$ scale | $s^2B^\top B$ | $s^{-2}b^\top b$ (correct) | $s^{-2}b^\top b$ |
| probit $\xi$ | truncated normal | folded normal | truncated normal (log-scale inverse CDF) |
| probit design / mean | $[\vec0,\vec A]$, $\Sigma_dM_d$ | correct for $\mu_d=0$ | $[\mathbf1,A]$, $V_d^{-1}m_d$, any $\mu_d$ |
| $\pi^{(\gamma)},\pi^{(\omega)}$ | per group / per predictor | shared | shared (documented) |
| $s^2$ prior | $IG(1,\nu)$ + MCEM | $1/s^2$ | $IG(1,0.1)$; $1/s^2$ and `mcem_nu()` available |
| singletons in $\pi^{(\alpha)}$ | — | forced to 1 but counted | excluded |
| group labels | — | must be $1..G$, sorted, contiguous | any labels |
| Bernoulli draws | — | $\pi/(\pi+(1-\pi)e^{x})$ | log-odds with `plogis` |
| BFDR | — | closest to $\alpha$ | largest set with BFDR $\le\alpha$ |
| sampler | conditional [KM] | conditional, $O(np^2q^2)$ | collapsed (default) or conditional, $n$-free |
| pattern prior | independent $\omega$ given $\gamma$ | same | `"size"` by default (§2b); the paper's with `pattern = "paper"` |
| $s^2$, $\pi^{(\omega)}$, $d$ updates | condition on all of $b$, $\omega$, $\gamma$ | same | pseudo-prior draws integrated out (§4.5b, §4.8b, §4.9b, §4.8c–4.9c) |
