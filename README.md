# casecohortSR

This package implements the joint density-ratio NPMLE for a generalized linear
secondary response and a multivariate version of the Pan et al. (2018)
estimated-likelihood comparator. Both functions use the same compiled C++
likelihood and analytic score for the event and secondary-response models. The
R interface handles data preparation, weighted Cox initialization, and
optimization.

## Availability and citations

Weibin Zhong and Guoqing Diao are the authors. Guoqing Diao is the maintainer. The package is publicly available on [GitHub](https://github.com/diaogq/casecohortSR) under the [GNU General Public License version 3 (GPL-3)](COPYING). All R code used for the simulation studies and the real-data application will also be made publicly available.

Use `citation("casecohortSR")` to cite the technical report by Zhong and Diao (2026) and the article by Pan et al. (2018).

The authors used generative AI to assist with adapting their original C and R code into the package. The manuscript and Computational Supplement provide the full disclosure.

## Installation and example

Use R 4.1 or later and a C++ toolchain. To install from GitHub, run:

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_github("diaogq/casecohortSR", upgrade = "never",
                       repos = "https://cloud.r-project.org")
```

To install the archived version from the reproducibility bundle, install
**Rcpp** and **survival** from CRAN if needed, then run this command from
the bundle's `analysis/` directory:

```r
install.packages("casecohortSR_0.1.3.tar.gz", repos = NULL, type = "source")
```

```r
library(casecohortSR)
set.seed(122)
n <- 160L
w <- cbind(w1 = rnorm(n), w2 = rnorm(n))
z <- cbind(z1 = rbinom(n, 1, 0.5))
x <- cbind(x1 = 0.4 * w[, 1] + rnorm(n),
           x2 = -0.3 * w[, 2] + rnorm(n))
y <- 0.5 + 0.6 * x[, 1] - 0.3 * x[, 2] + 0.4 * z[, 1] + rnorm(n)
failure <- rexp(n, 0.22 * exp(0.2 * y + 0.3 * x[, 1]))
censoring <- runif(n, 0.5, 3)
time <- pmin(failure, censoring)
status <- failure <= censoring
subcohort <- seq_len(n) %in% sample.int(n, 65)
x[!(subcohort | status), ] <- NA_real_

drm <- casecohort_drm(time, status, y, x, w, z, subcohort = subcohort)
pan <- casecohort_pan(time, status, y, x, subcohort, w, z)
coef(drm)
coef(pan)
```

## Binary and count secondary responses

Both fitting functions take a `family` argument. Use `family = "binomial"`
for a logistic regression of a binary 0/1 response or `family = "poisson"`
for a log-linear regression of a nonnegative integer count. In both cases,
`y` is fully observed and also enters the Cox regression. The default
`family = "gaussian"` fits linear regression and estimates its variance.
The binomial and Poisson fits have fixed dispersion.

```r
# Use the appropriate response vector from the case-cohort dataset.
drm_binary <- casecohort_drm(time, status, y_binary, x, w, z,
                             subcohort = subcohort, family = "binomial")
pan_count <- casecohort_pan(time, status, y_count, x, subcohort, w, z,
                            family = "poisson")
```

## Observed information

With `information = TRUE`, both methods use an analytic C++ Hessian by
default. Set `hessian = "numerical"` to use the finite-difference Hessian
from version 0.1.2. The likelihood optimizer and the Pan donor adjustment
are shared by both options. The derivation is available from
`system.file("hessian-derivation.md", package = "casecohortSR")`.

## Relation to the supplied programs

- `CoxRegDRM_R.R` wraps the joint model in `CoxRegDRM_ties.c`. The package
  ports its likelihood and uses log-sum-exp for the exposure mixtures, a
  one-dimensional validation indicator, and analytic gradients. It uses the
  normalized Gaussian density, so the reported log likelihood includes its
  additive normalization constant.
- Pan's comparator exists in `NPEL_ties.c` and is called by the simulation
  drivers. It already handles multiple exposure columns and smoothing
  coordinates. `casecohort_pan()` retains the weighted Cox/Breslow first stage
  and subcohort donor weights. The Breslow jump counts all failures at a tied
  time, where the legacy `WCox_h0_H0` helper used a numerator of one.
- `information = TRUE` computes a fitted covariance. Pan's covariance includes
  the original C kernel-donor adjustment. The fitted object exposes
  `conditional_covariance` and `kernel_donor_adjustment` separately. The
  adjustment holds the first-stage hazard and the bandwidth fixed.
  The two methods report the optimizer code and maximum absolute score.
- The package contains no manuscript, study data, or original C dependencies.

Pan, Cai, Kim and Zhou (2018), *Biometrics*, 74(3), 1014–1022.
[DOI 10.1111/biom.12838](https://doi.org/10.1111/biom.12838).
