\name{casecohort_drm}
\alias{casecohort_drm}
\alias{casecohort_pan}
\alias{coef.casecohort_sr}
\alias{vcov.casecohort_sr}
\alias{print.casecohort_sr}
\title{Fit joint secondary-response models in a case-cohort study}
\description{
Fit a Cox model for the event time and a generalized linear model for the
secondary response when expensive exposures are measured in a case-cohort
validation sample.
}
\usage{
casecohort_drm(time, status, y, x, w = NULL, z = NULL,
               validated = NULL, subcohort = NULL,
               control = list(), information = FALSE,
               family = c("gaussian", "binomial", "poisson"),
               hessian = c("analytic", "numerical"))

casecohort_pan(time, status, y, x, subcohort, w = NULL, z = NULL,
               kernel = c("gaussian", "discrete"), bandwidth = NULL,
               control = list(), information = FALSE,
               family = c("gaussian", "binomial", "poisson"),
               hessian = c("analytic", "numerical"))

\method{coef}{casecohort_sr}(object, ...)
\method{vcov}{casecohort_sr}(object, ...)
\method{print}{casecohort_sr}(x, ...)
}
\arguments{
  \item{time}{Nonnegative observed event or censoring times for all subjects.}
  \item{status}{Logical or 0/1 event indicator. All observed failures must be validated.}
  \item{y}{Fully observed secondary response with variation across subjects.
    Use numeric data for Gaussian, numeric 0/1 or logical data for binomial,
    and nonnegative integer counts for Poisson.}
  \item{x}{Numeric matrix of expensive exposures, one row per subject, or a
    vector for one exposure. In \code{print}, a fitted model object.}
  \item{w}{Fully observed numeric covariates that enter the exposure model
    or the kernel, as well as both regressions. Use \code{NULL} for none.}
  \item{z}{Other fully observed numeric covariates for both regressions.
    Use \code{NULL} for none.}
  \item{validated}{Optional logical or 0/1 indicator of exposed-covariate
    measurement. If both indicators are omitted, finite rows of \code{x}
    define validation.}
  \item{subcohort}{Logical or 0/1 indicator of the simple random subcohort.
    Its union with the observed failures defines validation. Required for
    \code{casecohort_pan}.}
  \item{kernel}{Use a multivariate Gaussian kernel or exact matching on every
    column of \code{w}. Exact matching requires a matching subcohort donor
    for every non-validated record.}
  \item{bandwidth}{Positive definite Gaussian bandwidth matrix. The default
    is the subcohort sample covariance of \code{w} times
    \eqn{n_0^{-2/(4+d_W)}}. A single variance is accepted for one column.}
  \item{control}{List passed to \code{optim} for BFGS optimization.
    Defaults include \code{maxit = 1500} and \code{reltol = 1e-11}.}
  \item{information}{Whether to compute and invert the observed information
    at the fit. This can be costly for the joint NPMLE.}
  \item{family}{Response family. \code{"gaussian"} fits an identity-link
    linear regression with estimated variance. \code{"binomial"} fits a
    Bernoulli logistic regression. \code{"poisson"} fits a log-link count
    regression. The Gaussian family is the default.}
  \item{hessian}{Method for the observed information when
    \code{information = TRUE}. The default \code{"analytic"} uses the C++
    Hessian of the negative log likelihood. \code{"numerical"} uses
    finite differences of the analytic score. Both methods use the same
    optimizer and Pan donor adjustment.}
  \item{object}{A fitted \code{casecohort_sr} object.}
  \item{...}{For \code{print}, additional arguments for printing the
    coefficient vector. Ignored by \code{coef} and \code{vcov}.}
}
\details{
The survival linear predictor uses \code{y}, \code{x}, \code{w}, and \code{z}
without an intercept. The secondary regression uses an intercept,
\code{x}, \code{w}, and \code{z}. Non-validated exposure values are ignored
when an indicator is supplied. Supply \code{NA} for unmeasured exposures
when validation is inferred from the data.

\code{casecohort_drm} maximizes the joint observed-data likelihood over the
regression coefficients, the Gaussian variance when applicable, the baseline
hazard jumps at
distinct event times, and the exponential-tilt exposure distribution.
The exposure baseline is supported on distinct validated exposure
vectors. The exponential tilt is \eqn{x^T B^T w} and the baseline mass
vector is normalized to sum to one. The likelihood assumes that, given
\code{w}, the exposure law does not depend on \code{z}, and uses the
manuscript's cohort-level censoring assumptions for dropping the
censoring factors.

\code{casecohort_pan} generalizes the comparator to multiple exposure
columns and a multivariate kernel on \code{w}. A weighted Cox fit on
validated records uses weight one for failures and weight \eqn{n/n_0}
for censored subcohort members. The corresponding Breslow hazard jumps
use the observed number of failures at each distinct time. These jumps
and the subcohort kernel weights are held fixed in the second-stage
joint likelihood for the survival and secondary-response coefficients
and the Gaussian variance when applicable. The weighting presumes a simple random subcohort.

With \code{information = TRUE}, Pan's covariance adds the kernel-donor
adjustment from the original C implementation to the plug-in
second-stage covariance. Here \eqn{V_0} is the inverse observed information
for the summed second-stage log likelihood, and \eqn{Q_j} is donor \eqn{j}'s
sum of posterior-weighted, centered score contributions over the
non-validated records. The adjustment is
\eqn{n_0 V_0 \widehat{\mathrm{Cov}}(Q_j) V_0}, using the sample covariance
across the subcohort donors. It is zero when every record is validated.
The first-stage hazard and the bandwidth are held fixed in this adjustment.
}
\value{
Both fit functions return a \code{casecohort_sr} object with named
\code{gamma} (survival) and \code{beta} (secondary response) coefficients,
\code{family}, a \code{baseline} data frame of event times, jumps and cumulative hazard, the \code{loglik}, and optimizer
diagnostics (\code{convergence}, \code{counts}, and \code{max_score}).
A convergence code of zero is returned by \code{optim} on success.
The DRM fit also returns \code{exposure} with the support, baseline mass,
and tilt matrix. The Pan fit returns \code{first_stage_gamma},
\code{kernel}, and \code{bandwidth}. If requested and positive definite,
the fitted covariance matrix is available in \code{covariance}.
The information calculation is recorded in \code{hessian_method}.
For Pan, \code{conditional_covariance} and \code{kernel_donor_adjustment}
give the two components of the adjusted covariance. For DRM, the covariance
is the inverse of the joint observed information.
Gaussian fits report \code{sigma2} and \code{log_sigma2}. These fields are
\code{NULL} for binomial and Poisson fits. \code{coef} returns both sets of
regression coefficients and includes log variance for Gaussian fits.
\code{vcov} returns the corresponding fitted covariance submatrix when available.
}
\references{
Zhong, W. and Diao, G. (2026).
Joint Semiparametric Regression Models for Secondary Response in Case-Cohort Studies.
Technical report.

Use \code{citation("casecohortSR")} for bibliographic entries.

Pan, Y., Cai, J., Kim, S., and Zhou, H. (2018).
Regression analysis for secondary response variable in a case-cohort study.
\emph{Biometrics}, 74(3), 1014--1022.
\doi{10.1111/biom.12838}
}

\examples{
set.seed(122)
n <- 100L
w <- cbind(w1 = rnorm(n), w2 = rbinom(n, 1, 0.45))
z <- rnorm(n)
x <- cbind(x1 = 0.4 * w[, 1] + rnorm(n),
           x2 = rbinom(n, 1, plogis(w[, 2] - 0.5)))
y <- 0.5 + 0.6 * x[, 1] - 0.3 * x[, 2] + 0.4 * z + rnorm(n)
failure <- rexp(n, 0.26 * exp(0.2 * y + 0.3 * x[, 1]))
censoring <- runif(n, 0.5, 3)
time <- round(pmin(failure, censoring), 1)
status <- failure <= censoring
subcohort <- seq_len(n) \%in\% sample.int(n, 55L)

# Expensive exposures are observed for subcohort members and all cases.
x[!(status | subcohort), ] <- NA_real_

drm <- casecohort_drm(time, status, y, x, w = w, z = z,
                      subcohort = subcohort)
pan <- casecohort_pan(time, status, y, x, subcohort, w = w, z = z)
cbind(DRM = drm$beta, Pan = pan$beta)
}
