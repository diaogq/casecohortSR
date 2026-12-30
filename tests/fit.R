library(casecohortSR)

set.seed(122)
n <- 100L
w <- cbind(w1 = rnorm(n), w2 = rbinom(n, 1, 0.45))
z <- cbind(z1 = rnorm(n))
x <- cbind(x1 = 0.4 * w[, 1] + rnorm(n),
           x2 = rbinom(n, 1, plogis(w[, 2] - 0.5)))
y <- 0.5 + 0.6 * x[, 1] - 0.3 * x[, 2] + 0.4 * z[, 1] + rnorm(n)
failure <- rexp(n, 0.26 * exp(0.2 * y + 0.3 * x[, 1]))
censoring <- runif(n, 0.5, 3)
time <- round(pmin(failure, censoring), 1)
status <- failure <= censoring
subcohort <- seq_len(n) %in% sample.int(n, 55)
valid <- status | subcohort
x_obs <- x
x_obs[!valid, ] <- NA_real_

drm <- casecohort_drm(time, status, y, x_obs, w, z, subcohort = subcohort,
                      information = TRUE)
pan <- casecohort_pan(time, status, y, x_obs, subcohort, w, z, information = TRUE)
stopifnot(drm$convergence == 0L, pan$convergence == 0L, any(!valid),
          drm$max_score < 0.01, pan$max_score < 0.01,
          identical(dim(drm$exposure$tilt), c(2L, 2L)),
          abs(sum(drm$exposure$mass) - 1) < 1e-12,
          all(drm$exposure$mass > 0), all(drm$baseline$jump > 0),
          all(diag(vcov(drm)) > 0), all(diag(vcov(pan)) > 0))

# With fully observed exposures, the joint fit separates into Cox and
# Gaussian regression. Test tied events against Breslow rather than Efron.
cox <- survival::coxph(survival::Surv(time, status) ~ y + x + w + z, ties = "breslow")
ols <- stats::lm(y ~ x + w + z)
full <- casecohort_drm(time, status, y, x, w, z)
stopifnot(max(abs(full$gamma - stats::coef(cox))) < 5e-4,
          max(abs(full$beta - stats::coef(ols))) < 5e-4,
          abs(full$sigma2 - mean(stats::residuals(ols)^2)) < 5e-4)

# The first-stage Pan hazard counts all observed failures at a tied time.
weights <- ifelse(status, 1, n / sum(subcohort))
eta <- drop(cbind(y, x, w, z) %*% pan$first_stage_gamma)
jumps <- vapply(pan$baseline$time, function(at) {
    sum(status & time == at) / sum((weights * exp(eta))[valid & time >= at])
}, numeric(1))
stopifnot(anyDuplicated(time[status]) > 0, max(abs(jumps - pan$baseline$jump)) < 1e-11)

# The Gaussian weights use the covariance of subcohort w and Scott's rule.
expected_bandwidth <- sum(subcohort)^(-2 / (4 + ncol(w))) * stats::cov(w[subcohort, ])
stopifnot(isTRUE(all.equal(expected_bandwidth, pan$bandwidth)))
discrete <- casecohort_pan(time, status, y, x_obs, subcohort, w[, 2], z,
                           kernel = "discrete", information = TRUE)
unconditional <- casecohort_drm(time, status, y, x_obs[, 1], subcohort = subcohort)
stopifnot(discrete$convergence == 0L, unconditional$convergence == 0L,
          identical(dim(unconditional$exposure$tilt), c(0L, 1L)))
bad_x <- x_obs
bad_x[which(status)[1L], 1] <- NA
stopifnot(inherits(try(casecohort_drm(time, status, y, bad_x, w, z), silent = TRUE),
                 "try-error"))

# Compare each analytic score with finite differences at a point away
# from the optimum. Cover both complete and integrated record branches.
check_score <- function(pointer, theta) {
    theta <- unname(theta) + rep(c(0.04, -0.05, 0.02), length.out = length(theta))
    evaluate <- casecohortSR:::likelihood_evaluate
    numeric_gradient <- vapply(seq_along(theta), function(j) {
        upper <- lower <- theta
        upper[j] <- upper[j] + 1e-5
        lower[j] <- lower[j] - 1e-5
        (evaluate(pointer, upper)$value - evaluate(pointer, lower)$value) / 2e-5
    }, numeric(1))
    stopifnot(max(abs(evaluate(pointer, theta)$gradient - numeric_gradient)) < 1e-6)
}

support <- drm$exposure$support
index <- integer(n)
index[valid] <- seq_len(sum(valid))
stopifnot(nrow(support) == sum(valid))
risk_end <- findInterval(time, pan$baseline$time)
create <- casecohortSR:::likelihood_create
drm_pointer <- create(y, as.integer(status), index, risk_end, cbind(w, z), support,
                      ncol(w), nrow(drm$baseline), matrix(numeric(), 0, 0), numeric())
check_score(drm_pointer, drm$parameters)

donors <- which(subcohort)
supplemental <- which(status & !subcohort)
smoothing <- casecohortSR:::kernel_weights(w, donors, which(!valid), "gaussian", pan$bandwidth)
log_weights <- rbind(smoothing$log_weights, matrix(-Inf, length(supplemental), sum(!valid)))
points <- c(donors, supplemental)
pan_pointer <- create(y, as.integer(status), match(seq_len(n), points, nomatch = 0L),
                      risk_end, cbind(w, z), x[points, ], ncol(w),
                      nrow(pan$baseline), log_weights, pan$baseline$jump)
check_score(pan_pointer, pan$parameters)

# A donor log-weight perturbation changes the fitted-parameter score by
# that donor's contribution to the kernel covariance.
nd <- length(donors)
q <- casecohortSR:::pan_donor_scores(pan_pointer, pan$parameters, nd)
stopifnot(all(dim(q) == c(nd, length(pan$parameters))),
          max(abs(colSums(q))) < 1e-10)
reweighted_score <- function(donor, delta) {
    changed <- log_weights
    changed[donor, ] <- changed[donor, ] + delta
    changed <- sweep(changed, 2L, log(colSums(exp(changed))), "-")
    pointer <- create(y, as.integer(status), match(seq_len(n), points, nomatch = 0L),
                      risk_end, cbind(w, z), x[points, ], ncol(w),
                      nrow(pan$baseline), changed, pan$baseline$jump)
    -casecohortSR:::likelihood_evaluate(pointer, pan$parameters)$gradient
}
for (donor in c(1L, nd %/% 2L, nd)) {
    finite_difference <- (reweighted_score(donor, 1e-5) - reweighted_score(donor, -1e-5)) / 2e-5
    stopifnot(max(abs(finite_difference - q[donor, ])) < 1e-7)
}
conditional <- pan$conditional_covariance
expected_adjustment <- nd * conditional %*% stats::cov(q) %*% conditional
stopifnot(max(abs(pan$kernel_donor_adjustment - expected_adjustment)) < 1e-10,
          max(abs(pan$covariance - conditional - expected_adjustment)) < 1e-10,
          all(diag(pan$kernel_donor_adjustment) >= 0),
          any(diag(pan$kernel_donor_adjustment) > 0),
          !is.null(discrete$kernel_donor_adjustment), all(is.finite(discrete$covariance)),
          any(diag(discrete$kernel_donor_adjustment) > 0))
full_pan <- casecohort_pan(time, status, y, x, rep(TRUE, n), w, z, information = TRUE)
stopifnot(full_pan$convergence == 0L, !is.null(full_pan$covariance),
          all(full_pan$kernel_donor_adjustment == 0),
          identical(full_pan$covariance, full_pan$conditional_covariance))
