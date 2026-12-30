library(casecohortSR)

set.seed(284)
n <- 110L
w <- rnorm(n)
z <- rbinom(n, 1, 0.45)
x <- 0.3 * w + rnorm(n)
predictor <- 0.2 + 0.35 * x - 0.25 * w + 0.2 * z
subcohort <- seq_len(n) %in% sample.int(n, 73)
censoring <- runif(n, 0.5, 3)
create <- casecohortSR:::likelihood_create
evaluate <- casecohortSR:::likelihood_evaluate

check_gradient <- function(pointer, parameters) {
    theta <- unname(parameters) + rep(c(0.04, -0.05, 0.02), length.out = length(parameters))
    numeric_score <- vapply(seq_along(theta), function(j) {
        upper <- lower <- theta
        upper[j] <- upper[j] + 1e-5
        lower[j] <- lower[j] - 1e-5
        (evaluate(pointer, upper)$value - evaluate(pointer, lower)$value) / 2e-5
    }, numeric(1))
    stopifnot(max(abs(evaluate(pointer, theta)$gradient - numeric_score)) < 1e-6)
}

for (family in c("binomial", "poisson")) {
    y <- if (family == "binomial") rbinom(n, 1, plogis(predictor)) else rpois(n, exp(predictor))
    failure <- rexp(n, 0.3 * exp(0.15 * y + 0.25 * x))
    time <- round(pmin(failure, censoring), 2)
    status <- failure <= censoring
    valid <- status | subcohort
    masked <- replace(x, !valid, NA_real_)
    stopifnot(any(!valid))

    # With complete exposure data, the response likelihood separates from the
    # survival and exposure likelihoods, even when y enters the Cox model.
    glm <- stats::glm(y ~ x + w + z, family = family)
    full <- list(
        casecohort_drm(time, status, y, x, w, z, information = TRUE, family = family),
        casecohort_pan(time, status, y, x, rep(TRUE, n), w, z,
                       information = TRUE, family = family)
    )
    beta_keys <- paste0("beta:", names(full[[1L]]$beta))
    for (fit in full) {
        stopifnot(fit$convergence == 0L, fit$family == family,
                  max(abs(unname(fit$beta) - unname(coef(glm)))) < 5e-4,
                  max(abs(unname(vcov(fit)[beta_keys, beta_keys]) - unname(vcov(glm)))) < 5e-4,
                  is.null(fit$sigma2), is.null(fit$log_sigma2),
                  !("log_sigma2" %in% names(coef(fit))))
    }

    drm <- casecohort_drm(time, status, y, masked, w, z, subcohort = subcohort,
                         information = TRUE, family = family)
    pan <- casecohort_pan(time, status, y, masked, subcohort, w, z,
                         information = TRUE, family = family)
    stopifnot(drm$convergence == 0L, pan$convergence == 0L,
              drm$max_score < 0.02, pan$max_score < 0.02,
              all(diag(vcov(drm)) > 0), all(diag(vcov(pan)) > 0),
              any(diag(pan$kernel_donor_adjustment) > 0))
    risk_end <- findInterval(time, drm$baseline$time)
    support <- drm$exposure$support
    drm_index <- replace(integer(n), valid, match(x[valid], support[, 1]))
    drm_pointer <- create(y, as.integer(status), drm_index, risk_end, cbind(w,z), support,
                          1L, nrow(drm$baseline), matrix(numeric(), 0L, 0L), numeric(), family)
    check_gradient(drm_pointer, drm$parameters)

    donors <- which(subcohort)
    supplemental <- which(status & !subcohort)
    points <- c(donors, supplemental)
    weights <- casecohortSR:::kernel_weights(matrix(w), donors, which(!valid),
                                             "gaussian", pan$bandwidth)$log_weights
    weights <- rbind(weights, matrix(-Inf, length(supplemental), sum(!valid)))
    pan_index <- match(seq_len(n), points, nomatch = 0L)
    pan_create <- function(weights) {
        create(y, as.integer(status), pan_index, risk_end, cbind(w,z),
               matrix(x[points]), 1L, nrow(pan$baseline), weights, pan$baseline$jump, family)
    }
    pan_pointer <- pan_create(weights)
    check_gradient(pan_pointer, pan$parameters)

    # Independent probability calculation checks both the observed and integrated
    # record contributions, including the Poisson factorial term.
    survival <- function(row, exposure, jumps) {
        eta <- sum(c(y[row], exposure, w[row], z[row]) * pan$gamma)
        -(c(0, cumsum(jumps))[risk_end[row] + 1L]) * exp(eta) +
            if (status[row]) eta + log(jumps[risk_end[row]]) else 0
    }
    response <- function(row, exposure) {
        eta <- sum(c(1, exposure, w[row], z[row]) * pan$beta)
        if (family == "binomial") dbinom(y[row], 1, plogis(eta), log = TRUE)
        else dpois(y[row], exp(eta), log = TRUE)
    }
    contributions <- vapply(seq_len(n), function(i) {
        joint <- function(value) survival(i, value, pan$baseline$jump) + response(i, value)
        if (valid[i]) return(joint(x[i]))
        column <- match(i, which(!valid))
        log(sum(exp(weights[, column] + vapply(x[points], joint, numeric(1)))))
    }, numeric(1))
    stopifnot(abs(sum(contributions) - pan$loglik) < 1e-9)
    donor_score <- casecohortSR:::pan_donor_scores(pan_pointer, pan$parameters, length(donors))
    shifted_score <- function(step) {
        updated <- weights
        updated[1L, ] <- updated[1L, ] + step
        updated <- sweep(updated, 2L, log(colSums(exp(updated))), "-")
        -evaluate(pan_create(updated), pan$parameters)$gradient
    }
    stopifnot(max(abs(colSums(donor_score))) < 1e-10,
              max(abs((shifted_score(1e-5) - shifted_score(-1e-5)) / 2e-5 -
                      donor_score[1L, ])) < 1e-7)
    bad_y <- replace(y, 1L, if (family == "binomial") 2 else 0.5)
    stopifnot(inherits(try(casecohort_drm(time, status, bad_y, x, family = family),
                          silent = TRUE), "try-error"))
    if (family == "binomial") {
        logical_fit <- casecohort_pan(time, status, as.logical(y), masked, subcohort, w, z,
                                      family = family)
        stopifnot(identical(coef(logical_fit), coef(pan)))
    }
}

