library(casecohortSR)

# Rounded follow-up creates ties. The first row precedes the first event and is
# excluded from the subcohort so its missing-exposure term has fixed zero hazard.
set.seed(549)
n <- 112L
w <- cbind(w1 = rnorm(n), w2 = rbinom(n, 1, 0.5))
z <- cbind(z1 = rnorm(n))
x <- cbind(x1 = 0.25 * w[, 1] + rnorm(n),
           x2 = rbinom(n, 1, plogis(0.4 * w[, 2] - 0.2)))
predictor <- 0.15 + 0.3 * x[, 1] - 0.25 * x[, 2] + 0.15 * w[, 1] + 0.12 * z[, 1]
censoring <- runif(n, 0.6, 2.8)
sampled <- seq_len(n) %in% sample(seq.int(2L, n), 69L)
create <- casecohortSR:::likelihood_create
evaluate <- casecohortSR:::likelihood_evaluate
information <- casecohortSR:::likelihood_information

make_pointer <- function(fit, method, family, y, status, time, subcohort) {
    valid <- status | subcohort
    nt <- nrow(fit$baseline)
    risk_end <- findInterval(time, fit$baseline$time)
    if (method == "DRM") {
        support <- fit$exposure$support
        stopifnot(nrow(support) == sum(valid))
        index <- integer(n)
        index[valid] <- seq_len(sum(valid))
        return(create(y, as.integer(status), index, risk_end, cbind(w, z), support,
                      ncol(w), nt, matrix(numeric(), 0, 0), numeric(), family))
    }
    donors <- which(subcohort)
    supplemental <- which(status & !subcohort)
    weights <- casecohortSR:::kernel_weights(w, donors, which(!valid), "gaussian", fit$bandwidth)
    log_weights <- rbind(weights$log_weights, matrix(-Inf, length(supplemental), sum(!valid)))
    rows <- c(donors, supplemental)
    create(y, as.integer(status), match(seq_len(n), rows, nomatch = 0L), risk_end,
           cbind(w, z), x[rows, , drop = FALSE], ncol(w), nt, log_weights, fit$baseline$jump, family)
}

check_information <- function(pointer, theta) {
    evaluate_value <- function(par) evaluate(pointer, par)$value
    evaluate_gradient <- function(par) evaluate(pointer, par)$gradient
    analytic <- information(pointer, theta)
    numerical <- stats::optimHess(theta, evaluate_value, evaluate_gradient,
                                  control = list(ndeps = rep(1e-5, length(theta))))
    error <- abs(analytic - numerical)
    scaled <- max(error / pmax(1, abs(numerical)))
    stopifnot(all(is.finite(analytic)), identical(analytic, t(analytic)), scaled < 2e-6)
    c(max_absolute_entry_difference = max(error), max_scaled_entry_difference = scaled)
}

results <- list()
for (family in c("gaussian", "binomial", "poisson")) {
    y <- switch(family, gaussian = predictor + rnorm(n),
                binomial = rbinom(n, 1, plogis(predictor)), poisson = rpois(n, exp(predictor)))
    failure <- rexp(n, 0.27 * exp(0.15 * y + 0.2 * x[, 1]))
    status <- failure <= censoring
    time <- round(pmin(failure, censoring), 1) + 0.1
    time[1L] <- 0
    status[1L] <- FALSE
    stopifnot(anyDuplicated(time[status]) > 0L)
    for (validation in c("case-cohort", "complete")) {
        subcohort <- if (validation == "complete") rep(TRUE, n) else sampled
        x_used <- x
        x_used[!(status | subcohort), ] <- NA_real_
        for (method in c("DRM", "Pan")) {
            fit_method <- if (method == "DRM") casecohort_drm else casecohort_pan
            input <- list(time = time, status = status, y = y, x = x_used, w = w, z = z,
                          subcohort = subcohort, information = TRUE, family = family)
            fit <- do.call(fit_method, input)
            numeric_fit <- do.call(fit_method, c(input, list(hessian = "numerical")))
            stopifnot(fit$convergence == 0L, numeric_fit$convergence == 0L,
                      fit$hessian_method == "analytic",
                      numeric_fit$hessian_method == "numerical",
                      identical(fit$parameters, numeric_fit$parameters))
            pointer <- make_pointer(fit, method, family, y, status, time, subcohort)
            theta <- unname(fit$parameters)
            errors_at <- check_information(pointer, theta)
            errors_away <- check_information(pointer, theta + rep(c(0.04, -0.05, 0.02),
                                                                  length.out = length(theta)))
            se <- sqrt(diag(vcov(fit)))
            numerical_se <- sqrt(diag(vcov(numeric_fit)))
            se_error <- max(abs(se - numerical_se) / numerical_se)
            stopifnot(all(is.finite(se)), is.finite(se_error), se_error < 5e-4)
            results[[length(results) + 1L]] <- data.frame(
                family = family, method = method, validation = validation,
                parameters = length(theta), hessian_max_abs_at_fit = errors_at[1L],
                hessian_max_scaled_at_fit = errors_at[2L],
                hessian_max_abs_off_fit = errors_away[1L],
                hessian_max_scaled_off_fit = errors_away[2L],
                se_max_relative_difference = se_error, row.names = NULL)
        }
    }
}
if (nzchar(Sys.getenv("CASECOHORT_HESSIAN_CHECK_CSV")))
    write.csv(do.call(rbind, results), Sys.getenv("CASECOHORT_HESSIAN_CHECK_CSV"),
              row.names = FALSE)


# More than one BLAS batch of both prior and posterior mass rows.
n_support <- 74L
n_test <- 150L
nt <- 4L
cheap <- cbind(sin(seq_len(n_test)), cos(seq_len(n_test)))
support <- cbind(seq(-1, 1, length.out = n_support), sin(seq_len(n_support)))
index <- c(seq_len(n_support), rep(0L, n_test - n_support))
last_jump <- rep(seq_len(nt), length.out = n_test)
failure <- as.integer(seq_len(n_test) <= 2L * nt)
response <- as.numeric(seq_len(n_test) %% 2L)
pointer <- create(response, failure, index, last_jump, cheap, support, 2L, nt,
                  matrix(numeric(), 0L, 0L), numeric(), "binomial")
p <- 2L * (1L + ncol(cheap) + ncol(support)) + nt + n_support - 1L +
    2L * ncol(support)
check_information(pointer, 0.06 * sin(seq_len(p)))
