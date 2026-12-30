casecohort_drm <- function(time, status, y, x, w = NULL, z = NULL,
                           validated = NULL, subcohort = NULL,
                           control = list(), information = FALSE,
                           family = c("gaussian", "binomial", "poisson"),
                           hessian = c("analytic", "numerical")) {
    data <- cohort_data(time, status, y, x, w, z, validated, subcohort, match.arg(family))
    points <- data$x[data$validated, , drop = FALSE]
    keys <- do.call(paste, lapply(seq_len(ncol(points)), function(j) {
        column <- points[, j]
        column[column == 0] <- 0
        sprintf("%.17g", column)
    }))
    support <- points[!duplicated(keys), , drop = FALSE]
    index <- integer(data$n)
    index[data$validated] <- match(keys, unique(keys))

    initial <- initial_fit(data)
    fit <- fit_likelihood(data, support, index, initial, control, information, match.arg(hessian))
    fit$exposure <- list(support = support, mass = fit$mass, tilt = fit$tilt)
    fit$mass <- fit$tilt <- NULL
    fit
}

casecohort_pan <- function(time, status, y, x, subcohort, w = NULL, z = NULL,
                           kernel = c("gaussian", "discrete"), bandwidth = NULL,
                           control = list(), information = FALSE,
                           family = c("gaussian", "binomial", "poisson"),
                           hessian = c("analytic", "numerical")) {
    kernel <- match.arg(kernel)
    data <- cohort_data(time, status, y, x, w, z, NULL, subcohort, match.arg(family))
    if (is.null(data$subcohort))
        stop("Pan's estimator requires the subcohort indicator.", call. = FALSE)
    donors <- which(data$subcohort)
    supplemental <- which(data$validated & !data$subcohort)

    # Each donor has its own kernel weight even if its exposure is repeated.
    rows <- c(donors, supplemental)
    support <- data$x[rows, , drop = FALSE]
    index <- match(seq_len(data$n), rows, nomatch = 0L)
    smoothing <- kernel_weights(data$w, donors, which(!data$validated), kernel, bandwidth)
    log_weights <- rbind(smoothing$log_weights,
                         matrix(-Inf, length(supplemental), sum(!data$validated)))

    initial <- initial_fit(data)
    fit <- fit_likelihood(data, support, index, initial, control, information, match.arg(hessian),
                          pan_jumps = initial$jumps, pan_weights = log_weights)
    fit$first_stage_gamma <- setNames(initial$gamma, names(fit$gamma))
    fit$kernel <- kernel
    fit$bandwidth <- smoothing$bandwidth
    fit
}

cohort_data <- function(time, status, y, x, w, z, validated, subcohort, family) {
    n <- length(time)
    numeric_column <- function(value, label) {
        if (!is.numeric(value) || !is.null(dim(value)) ||
            length(value) != n || any(!is.finite(value)))
            stop(label, " must be a finite numeric vector with one value per subject.",
                 call. = FALSE)
        as.double(value)
    }
    indicator <- function(value, label) {
        if ((!is.logical(value) && !is.numeric(value)) || !is.null(dim(value)) ||
            length(value) != n || anyNA(value) || !all(value %in% 0:1))
            stop(label, " must be a logical or 0/1 vector with one value per subject.",
                 call. = FALSE)
        as.logical(value)
    }
    numeric_matrix <- function(value, label, optional = TRUE) {
        if (is.null(value)) {
            if (optional) return(matrix(numeric(), n, 0L))
            stop(label, " is required.", call. = FALSE)
        }
        if (is.null(dim(value))) value <- matrix(value, ncol = 1L)
        value <- as.matrix(value)
        if (!is.numeric(value) || nrow(value) != n || (!optional && !ncol(value)))
            stop(label, " must have one numeric row per subject.", call. = FALSE)
        if (is.null(colnames(value)) && ncol(value))
            colnames(value) <- paste0(label, seq_len(ncol(value)))
        storage.mode(value) <- "double"
        value
    }
    if (!n) stop("At least one subject is required.", call. = FALSE)
    time <- numeric_column(time, "time")
    if (any(time < 0)) stop("time must be nonnegative.", call. = FALSE)
    status <- indicator(status, "status")
    if (!any(status)) stop("At least one observed failure is required.", call. = FALSE)
    if (family == "binomial" && is.logical(y) && is.null(dim(y))) y <- as.double(y)
    y <- numeric_column(y, "y")
    if (family == "binomial" && !all(y %in% 0:1))
        stop("Binomial y must be coded 0/1.", call. = FALSE)
    if (family == "poisson" && any(y < 0 | y != floor(y)))
        stop("Poisson y must contain nonnegative integers.", call. = FALSE)
    if (all(y == y[1L])) {
        message <- if (family == "gaussian") "y must vary to estimate its variance."
                   else "y must vary because it also enters the survival regression."
        stop(message, call. = FALSE)
    }
    x <- numeric_matrix(x, "x", optional = FALSE)
    w <- numeric_matrix(w, "w")
    z <- numeric_matrix(z, "z")
    if (any(!is.finite(w)) || any(!is.finite(z)))
        stop("w and z must be fully observed and finite.", call. = FALSE)

    if (!is.null(subcohort)) {
        subcohort <- indicator(subcohort, "subcohort")
        if (!any(subcohort)) stop("The subcohort must contain at least one subject.", call. = FALSE)
        if (!is.null(validated) && any(indicator(validated, "validated") != (status | subcohort)))
            stop("validated must equal the union of cases and subcohort members.", call. = FALSE)
        validated <- status | subcohort
    } else if (is.null(validated)) {
        validated <- rowSums(is.finite(x)) == ncol(x)
    } else {
        validated <- indicator(validated, "validated")
    }
    if (any(status & !validated))
        stop("Every observed failure must have a validated exposure.", call. = FALSE)
    if (any(!is.finite(x[validated, , drop = FALSE])))
        stop("All exposure columns must be finite in validated rows.", call. = FALSE)

    events <- sort(unique(time[status]))
    list(n = n, time = time, status = status, y = y, x = x, w = w, z = z,
         cheap = cbind(w, z), validated = validated, subcohort = subcohort,
         events = events, risk_end = findInterval(time, events), family = family)
}

initial_fit <- function(data) {
    valid <- data$validated
    y <- data$y[valid]
    predictors <- cbind(data$x[valid, , drop = FALSE], data$cheap[valid, , drop = FALSE])
    xs <- cbind(y, predictors)
    xr <- cbind(1, predictors)
    time <- data$time[valid]
    status <- data$status[valid]
    weight <- rep(1, sum(valid))
    if (!is.null(data$subcohort)) weight[!status] <- data$n / sum(data$subcohort)

    fit_cox <- survival::coxph.fit(xs, survival::Surv(time, status),
        strata = NULL, offset = rep(0, length(time)), init = NULL,
        control = survival::coxph.control(), weights = weight, method = "breslow",
        rownames = NULL, resid = FALSE)
    gamma <- unname(fit_cox$coefficients)
    gamma[!is.finite(gamma)] <- 0
    eta <- drop(xs %*% gamma)
    shift <- max(eta)
    sorted <- order(time, decreasing = TRUE)
    ends <- findInterval(-data$events, -time[sorted])
    risk <- cumsum(weight[sorted] * exp(eta[sorted] - shift))[ends]
    count <- tabulate(data$risk_end[data$status], length(data$events))
    jumps <- exp(log(count) - log(risk) - shift)
    if (any(!is.finite(jumps) | jumps <= 0))
        stop("The initial weighted Breslow jumps are not finite and positive.", call. = FALSE)

    if (data$family == "gaussian") {
        fit_lm <- stats::lm.wfit(xr, y, weight)
        beta <- unname(fit_lm$coefficients)
        beta[!is.finite(beta)] <- 0
        variance <- sum(weight * fit_lm$residuals^2) / sum(weight)
        variance <- max(variance, .Machine$double.eps * max(1, sum(y^2) / length(y)))
        return(list(gamma = gamma, beta = beta, variance = variance, jumps = jumps))
    }

    # The quasi family gives the same starting score without a warning for
    # fractional inverse-probability weights.
    family <- if (data$family == "binomial") stats::quasibinomial() else stats::poisson()
    beta <- c(family$linkfun(mean(data$y)), numeric(ncol(predictors)))
    fit_glm <- tryCatch(stats::glm.fit(xr, y, weights = weight, start = beta, family = family),
                        warning = function(w) NULL, error = function(e) NULL)
    if (!is.null(fit_glm) && fit_glm$converged && !fit_glm$boundary) {
        beta <- unname(fit_glm$coefficients)
        beta[!is.finite(beta)] <- 0
    }
    list(gamma = gamma, beta = beta, jumps = jumps)
}

kernel_weights <- function(w, donors, missing, kernel, bandwidth) {
    dim_w <- ncol(w)
    n_donors <- length(donors)
    log_weights <- matrix(0, n_donors, length(missing))
    if (!length(missing) || !dim_w)
        return(list(log_weights = log_weights - log(n_donors), bandwidth = NULL))
    if (kernel == "discrete") {
        if (!is.null(bandwidth))
            stop("bandwidth is only used with the Gaussian kernel.", call. = FALSE)
        donor_w <- w[donors, , drop = FALSE]
        for (i in seq_along(missing)) {
            same <- rowSums(sweep(donor_w, 2L, w[missing[i], ], "-") != 0) == 0L
            if (!any(same))
                stop("No subcohort donor matches w for subject ", missing[i], ".", call. = FALSE)
            log_weights[, i] <- ifelse(same, -log(sum(same)), -Inf)
        }
        return(list(log_weights = log_weights, bandwidth = NULL))
    }

    if (is.null(bandwidth)) {
        if (n_donors < 2L)
            stop("Supply a positive definite bandwidth for a one-subject subcohort.", call. = FALSE)
        bandwidth <- n_donors^(-2 / (4 + dim_w)) * stats::cov(w[donors, , drop = FALSE])
    } else if (is.numeric(bandwidth) && length(bandwidth) == 1L && dim_w == 1L) {
        bandwidth <- matrix(bandwidth, 1L, 1L)
    }
    if (!is.matrix(bandwidth) || !is.numeric(bandwidth) ||
        !all(dim(bandwidth) == dim_w) || any(!is.finite(bandwidth)) || !isSymmetric(bandwidth))
        stop("bandwidth must be a finite symmetric matrix with one row and column per w.",
             call. = FALSE)
    root <- tryCatch(chol(bandwidth), error = function(e)
        stop("The Gaussian bandwidth is singular or indefinite. Supply a positive definite matrix.",
             call. = FALSE))
    centered <- sweep(w, 2L, w[donors[1L], ], "-")
    whitened <- t(backsolve(root, t(centered), transpose = TRUE))
    donor_w <- whitened[donors, , drop = FALSE]
    for (i in seq_along(missing)) {
        values <- -0.5 * rowSums(sweep(donor_w, 2L, whitened[missing[i], ], "-")^2)
        largest <- max(values)
        if (!is.finite(largest))
            stop("Kernel distances overflowed. Check w and bandwidth.", call. = FALSE)
        shifted <- values - largest
        log_weights[, i] <- shifted - log(sum(exp(shifted)))
    }
    list(log_weights = log_weights, bandwidth = bandwidth)
}

fit_likelihood <- function(data, support, index, initial, control, information, hessian,
                           pan_jumps = numeric(), pan_weights = matrix(numeric(), 0L, 0L)) {
    if (!is.list(control)) stop("control must be a list for optim().", call. = FALSE)
    if (!is.logical(information) || length(information) != 1L || is.na(information))
        stop("information must be TRUE or FALSE.", call. = FALSE)
    drm <- !length(pan_jumps)
    nt <- length(data$events)
    nm <- nrow(support)
    nx <- ncol(support)
    nw <- ncol(data$w)
    p <- 1L + nx + ncol(data$cheap)
    g_at <- seq_len(p)
    jumps_at <- if (drm) p + seq_len(nt) else integer()
    b_at <- p + length(jumps_at) + seq_len(p)
    gaussian <- data$family == "gaussian"
    response_end <- b_at[length(b_at)] + as.integer(gaussian)
    masses_at <- if (drm) response_end + seq_len(nm - 1L) else integer()
    tilt_at <- if (drm) response_end + length(masses_at) + seq_len(nx * nw) else integer()

    theta <- c(initial$gamma, if (drm) log(initial$jumps), initial$beta,
               if (gaussian) log(initial$variance), numeric(length(masses_at) + length(tilt_at)))
    covariates <- make.unique(c(colnames(data$x), colnames(data$cheap)))
    gamma_names <- make.unique(c("y", covariates))
    beta_names <- make.unique(c("(Intercept)", covariates))
    names(theta) <- c(paste0("gamma:", gamma_names),
                      if (drm) paste0("log_jump:", seq_len(nt)),
                      paste0("beta:", beta_names), if (gaussian) "log_sigma2",
                      if (length(masses_at)) paste0("log_mass:", seq_along(masses_at)),
                      if (length(tilt_at)) paste0("tilt:", seq_along(tilt_at)))

    pointer <- likelihood_create(data$y, as.integer(data$status), as.integer(index),
                                 data$risk_end, data$cheap, support, nw, nt, pan_weights, pan_jumps,
                                 data$family)
    last <- NULL
    evaluated <- NULL
    evaluate <- function(par) {
        if (!identical(last, par)) {
            evaluated <<- likelihood_evaluate(pointer, par)
            last <<- par + 0
        }
        evaluated
    }
    value <- function(par) evaluate(par)$value
    gradient <- function(par) evaluate(par)$gradient
    if (!is.finite(value(theta)))
        stop("The initial log-likelihood is not finite.", call. = FALSE)

    control <- utils::modifyList(list(maxit = 1500L, reltol = 1e-11), control)
    fit <- stats::optim(theta, value, gradient, method = "BFGS", control = control)
    if (fit$convergence != 0L)
        warning("Optimization did not converge (optim code ", fit$convergence, ").", call. = FALSE)
    theta <- fit$par
    jumps <- if (drm) exp(theta[jumps_at]) else pan_jumps
    covariance <- conditional_covariance <- kernel_donor_adjustment <- NULL
    if (information && fit$convergence == 0L) {
        observed_information <- if (hessian == "analytic") likelihood_information(pointer, theta)
                                else stats::optimHess(theta, value, gradient)
        covariance <- tryCatch(chol2inv(chol(observed_information)), error = function(e) NULL)
        if (is.null(covariance)) {
            warning("Observed information is not positive definite. Covariance omitted.",
                    call. = FALSE)
        } else {
            dimnames(covariance) <- list(names(theta), names(theta))
            if (!drm) {
                conditional_covariance <- covariance
                kernel_donor_adjustment <- matrix(0, nrow(covariance), ncol(covariance),
                                                  dimnames = dimnames(covariance))
                n_donors <- sum(data$subcohort)
                if (n_donors > 1L && any(!data$validated)) {
                    scores <- pan_donor_scores(pointer, theta, n_donors)
                    # H is the information for the sum of log likelihoods.
                    # Legacy correction: n0 * H^-1 Cov(Q) H^-1, with sample Cov.
                    kernel_donor_adjustment <- n_donors * stats::cov(scores %*% covariance)
                    covariance <- covariance + kernel_donor_adjustment
                }
            }
        }
    }

    result <- list(
        method = if (drm) "Density-ratio NPMLE" else "Pan estimated likelihood",
        gamma = setNames(unname(theta[g_at]), gamma_names),
        beta = setNames(unname(theta[b_at]), beta_names),
        log_sigma2 = if (gaussian) unname(theta[response_end]),
        sigma2 = if (gaussian) exp(unname(theta[response_end])),
        baseline = data.frame(time = data$events, jump = unname(jumps),
                              cumulative = cumsum(unname(jumps))),
        loglik = -fit$value, parameters = theta, convergence = fit$convergence,
        counts = fit$counts, max_score = max(abs(gradient(theta))),
        n = data$n, n_validated = sum(data$validated),
        covariance = covariance,
        family = data$family,
        hessian_method = if (information) hessian,
        information_type = if (!information) NULL else
            if (drm) "joint observed information" else "Pan information with kernel-donor adjustment"
    )
    if (!drm && !is.null(conditional_covariance)) {
        result$conditional_covariance <- conditional_covariance
        result$kernel_donor_adjustment <- kernel_donor_adjustment
    }
    if (drm) {
        log_mass <- c(theta[masses_at], 0)
        mass <- exp(log_mass - max(log_mass))
        result$mass <- unname(mass / sum(mass))
        result$tilt <- matrix(theta[tilt_at], nrow = nw, ncol = nx,
                              dimnames = list(colnames(data$w), colnames(support)))
    }
    structure(result, class = "casecohort_sr")
}

coef.casecohort_sr <- function(object, ...) {
    c(setNames(object$gamma, paste0("gamma:", names(object$gamma))),
      setNames(object$beta, paste0("beta:", names(object$beta))),
      log_sigma2 = object$log_sigma2)
}

vcov.casecohort_sr <- function(object, ...) {
    if (is.null(object$covariance))
        stop("No fitted covariance is available. Refit with information = TRUE.", call. = FALSE)
    parameters <- names(coef(object))
    object$covariance[parameters, parameters, drop = FALSE]
}

print.casecohort_sr <- function(x, ...) {
    cat(x$method, "\n")
    cat(x$n, "subjects;", x$n_validated, "validated\n")
    cat("Log likelihood:", format(x$loglik), "\n")
    cat("Optimizer code:", x$convergence, "\n\n")
    print(coef(x), ...)
    invisible(x)
}
