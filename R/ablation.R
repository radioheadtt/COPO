r3_config <- function(x=list()) utils::modifyList(list(max_iterations=200L,pinv_tolerance=sqrt(.Machine$double.eps)),x)
r3_partition_key <- function(z) paste(match(z, unique(z)), collapse = ";")
r3_one_hot <- function(z) {
    r <- matrix(0, length(z), 2L)
    r[cbind(seq_along(z), z)] <- 1
    r
}
r3_estimate <- function(x, responsibilities, equal_priors = FALSE, ridge = 0, pinv = FALSE, config = list()) {
    config <- r3_config(config)
    n <- nrow(x)
    r <- ncol(x)
    if (is.null(dim(responsibilities))) 
        responsibilities <- r3_one_hot(responsibilities)
    if (!identical(dim(responsibilities), c(n, 2L)) || any(!is.finite(responsibilities)) || any(responsibilities < 
        0)) 
        stop("Invalid responsibilities")
    weights <- colSums(responsibilities)
    if (any(weights <= 1e-10) || any(colSums(responsibilities > 1e-12) < 2L)) 
        stop("Empty or singleton component")
    means <- crossprod(responsibilities, x)/weights
    covariances <- precisions <- vector("list", 2L)
    determinants <- numeric(2L)
    ranks <- conditions <- minimum <- maximum <- numeric(2L)
    scale <- mean(apply(x, 2L, stats::var))
    if (!is.finite(scale) || scale <= 0) 
        stop("Zero projected variance")
    for (k in 1:2) {
        residual <- sweep(x, 2L, means[k, ], "-")
        covariance <- crossprod(residual * sqrt(responsibilities[, k]))/weights[k] + diag(ridge * scale, 
            r)
        eig <- eigen(covariance, symmetric = TRUE)
        values <- eig$values
        largest <- max(values)
        if (any(!is.finite(values)) || largest < 0) 
            stop("Nonfinite covariance spectrum")
        positive <- values > config$pinv_tolerance * largest & values > 0
        ranks[k] <- sum(positive)
        minimum[k] <- min(values)
        maximum[k] <- largest
        conditions[k] <- if (all(positive)) 
            largest/min(values)
        else Inf
        if (pinv) {
            inverse <- if (any(positive)) 
                tcrossprod(sweep(eig$vectors[, positive, drop = FALSE], 2L, sqrt(values[positive]), "/"))
            else matrix(0, r, r)
        }
        else {
            if (min(values) <= r * .Machine$double.eps * max(9.99999999999999e-301, largest)) 
                stop("Full covariance is numerically singular")
            inverse <- chol2inv(chol(covariance))
        }
        covariances[[k]] <- covariance
        precisions[[k]] <- inverse
        determinants[k] <- if (min(values) > r * .Machine$double.eps * max(9.99999999999999e-301, largest)) 
            sum(log(values))
        else NA_real_
    }
    list(means = means, covariances = covariances, precisions = precisions, logdet = determinants, proportions = if (equal_priors) c(0.5, 
        0.5) else weights/n, min_size = min(weights), numerical_rank = min(ranks), cov_condition = max(conditions), 
        cov_min = min(minimum), cov_max = max(maximum), ridge = ridge)
}
r3_costs <- function(x, parameters, determinant = FALSE, prior = FALSE) {
    result <- matrix(0, nrow(x), 2L)
    for (k in 1:2) {
        difference <- sweep(x, 2L, parameters$means[k, ], "-")
        result[, k] <- rowSums((difference %*% parameters$precisions[[k]]) * difference)
        if (determinant) 
            result[, k] <- result[, k] + parameters$logdet[k]
        if (prior) 
            result[, k] <- result[, k] - 2 * log(parameters$proportions[k])
    }
    if (any(!is.finite(result))) 
        stop("Nonfinite assignment cost")
    result
}
r3_likelihood <- function(x, parameters, z) {
    if (any(!is.finite(parameters$logdet))) 
        return(c(loglik = NA_real_, classification_loglik = NA_real_))
    log_components <- -0.5 * (r3_costs(x, parameters, determinant = TRUE, prior = TRUE) + ncol(x) * log(2 * 
        pi))
    offset <- apply(log_components, 1L, max)
    observed <- sum(offset + log(rowSums(exp(log_components - offset))))
    classified <- sum(log_components[cbind(seq_len(nrow(x)), z)])
    c(loglik = observed, classification_loglik = classified)
}
r3_state <- function(x, z, iteration, changed, event, config, parameters = NULL) {
    sizes <- tabulate(z, nbins = 2L)
    parameters <- if (!is.null(parameters)) 
        parameters
    else tryCatch(r3_estimate(x, z, pinv = TRUE, config = config), error = function(e) NULL)
    ll <- if (is.null(parameters)) 
        c(loglik = NA_real_, classification_loglik = NA_real_)
    else r3_likelihood(x, parameters, z)
    data.frame(iteration = as.integer(iteration), changed_fraction = changed, min_size = min(sizes), 
        cov_condition = if (is.null(parameters)) 
            Inf
        else parameters$cov_condition, cov_min = if (is.null(parameters)) 
            NA_real_
        else parameters$cov_min, cov_max = if (is.null(parameters)) 
            NA_real_
        else parameters$cov_max, numerical_rank = if (is.null(parameters)) 
            0L
        else as.integer(parameters$numerical_rank), loglik = unname(ll["loglik"]), classification_loglik = unname(ll["classification_loglik"]), 
        event = event, stringsAsFactors = FALSE)
}
r3_hard_fit <- function(x, initial, rule, config = list(), fixed_updates = NULL) {
    config <- r3_config(config)
    z <- as.integer(initial)
    if (length(z) != nrow(x) || anyNA(z) || any(!z %in% 1:2)) 
        stop("Invalid initialization")
    if (!rule %in% c("copo", "hard_qda", "hard_em")) 
        stop("Unknown hard rule")
    fixed <- !is.null(fixed_updates)
    cap <- if (fixed) 
        fixed_updates
    else config$max_iterations
    state <- function(labels, iteration, changed, event) {
        params <- tryCatch(r3_estimate(x, labels, equal_priors = rule == "hard_qda", pinv = rule == "copo", 
            config = config), error = function(e) NULL)
        r3_state(x, labels, iteration, changed, event, config, params)
    }
    history <- list(z)
    states <- list(state(z, 0L, NA_real_, "initial"))
    seen <- r3_partition_key(z)
    status <- "nonconverged"
    reason <- "Iteration cap"
    stable <- FALSE
    for (iteration in seq_len(cap)) {
        step <- tryCatch({
            parameters <- r3_estimate(x, z, equal_priors = rule != "hard_em", pinv = rule == "copo", 
                config = config)
            costs <- r3_costs(x, parameters, determinant = rule != "copo", prior = rule == "hard_em")
            list(z = as.integer(max.col(-costs, ties.method = "first")))
        }, error = identity)
        if (inherits(step, "error")) {
            status <- "failed"
            reason <- conditionMessage(step)
            states[[length(states)]]$event <- "failed"
            break
        }
        next_z <- step$z
        changed <- mean(next_z != z)
        stable <- identical(next_z, z)
        key <- r3_partition_key(next_z)
        event <- if (stable) 
            "stable"
        else if (key %in% seen) 
            "cycle"
        else "update"
        history[[length(history) + 1L]] <- next_z
        states[[length(states) + 1L]] <- state(next_z, iteration, changed, event)
        z <- next_z
        if (!fixed && stable) {
            status <- "ok"
            reason <- "Unchanged labels"
            break
        }
        if (!fixed && key %in% seen) {
            status <- "nonconverged"
            reason <- "Repeated partition (cycle)"
            break
        }
        seen <- c(seen, key)
        if (fixed && iteration == cap) {
            status <- "ok"
            reason <- "Prescribed update budget completed"
        }
    }
    completed <- length(history) - 1L
    if (!fixed && identical(reason, "Iteration cap")) 
        states[[length(states)]]$event <- "cap"
    if (fixed && status == "ok") {
        diagnostic <- tryCatch({
            p <- r3_estimate(x, z, equal_priors = TRUE, pinv = TRUE, config = config)
            identical(as.integer(max.col(-r3_costs(x, p), ties.method = "first")), z)
        }, error = identity)
        stable <- if (inherits(diagnostic, "error")) 
            NA
        else diagnostic
        if (inherits(diagnostic, "error")) 
            reason <- paste(reason, "next-update diagnostic failed:", conditionMessage(diagnostic))
    }
    list(cluster = if (status == "failed") NULL else z, last_cluster = z, status = status, iterations = completed, 
        partition_stable = stable, reason = reason, history = history, states = do.call(rbind, states))
}
