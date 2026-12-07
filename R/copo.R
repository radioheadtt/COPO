COPO_ALGORITHM_ID <- "copo-logdet-equal-priors-v1"
copo_or <- function(x, fallback) if (is.null(x)) fallback else x
copo_integer <- function(x, name, lower = 0L) {
    if (length(x) != 1L || !is.finite(x) || x != floor(x) || x < lower) 
        stop(name, " must be an integer >= ", lower)
    as.integer(x)
}
copo_with_seed <- function(seed, operation) {
    seed <- copo_integer(seed, "seed")
    old_kind <- RNGkind()
    had <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
    if (had) 
        old <- get(".Random.seed", .GlobalEnv)
    on.exit({
        do.call(RNGkind, as.list(old_kind))
        if (had) assign(".Random.seed", old, .GlobalEnv) else if (exists(".Random.seed", .GlobalEnv, 
            inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)
    operation()
}
copo_partition_key <- function(z) paste(match(z, unique(z)), collapse = ",")
copo_parameters <- function(U, z, K, inverse = "chol", pinv_tol = sqrt(.Machine$double.eps)) {
    r <- ncol(U)
    sizes <- tabulate(z, nbins = K)
    means <- matrix(NA_real_, K, r)
    covariance <- precision <- vector("list", K)
    logdet <- condition <- minimum <- numeric(K)
    numerical_rank <- integer(K)
    for (k in seq_len(K)) {
        if (sizes[k] <= r) 
            stop("Component ", k, " has ", sizes[k], " members; full covariance needs more than ", r)
        rows <- U[z == k, , drop = FALSE]
        means[k, ] <- colMeans(rows)
        residual <- sweep(rows, 2L, means[k, ], "-")
        covariance[[k]] <- crossprod(residual)/sizes[k]
        eig <- eigen(covariance[[k]], symmetric = TRUE)
        largest <- max(eig$values)
        smallest <- min(eig$values)
        if (any(!is.finite(eig$values)) || largest <= 0 || smallest <= r * .Machine$double.eps * largest) 
            stop("Component ", k, " covariance is numerically singular; no ridge or pseudodeterminant")
        factor <- chol(covariance[[k]])
        logdet[k] <- 2 * sum(log(diag(factor)))
        keep <- eig$values > pinv_tol * largest
        numerical_rank[k] <- sum(keep)
        minimum[k] <- smallest
        condition[k] <- largest/smallest
        precision[[k]] <- if (inverse == "chol") 
            chol2inv(factor)
        else {
            if (!any(keep)) 
                stop("Pseudoinverse retained no directions")
            tcrossprod(sweep(eig$vectors[, keep, drop = FALSE], 2L, sqrt(eig$values[keep]), "/"))
        }
    }
    list(means = means, covariances = covariance, precisions = precision, logdet = logdet, sizes = sizes, 
        proportions = rep(1/K, K), cov_condition = max(condition), min_eigenvalue = min(minimum), numerical_rank = numerical_rank)
}
copo_costs <- function(U, parameters) {
    costs <- matrix(NA_real_, nrow(U), nrow(parameters$means))
    for (k in seq_len(ncol(costs))) {
        residual <- sweep(U, 2L, parameters$means[k, ], "-")
        costs[, k] <- rowSums((residual %*% parameters$precisions[[k]]) * residual) + parameters$logdet[k]
    }
    if (any(!is.finite(costs))) 
        stop("Nonfinite determinant-adjusted assignment cost")
    costs
}
copo_fit <- function(U, initial, K, updates = max(1L, floor(log(nrow(U)))), stopping = c("fixed", "stable"), 
    max_updates = 200L, inverse = c("chol", "pinv"), pinv_tol = sqrt(.Machine$double.eps), keep_history = TRUE) {
    started <- proc.time()[["elapsed"]]
    stopping <- match.arg(stopping)
    requested_inverse <- inverse[1L]
    if (identical(inverse, "solve")) 
        inverse <- "chol"
    inverse <- match.arg(inverse)
    U <- as.matrix(U)
    K <- copo_integer(K, "K", 1L)
    if (!is.numeric(U) || nrow(U) < 2L || ncol(U) < 1L || any(!is.finite(U))) 
        stop("U must be a finite numeric matrix")
    z <- as.integer(initial)
    if (length(z) != nrow(U) || anyNA(z) || any(z != initial) || any(!z %in% seq_len(K))) 
        stop("Invalid initial labels")
    if (length(pinv_tol) != 1L || !is.finite(pinv_tol) || pinv_tol < 0 || pinv_tol >= 1) 
        stop("Invalid pinv_tol")
    updates <- copo_integer(updates, "updates")
    max_updates <- copo_integer(max_updates, "max_updates", 1L)
    cap <- if (stopping == "fixed") 
        updates
    else max_updates
    history <- list(z)
    states <- list()
    costs <- NULL
    completed <- 0L
    status <- "nonconverged"
    reason <- "Iteration cap"
    stable <- FALSE
    failed_update <- NA_integer_
    state <- function(labels, iteration, changed, event) {
        p <- tryCatch(copo_parameters(U, labels, K, inverse, pinv_tol), error = identity)
        list(iteration = as.integer(iteration), changed_fraction = changed, event = event, sizes = tabulate(labels, 
            nbins = K), parameters = if (inherits(p, "error")) NULL else p, diagnostic = if (inherits(p, 
            "error")) conditionMessage(p) else "")
    }
    states[[1L]] <- state(z, 0L, NA_real_, "initial")
    seen <- copo_partition_key(z)
    for (iteration in seq_len(cap)) {
        step <- tryCatch({
            p <- copo_parameters(U, z, K, inverse, pinv_tol)
            costs <- copo_costs(U, p)
            list(cluster = as.integer(max.col(-costs, ties.method = "first")), costs = costs)
        }, error = identity)
        if (inherits(step, "error")) {
            status <- "failed"
            reason <- conditionMessage(step)
            failed_update <- iteration
            states[[length(states)]]$event <- "failed"
            break
        }
        next_z <- step$cluster
        costs <- step$costs
        changed <- mean(next_z != z)
        stable <- identical(next_z, z)
        key <- copo_partition_key(next_z)
        event <- if (stable) 
            "stable"
        else if (key %in% seen) 
            "cycle"
        else "update"
        z <- next_z
        completed <- iteration
        history[[length(history) + 1L]] <- z
        states[[length(states) + 1L]] <- state(z, iteration, changed, event)
        if (stopping == "stable" && stable) {
            status <- "ok"
            reason <- "Unchanged labels"
            break
        }
        if (stopping == "stable" && key %in% seen) {
            reason <- "Repeated partition (cycle)"
            break
        }
        seen <- c(seen, key)
    }
    diagnostic <- NULL
    if (stopping == "fixed" && completed == cap && status != "failed") {
        status <- "ok"
        reason <- "Prescribed update budget completed"
        diagnostic <- tryCatch({
            p <- copo_parameters(U, z, K, inverse, pinv_tol)
            as.integer(max.col(-copo_costs(U, p), ties.method = "first"))
        }, error = identity)
        stable <- if (inherits(diagnostic, "error")) 
            NA
        else identical(z, diagnostic)
    }
    last_state <- states[[length(states)]]
    list(cluster = if (status == "failed") NULL else z, last_cluster = z, status = status, reason = reason, 
        iterations = as.integer(completed), failed_update = failed_update, partition_stable = stable, 
        converged = isTRUE(stable), completed = status == "ok", history = if (keep_history) history else NULL, 
        states = if (keep_history) states else list(last_state), parameters = last_state$parameters, 
        group_sizes = tabulate(z, nbins = K), cov_condition = if (is.null(last_state$parameters)) Inf else last_state$parameters$cov_condition, 
        next_update_diagnostic = if (inherits(diagnostic, "error")) conditionMessage(diagnostic) else "", 
        algorithm_id = COPO_ALGORITHM_ID, inverse = inverse, requested_inverse = requested_inverse, pinv_tol = pinv_tol, 
        stopping = stopping, equal_priors = TRUE, ridge = 0, determinant = "full natural log", seconds = proc.time()[["elapsed"]] - 
            started)
}
