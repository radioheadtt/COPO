.selection_kpp <- function(X, k) {
    n <- nrow(X)
    centers <- matrix(0, k, ncol(X))
    centers[1, ] <- X[sample.int(n, 1), ]
    nearest <- rowSums(sweep(X, 2, centers[1, ])^2)
    if (k > 1L) 
        for (j in 2:k) {
            if (sum(nearest) <= 0) 
                stop("Insufficient distinct points for K-means++ initialization.")
            centers[j, ] <- X[sample.int(n, 1, prob = nearest), ]
            nearest <- pmin(nearest, rowSums(sweep(X, 2, centers[j, ])^2))
        }
    list(centers = centers, cost = mean(nearest))
}
run_selection_study <- function(data, setting, seed, control = list()) {
    X <- if (is.list(data) && !is.null(data$X)) 
        data$X
    else data
    n <- if (is.list(X)) 
        nrow(X$matrix)
    else nrow(X)
    Kmax <- as.integer(setting$k_max %or% 8L)
    nstart <- as.integer(control$nstart %or% 30L)
    iter_max <- as.integer(control$iter_max %or% 300L)
    coefficients <- .gvec(setting$penalty_coefficients %or% c(0.25, 0.2, 0.3))
    start <- proc.time()[[3L]]
    tryCatch({
        embedding <- copo_embedding(X, as.integer(setting$embedding_rank), type = "dd", seed = as.integer(seed))
        if (any(!is.finite(embedding$values)) || any(embedding$values <= 0)) 
            stop("Nonpositive selection embedding eigenvalue.")
        coordinates <- sqrt(n) * embedding$U
        costs <- .gseed(seed, do.call(rbind, lapply(seq_len(Kmax), function(k) {
            if (k == 1L) 
                return(data.frame(k = k, cost = mean(rowSums(sweep(coordinates, 2, colMeans(coordinates))^2)), 
                  converged_starts = 1L, failed_starts = 0L, warning_count = 0L, max_iterations = 1L, 
                  initialization_retained = 0L))
            set.seed(as.integer((as.double(seed) + 10 * k)%%2147483646 + 1))
            value <- numeric(nstart)
            converged <- failed <- retained <- logical(nstart)
            iterations <- integer(nstart)
            warnings <- 0L
            for (j in seq_len(nstart)) {
                initial <- .selection_kpp(coordinates, k)
                value[j] <- initial$cost
                fit <- tryCatch(withCallingHandlers(stats::kmeans(coordinates, centers = initial$centers, 
                  nstart = 1L, iter.max = iter_max, algorithm = "Lloyd"), warning = function(w) {
                  warnings <<- warnings + 1L
                  invokeRestart("muffleWarning")
                }), error = function(e) NULL)
                if (is.null(fit) || !is.finite(fit$tot.withinss)) {
                  failed[j] <- TRUE
                  retained[j] <- TRUE
                }
                else {
                  value[j] <- min(initial$cost, fit$tot.withinss/n)
                  iterations[j] <- fit$iter
                  converged[j] <- (is.null(fit$ifault) || fit$ifault == 0L) && fit$iter <= iter_max
                  retained[j] <- initial$cost < fit$tot.withinss/n
                }
            }
            data.frame(k = k, cost = min(value), converged_starts = sum(converged), failed_starts = sum(failed), 
                warning_count = warnings, max_iterations = max(iterations), initialization_retained = sum(retained))
        })))
        selections <- do.call(rbind, lapply(coefficients, function(coefficient) {
            penalty <- coefficient * (log(n)/log(setting$n_reference %or% 300))^(setting$penalty_exponent %or% 
                -0.5)
            criterion <- costs$cost + penalty * costs$k
            selected <- which.min(criterion)
            data.frame(coefficient = coefficient, penalty = penalty, selected_k = costs$k[selected], 
                criterion_margin = sort(criterion)[2] - min(criterion), status = "ok", reason = "")
        }))
        list(status = "ok", reason = "", candidate_costs = costs, selections = selections, diagnostics = list(embedding_rank = ncol(embedding$U), 
            eigenvalues = embedding$values, coordinates_scale = "sqrt(n)*U", truth_used_for_fitting = FALSE, 
            elapsed_seconds = proc.time()[[3L]] - start))
    }, error = function(e) list(status = "failed", reason = conditionMessage(e), candidate_costs = NULL, 
        selections = data.frame(coefficient = coefficients, penalty = coefficients * (log(n)/log(setting$n_reference %or% 
            300))^(setting$penalty_exponent %or% -0.5), selected_k = NA_integer_, criterion_margin = NA_real_, 
            status = "failed", reason = conditionMessage(e)), diagnostics = list(elapsed_seconds = proc.time()[[3L]] - 
            start)))
}
