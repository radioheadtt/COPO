benchmark_missing <- function(message, status = "unavailable") {
    stop(structure(list(message = message, call = NULL, status = status), class = c("benchmark_unavailable", 
        "error", "condition")))
}
benchmark_require <- function(package) {
    if (!requireNamespace(package, quietly = TRUE)) 
        benchmark_missing(paste("Install required external package", package))
}
benchmark_result <- function(z, status = "ok", reason = "Completed", iterations = NA_integer_, ...) {
    list(cluster = if (is.null(z)) NULL else as.integer(z), last_cluster = if (is.null(z)) NULL else as.integer(z), 
        status = status, reason = reason, iterations = as.integer(iterations), history = if (is.null(z)) list() else list(as.integer(z)), 
        ...)
}
benchmark_kmeans <- function(x, K, seed, control) {
    fit <- copo_with_seed(seed, function() stats::kmeans(x, centers = K, nstart = copo_or(control$nstart, 
        copo_or(control$kmeans_starts, 20L)), iter.max = copo_or(control$kmeans_iterations, copo_or(control$iter_max, 
        copo_or(control$kmeans_max_iterations, 100L))), algorithm = "Hartigan-Wong"))
    ok <- is.null(fit$ifault) || fit$ifault == 0L
    benchmark_result(fit$cluster, if (ok) 
        "ok"
    else "nonconverged", if (ok) 
        "Hartigan-Wong K-means completed"
    else paste("K-means ifault", fit$ifault), fit$iter, objective = fit$tot.withinss, centers = fit$centers)
}
benchmark_raw_control <- function(control) {
    if (!is.null(control$raw_kmeans_nstart)) 
        control$nstart <- control$raw_kmeans_nstart
    if (!is.null(control$raw_kmeans_iter_max)) 
        control$kmeans_iterations <- control$raw_kmeans_iter_max
    control
}
benchmark_full_em <- function(x, initial, K, control) {
    benchmark_require("mclust")
    if (length(unique(initial)) != K) 
        stop("EM initialization has missing components")
    z <- matrix(0, nrow(x), K)
    z[cbind(seq_len(nrow(x)), initial)] <- 1
    fit <- mclust::meVVV(x, z = z, control = mclust::emControl(itmax = copo_or(control$em_max_iterations, 
        1000L), tol = copo_or(control$em_tolerance, 1e-06)))
    if (is.null(fit$z) || any(!is.finite(fit$z)) || !is.finite(fit$loglik)) 
        stop("Full-covariance EM returned no finite result")
    code <- attr(fit, "returnCode")
    ok <- length(code) == 1L && code == 0
    info <- attr(fit, "info")
    iter <- if (!is.null(info) && "iterations" %in% names(info)) 
        info[["iterations"]]
    else NA_integer_
    benchmark_result(max.col(fit$z, ties.method = "first"), if (ok) 
        "ok"
    else "nonconverged", paste("mclust VVV; estimated component proportions; returnCode", paste(code, 
        collapse = "/")), iter, posterior = fit$z, loglik = fit$loglik, parameters = fit$parameters, 
        package_version = as.character(utils::packageVersion("mclust")))
}
benchmark_ridge_em <- function(x, initial, K, control) {
    n <- nrow(x)
    r <- ncol(x)
    ridge <- copo_or(control$ridge, copo_or(control$ridge_multiplier, 0.01))
    if (length(ridge) != 1L || !is.finite(ridge) || ridge < 0) 
        stop("Invalid ridge multiplier")
    scale <- mean(apply(x, 2L, stats::var))
    penalty <- ridge * scale
    if (!is.finite(scale) || scale <= 0) 
        stop("Projected data have no variance")
    responsibility <- matrix(0, n, K)
    responsibility[cbind(seq_len(n), initial)] <- 1
    history <- list(as.integer(initial))
    loglik <- numeric()
    status <- "nonconverged"
    cap <- copo_integer(copo_or(control$em_max_iterations, 1000L), "em_max_iterations", 1L)
    tolerance <- copo_or(control$em_tolerance, 1e-06)
    parameters <- NULL
    for (iteration in seq_len(cap)) {
        weights <- colSums(responsibility)
        if (any(weights <= 1e-10)) 
            stop("Regularized EM has an empty component")
        means <- crossprod(responsibility, x)/weights
        covariances <- vector("list", K)
        density <- matrix(NA_real_, n, K)
        for (k in seq_len(K)) {
            residual <- sweep(x, 2L, means[k, ], "-")
            covariances[[k]] <- crossprod(residual * sqrt(responsibility[, k]))/weights[k] + diag(penalty, 
                r)
            factor <- chol(covariances[[k]])
            whitened <- backsolve(factor, t(residual), transpose = TRUE)
            density[, k] <- log(weights[k]/n) - 0.5 * (r * log(2 * pi) + 2 * sum(log(diag(factor))) + 
                colSums(whitened^2))
        }
        offset <- apply(density, 1L, max)
        normalizer <- offset + log(rowSums(exp(density - offset)))
        if (any(!is.finite(normalizer))) 
            stop("Nonfinite regularized EM likelihood")
        responsibility <- exp(density - normalizer)
        loglik[iteration] <- sum(normalizer)
        labels <- as.integer(max.col(responsibility, ties.method = "first"))
        history[[iteration + 1L]] <- labels
        parameters <- list(means = means, covariances = covariances, proportions = weights/n)
        if (iteration > 1L && abs(loglik[iteration] - loglik[iteration - 1L]) <= tolerance * (1 + abs(loglik[iteration - 
            1L]))) {
            status <- "ok"
            break
        }
    }
    result <- benchmark_result(labels, status, if (status == "ok") 
        "Regularized projected EM likelihood tolerance"
    else "Regularized EM iteration cap", iteration, posterior = responsibility, parameters = parameters, 
        loglik = tail(loglik, 1L), loglik_trace = loglik, ridge_multiplier = ridge, ridge_absolute = penalty)
    result$history <- history
    result
}
benchmark_hddc <- function(x, K, seed, control) {
    benchmark_require("HDclassif")
    initial <- benchmark_kmeans(x, K, seed, benchmark_raw_control(control))
    if (initial$status != "ok") 
        stop("Raw K-means initialization failed for HDDC")
    cap <- min(copo_or(control$hddc_dimension_cap, 100L), ncol(x) - 1L, nrow(x) - 1L)
    fit <- copo_with_seed(seed, function() HDclassif::hddc(x, K = K, model = "AkjBkQkDk", d_select = "BIC", 
        d_max = cap, init = "vector", init.vector = initial$cluster, scaling = FALSE, itermax = copo_or(control$hddc_max_iterations, 
            1000L), eps = copo_or(control$hddc_tolerance, 0.001), noise.ctrl = copo_or(control$hddc_noise_ctrl, 
            1e-08), nb.rep = 1L, mc.cores = 1L, show = FALSE, keepAllRes = FALSE))
    if (is.null(fit$class) || length(fit$loglik) != 1L || !is.finite(fit$loglik)) 
        stop("HDDC returned no finite fit")
    ok <- isTRUE(fit$converged)
    benchmark_result(fit$class, if (ok) 
        "ok"
    else "nonconverged", "HDclassif public API; AkjBkQkDk; BIC dimensions; raw K-means initialization", 
        copo_or(fit$iterations, NA_integer_), intrinsic_dimensions = fit$d, dimension_cap = cap, loglik = fit$loglik, 
        package_version = as.character(utils::packageVersion("HDclassif")))
}
benchmark_rp <- function(X, K, seed, control, ensemble = FALSE) {
    p <- cp_ncol(X)
    n <- cp_nrow(X)
    q <- copo_integer(copo_or(control$projection_dimension, copo_or(control$rp_dimension, 7L)), "projection_dimension", 
        1L)
    if (q > p) 
        benchmark_missing("Requested random-projection dimension exceeds original dimension", "not_applicable")
    B <- if (ensemble) 
        copo_integer(copo_or(control$ensemble_size, copo_or(control$rp_ensemble_size, 30L)), "ensemble_size", 
            1L)
    else 1L
    fits <- projections <- vector("list", B)
    stream <- function(b, extra) as.integer((as.double(seed) + 1e+05 + 2 * b + extra)%%2147483646)
    for (b in seq_len(B)) {
        projections[[b]] <- copo_with_seed(stream(b, 0), function() {
            P <- matrix(stats::rnorm(p * q), p, q)
            sweep(P, 2L, sqrt(colSums(P^2)), "/")
        })
        fits[[b]] <- tryCatch({
            projected <- copo_project(X, projections[[b]])
            initial <- benchmark_kmeans(projected, K, stream(b, 1), control)
            if (initial$status != "ok") 
                stop("Projected K-means initialization did not converge")
            benchmark_full_em(projected, initial$cluster, K, control)
        }, error = function(e) benchmark_result(NULL, if (inherits(e, "benchmark_unavailable")) 
            e$status
        else "failed", conditionMessage(e)))
    }
    if (!ensemble) {
        fits[[1L]]$projection <- projections[[1L]]
        return(fits[[1L]])
    }
    good <- vapply(fits, function(f) identical(f$status, "ok"), logical(1))
    if (!all(good)) 
        return(benchmark_result(NULL, if (any(vapply(fits, function(f) f$status == "unavailable", logical(1)))) "unavailable" else "failed", 
            paste(sum(!good), "of", B, "RP+EM fits were unsuccessful; consensus is not formed"), base_fits = fits, 
            projection_dimension = q, ensemble_size = B))
    if (8 * as.double(n)^2 > copo_or(control$max_affinity_bytes, Inf)) 
        benchmark_missing("RP ensemble affinity exceeds max_affinity_bytes", "not_applicable")
    affinity <- matrix(0, n, n)
    for (f in fits) affinity <- affinity + tcrossprod(f$posterior)/B
    affinity <- pmin(pmax(affinity, 0), 1)
    off <- affinity
    diag(off) <- -Inf
    trim <- copo_or(control$trim_fraction, copo_or(control$rp_trim_fraction, 0.1))
    if (length(trim) != 1L || !is.finite(trim) || trim < 0 || trim >= 1) 
        stop("Invalid trim_fraction")
    count <- floor(n * trim)
    if (n - count < K) 
        stop("Trimming leaves fewer than K observations")
    removed <- if (count) 
        order(apply(off, 1L, max), seq_len(n))[seq_len(count)]
    else integer()
    retained <- setdiff(seq_len(n), removed)
    distance <- 1 - affinity[retained, retained, drop = FALSE]
    diag(distance) <- 0
    tree <- stats::hclust(stats::as.dist(distance), method = "complete")
    labels <- integer(n)
    labels[retained] <- stats::cutree(tree, k = K)
    if (length(removed)) {
        attach <- vapply(seq_len(K), function(k) rowMeans(affinity[removed, retained[labels[retained] == 
            k], drop = FALSE]), numeric(length(removed)))
        labels[removed] <- max.col(matrix(attach, nrow = length(removed), ncol = K), ties.method = "first")
    }
    benchmark_result(labels, reason = "Posterior co-association; complete linkage; 10%-default trim and simultaneous mean-affinity reattachment", 
        base_fits = fits, projection_dimension = q, ensemble_size = B, trim_fraction = trim, trimmed = removed, 
        affinity = affinity)
}
benchmark_hard_em <- function(U, initial, K, control) {
    z <- as.integer(initial)
    history <- list(z)
    states <- list()
    seen <- copo_partition_key(z)
    stopping <- copo_or(control$stopping, "stable")
    if (!stopping %in% c("fixed", "stable")) 
        stop("Unknown hard EM stopping rule")
    cap <- copo_integer(if (stopping == "fixed") 
        copo_or(control$updates, max(1L, floor(log(nrow(U)))))
    else copo_or(control$max_updates, 200L), "hard EM update cap", 1L)
    completed <- 0L
    status <- "nonconverged"
    reason <- "Hard EM iteration cap"
    failed_update <- NA_integer_
    for (iteration in seq_len(cap)) {
        step <- tryCatch({
            p <- copo_parameters(U, z, K, "chol")
            p$proportions <- tabulate(z, nbins = K)/length(z)
            costs <- sweep(copo_costs(U, p), 2L, 2 * log(p$proportions), "-")
            list(cluster = as.integer(max.col(-costs, ties.method = "first")), parameters = p)
        }, error = identity)
        if (inherits(step, "error")) {
            status <- "failed"
            reason <- conditionMessage(step)
            failed_update <- iteration
            break
        }
        next_z <- step$cluster
        unchanged <- identical(next_z, z)
        key <- copo_partition_key(next_z)
        states[[iteration]] <- list(iteration = iteration, parameters = step$parameters, changed_fraction = mean(next_z != 
            z), event = if (unchanged) "stable" else if (key %in% seen) "cycle" else "update")
        z <- next_z
        completed <- iteration
        history[[iteration + 1L]] <- z
        if (stopping == "stable" && unchanged) {
            status <- "ok"
            reason <- "Hard EM unchanged labels"
            break
        }
        if (stopping == "stable" && key %in% seen) {
            reason <- "Hard EM repeated partition (cycle)"
            break
        }
        seen <- c(seen, key)
    }
    if (stopping == "fixed" && completed == cap && status != "failed") {
        status <- "ok"
        reason <- "Hard EM prescribed updates completed"
    }
    result <- benchmark_result(if (status == "failed") 
        NULL
    else z, status, reason, completed, states = states, failed_update = failed_update, estimated_priors = TRUE)
    result$last_cluster <- z
    result$history <- history
    result
}
benchmark_ambient_em <- function(X, K, seed, control) {
    n <- cp_nrow(X)
    p <- cp_ncol(X)
    if (p >= copo_or(control$ambient_p_fraction, 0.5) * n) 
        benchmark_missing("Ambient full-covariance EM excluded by the archived p < n/2 guard", "not_applicable")
    benchmark_require("mixtools")
    x <- copo_dense(X, copo_or(control$max_dense_bytes, Inf))
    arguments <- list(x = x, k = K, maxit = copo_or(control$em_max_iterations, 1000L), epsilon = copo_or(control$em_tolerance, 
        1e-08), verb = FALSE)
    initialization <- copo_or(control$ambient_initialization, "package_default")
    if (initialization == "kmeans") {
        km <- benchmark_kmeans(x, K, seed, benchmark_raw_control(control))
        if (km$status != "ok") 
            stop("Ambient EM K-means initialization failed")
        par <- copo_parameters(x, km$cluster, K)
        arguments$mu <- lapply(seq_len(K), function(k) par$means[k, ])
        arguments$sigma <- par$covariances
        arguments$lambda <- tabulate(km$cluster, K)/n
    }
    else if (initialization != "package_default") 
        stop("Unknown ambient EM initialization")
    fit <- copo_with_seed(seed, function() do.call(mixtools::mvnormalmixEM, arguments))
    if (is.null(fit$posterior) || any(!is.finite(fit$posterior))) 
        stop("Ambient EM returned no finite posterior")
    trace <- fit$all.loglik
    iterations <- max(0L, length(trace) - 1L)
    ok <- iterations < arguments$maxit && (length(trace) < 2L || abs(tail(trace, 1) - tail(trace, 2)[1L]) <= 
        arguments$epsilon)
    benchmark_result(max.col(fit$posterior, ties.method = "first"), if (ok) 
        "ok"
    else "nonconverged", paste("mixtools ambient full-covariance EM;", initialization), iterations, posterior = fit$posterior, 
        loglik = fit$loglik, package_version = as.character(utils::packageVersion("mixtools")))
}
fit_benchmark <- function(method, X, embedding = NULL, K, seed, control = list(), context = list()) {
    started <- proc.time()[["elapsed"]]
    warnings <- character()
    requested <- method
    aliases <- c(svd_spectral = "spectral", dd_em = "dd_gmm", regularized_gmm = "reg_projected_gmm", 
        hollowed_kmeans = "dd_spectral", normalized_kernel = "normalized_spectral")
    if (method %in% names(aliases)) 
        method <- aliases[[method]]
    answer <- tryCatch(withCallingHandlers({
        K <- copo_integer(K, "K", 1L)
        get_embedding <- function(type) {
            cached <- if (!is.null(embedding$error) || !is.null(embedding$U)) 
                embedding
            else embedding[[type]]
            if (!is.null(cached$error)) 
                stop("Cached embedding failed: ", cached$error)
            if (!is.null(context$kernel)) {
                kernel_type <- if (type == "dd") 
                  "kernel_dd"
                else "kernel_gram"
                if (!is.null(embedding$U) && identical(embedding$type, kernel_type)) 
                  return(embedding)
                if (!is.null(embedding[[type]]$U) && identical(embedding[[type]]$type, kernel_type)) 
                  return(embedding[[type]])
                rank <- copo_or(control$embedding_rank, copo_or(control$rank, K))
                return(copo_kernel_embedding(context$kernel, rank, if (type == "dd") "dd" else "gram"))
            }
            if (!is.null(embedding$U) && ((type == "dd" && embedding$type %in% c("dd", "kernel_dd")) || 
                (type == "svd" && embedding$type == "svd"))) 
                return(embedding)
            if (!is.null(embedding[[type]]) && !is.null(embedding[[type]]$U)) 
                return(embedding[[type]])
            rank <- copo_or(control$embedding_rank, copo_or(control$rank, K))
            copo_embedding(X, rank, type, seed)
        }
        get_initial <- function(e, override = FALSE) {
            forced <- context[["initial", exact = TRUE]]
            if (override && !is.null(forced)) 
                return(as.integer(forced))
            copo_initialize(e, K, copo_or(context$initialization_seed, seed), copo_or(control$nstart, 
                copo_or(control$kmeans_starts, 20L)), copo_or(control$kmeans_iterations, copo_or(control$iter_max, 
                copo_or(control$kmeans_max_iterations, 100L))))
        }
        if (method %in% c("copo", "copo_stable", "copo_svd", "hard_qda")) {
            e <- get_embedding(if (method == "copo_svd") 
                "svd"
            else "dd")
            stopping <- if (method == "copo_stable") 
                "stable"
            else copo_or(control$stopping, if (method == "hard_qda") 
                "stable"
            else "fixed")
            copo_fit(e$U, get_initial(e, TRUE), K, updates = copo_or(control$updates, max(1L, floor(log(nrow(e$U))))), 
                stopping = stopping, max_updates = copo_or(control$max_updates, 200L), inverse = if (method == 
                  "hard_qda") 
                  "chol"
                else copo_or(control$inverse, "chol"), pinv_tol = copo_or(control$pinv_tol, sqrt(.Machine$double.eps)), 
                keep_history = copo_or(control$keep_history, TRUE))
        }
        else if (method == "kmeans") 
            benchmark_kmeans(copo_dense(X, copo_or(control$max_dense_bytes, Inf)), K, seed, benchmark_raw_control(control))
        else if (method %in% c("spectral", "dd_spectral")) {
            e <- get_embedding(if (method == "spectral") 
                "svd"
            else "dd")
            if (is.null(e$scaled)) 
                stop("Nonpositive leading DD eigenvalue")
            benchmark_kmeans(e$scaled, K, copo_or(context$initialization_seed, seed), control)
        }
        else if (method %in% c("hard_em", "soft_em")) {
            e <- get_embedding("dd")
            initial <- get_initial(e, TRUE)
            if (method == "hard_em") 
                benchmark_hard_em(e$U, initial, K, control)
            else benchmark_full_em(e$U, initial, K, control)
        }
        else if (method %in% c("dd_gmm", "reg_projected_gmm")) {
            e <- get_embedding("dd")
            initial <- get_initial(e)
            if (method == "dd_gmm") 
                benchmark_full_em(e$U, initial, K, control)
            else benchmark_ridge_em(e$U, initial, K, control)
        }
        else if (method == "hddc") 
            benchmark_hddc(copo_dense(X, copo_or(control$max_dense_bytes, Inf)), K, seed, control)
        else if (method %in% c("rp_em", "rp_ensemble")) 
            benchmark_rp(X, K, seed, control, method == "rp_ensemble")
        else if (method == "ambient_em") 
            benchmark_ambient_em(X, K, seed, control)
        else if (method %in% c("gram_spectral", "normalized_spectral")) {
            if (is.null(context$kernel)) 
                stop("Kernel spectral baseline needs context$kernel")
            e <- copo_kernel_embedding(context$kernel, copo_or(control$rank, K), if (method == "gram_spectral") 
                "gram"
            else "normalized")
            benchmark_kmeans(e$scaled, K, seed, control)
        }
        else if (is.function(context$external_fit)) 
            context$external_fit(method, X, K, seed, control)
        else benchmark_missing(paste("No external fitter supplied for", method))
    }, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    }), error = function(e) benchmark_result(NULL, if (inherits(e, "benchmark_unavailable")) 
        e$status
    else "failed", conditionMessage(e)))
    answer$method <- requested
    answer$warnings <- unique(warnings)
    answer$seconds <- proc.time()[["elapsed"]] - started
    answer$R_version <- R.version.string
    shared <- method %in% c("copo", "copo_stable", "copo_svd", "hard_qda")
    answer$engine_invoked <- shared && !is.null(answer$algorithm_id)
    answer$algorithm_id <- copo_or(answer$algorithm_id, if (shared) 
        COPO_ALGORITHM_ID
    else paste0("baseline:", method))
    answer
}
