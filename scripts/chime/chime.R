local({
    paths <- unlist(lapply(sys.frames(), function(frame) {
        path <- if (!is.null(frame$ofile)) 
            frame$ofile
        else frame$file
        if (is.character(path) && length(path) == 1L) 
            path
        else NULL
    }))
    paths <- paths[basename(paths) == "chime.R" & file.exists(paths)]
    if (!length(paths)) 
        stop("Load chime.R with source() or sys.source().")
    sys.source(file.path(dirname(normalizePath(tail(paths, 1L))), "chime_solver.R"), envir = parent.env(environment()))
})
chime_predict <- function(fit, Z) {
    if (!is.matrix(Z) || !is.numeric(Z) || ncol(Z) != length(fit$beta) || any(!is.finite(Z))) 
        stop("Prediction requires a finite matrix with the fitted features.")
    if (!is.null(names(fit$beta)) && !is.null(colnames(Z)) && !identical(names(fit$beta), colnames(Z))) 
        stop("Prediction feature names or order differ from the fitted features.")
    mid <- (fit$mu1 + fit$mu2)/2
    score <- drop(sweep(Z, 2L, mid) %*% fit$beta)
    list(cluster = ifelse(score >= fit$threshold, 1L, 2L), score = score, posterior2 = stats::plogis(fit$threshold - 
        score))
}
chime_em <- function(Z, T0 = 10L, kappa = 0.7, lambda0 = NULL, C_lambda = 0.05, C_initial = 0.1, initial_cluster = NULL, 
    ridge = NULL, tol = 1e-06, maxit = 10000L, verbose = FALSE) {
    scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
    if (!is.matrix(Z) || !is.numeric(Z) || nrow(Z) < 2L || ncol(Z) < 1L || any(!is.finite(Z))) 
        stop("Z must be a finite numeric matrix with at least two observations.")
    if (!scalar(T0) || T0 < 0 || T0 != floor(T0) || !scalar(kappa) || kappa < 0 || kappa >= 1 || !scalar(C_lambda) || 
        C_lambda < 0 || !scalar(C_initial) || C_initial < 0 || (!is.null(lambda0) && (!scalar(lambda0) || 
        lambda0 < 0)) || (!is.null(ridge) && (!scalar(ridge) || ridge < 0)) || !scalar(tol) || tol <= 
        0 || !scalar(maxit) || maxit < 1 || maxit != floor(maxit)) 
        stop("Invalid CHIME iteration, penalty, ridge, or solver control.")
    n <- nrow(Z)
    p <- ncol(Z)
    if (is.null(initial_cluster)) 
        initial_cluster <- stats::kmeans(Z, 2L, nstart = 10L)$cluster
    if (length(initial_cluster) != n || !all(initial_cluster %in% 1:2) || length(unique(initial_cluster)) != 
        2L) 
        stop("initial_cluster must contain both labels 1 and 2.")
    q <- as.numeric(initial_cluster == 2L)
    center <- colMeans(Z)
    X <- sweep(Z, 2L, center)
    rate <- sqrt(log(max(2L, p))/n)
    lambda <- if (is.null(lambda0)) 
        C_initial * rate
    else lambda0
    beta <- numeric(p)
    history <- vector("list", T0 + 1L)
    for (iteration in 0:T0) {
        weight <- mean(q)
        if (weight <= 0 || weight >= 1) 
            stop("CHIME lost all posterior mass for one component.")
        mu1 <- drop(crossprod(1 - q, X))/(n * (1 - weight))
        mu2 <- drop(crossprod(q, X))/(n * weight)
        if (is.null(ridge)) {
            ill_conditioned <- p > n - 2L
            if (!ill_conditioned) {
                S <- crossprod(X)/n - (1 - weight) * tcrossprod(mu1) - weight * tcrossprod(mu2)
                ill_conditioned <- rcond(S) < 1e-06
            }
            ridge <- if (ill_conditioned) 
                max(colSums(X^2)/n) * rate
            else 0
        }
        if (iteration > 0L) 
            lambda <- kappa * lambda + C_lambda * rate
        step <- chime_solve_beta(X, q, mu1, mu2, lambda, beta_init = beta, tol = tol, maxit = maxit, 
            ridge = ridge)
        if (!isTRUE(step$converged)) 
            stop(sprintf("CHIME M-step %d failed (%s), KKT residual %.4g, lambda %.4g, ridge %.4g.", 
                iteration, step$status, step$kkt, lambda, ridge))
        beta <- step$beta
        threshold <- stats::qlogis(weight)
        score <- drop(X %*% beta) - sum((mu1 + mu2) * beta)/2
        posterior <- stats::plogis(threshold - score)
        history[[iteration + 1L]] <- data.frame(iteration = iteration, lambda = lambda, ridge = ridge, 
            omega = weight, support = sum(beta != 0), kkt = step$kkt, solver_iterations = step$iterations, 
            max_posterior_change = max(abs(posterior - q)))
        if (verbose) 
            message(sprintf("CHIME step %d: support %d, lambda %.4g, KKT %.3g", iteration, sum(beta != 
                0), lambda, step$kkt))
        q <- posterior
    }
    names(beta) <- colnames(Z)
    cluster <- ifelse(score >= threshold, 1L, 2L)
    list(cluster = cluster, score = score, threshold = threshold, posterior2 = posterior, beta = beta, 
        omega = weight, mu1 = mu1 + center, mu2 = mu2 + center, lambda = lambda, status = if (length(unique(cluster)) == 
            1L) "collapsed" else "completed", history = do.call(rbind, history), initial_cluster = initial_cluster, 
        params = list(T0 = T0, kappa = kappa, C_lambda = C_lambda, C_initial = C_initial, lambda0 = history[[1L]]$lambda, 
            ridge = ridge, tol = tol, maxit = maxit))
}
