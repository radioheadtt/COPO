paper_scales <- function(Z, initial) {
    n <- nrow(Z)
    p <- ncol(Z)
    mu1 <- colMeans(Z[initial == 1, , drop = FALSE])
    mu2 <- colMeans(Z[initial == 2, , drop = FALSE])
    residual <- Z - rbind(mu1, mu2)[initial, , drop = FALSE]
    delta <- mu1 - mu2
    D <- residual/sqrt(n)
    G <- tcrossprod(D)
    e <- eigen(G, symmetric = TRUE)
    keep <- e$values > max(e$values) * max(n, p) * .Machine$double.eps
    projected <- if (any(keep)) 
        drop(crossprod(D, e$vectors[, keep, drop = FALSE] %*% (drop(crossprod(e$vectors[, keep, drop = FALSE], 
            D %*% delta))/e$values[keep])))
    else numeric(p)
    h <- delta - projected
    list(contrast = max(abs(delta)), mean_variance = sum(residual^2)/(n * p), null_numerator = sum(delta * 
        h), null_l1 = sum(abs(h)), null_residual = max(abs(D %*% h)), null_scale = max(1, norm(D, "F") * 
        sqrt(sum(h^2))))
}
paper_fit <- function(Z, initial, fraction, eta, scales = NULL) {
    if (is.null(scales)) 
        scales <- paper_scales(Z, initial)
    lambda <- fraction * scales$contrast
    ridge <- eta * scales$mean_variance
    if (eta == 0 && scales$null_residual < 1e-10 * scales$null_scale && scales$null_numerator - lambda * 
        scales$null_l1 > 1e-09 * max(1, scales$null_numerator)) 
        stop("Numerical null-direction certificate: initial quadratic objective is unbounded")
    rate <- sqrt(log(ncol(Z))/nrow(Z))
    kappa <- 0.3
    fit <- chime_em(Z, T0 = 10L, kappa = kappa, lambda0 = lambda, C_lambda = (1 - kappa) * 0.25 * lambda/rate, 
        initial_cluster = initial, ridge = ridge, tol = 1e-06, maxit = 10000L)
    if (fit$status != "completed" || length(unique(fit$cluster)) != 2L) 
        stop("Returned a collapsed partition")
    stopifnot(all(is.finite(fit$history$kkt)), max(fit$history$kkt) <= 1.0001e-06)
    fit
}
paper_tune <- function(Z, initial, seed, progress) {
    fractions <- c(0.025, 0.075, 0.2, 0.4, 0.6, 0.8, 0.95)
    grid <- expand.grid(fraction = fractions, eta = c(0, 1, 10))
    grid <- grid[grid$eta == 0 | grid$fraction %in% c(0.025, 0.075, 0.2), , drop = FALSE]
    grid$candidate <- seq_len(nrow(grid))
    set.seed(seed)
    ids <- lapply(1:3, function(i) sort(sample.int(nrow(Z), nrow(Z)%/%2L)))
    halves <- lapply(seq_along(ids), function(i) {
        test <- Z[ids[[i]], , drop = FALSE]
        train <- Z[-ids[[i]], , drop = FALSE]
        initialize <- function(X, offset) {
            set.seed(as.integer((as.double(seed) + i * 1009 + offset)%%2147483646 + 1))
            stats::kmeans(X, 2, nstart = 20, iter.max = 100)$cluster
        }
        a <- initialize(train, 17)
        b <- initialize(test, 29)
        list(train = train, test = test, a = a, b = b, scale_a = paper_scales(train, a), scale_b = paper_scales(test, 
            b))
    })
    rows <- list()
    for (j in seq_len(nrow(grid))) for (i in seq_along(halves)) {
        h <- halves[[i]]
        tick <- proc.time()[["elapsed"]]
        result <- tryCatch({
            a <- paper_fit(h$train, h$a, grid$fraction[j], grid$eta[j], h$scale_a)
            b <- paper_fit(h$test, h$b, grid$fraction[j], grid$eta[j], h$scale_b)
            pred <- chime_predict(a, h$test)$cluster
            if (length(unique(pred)) != 2L) 
                stop("Held-out predicted partition collapsed")
            ari <- score_partition(b$cluster, pred)$ARI
            list(ari = ari, reason = "")
        }, error = function(e) list(ari = NA_real_, reason = conditionMessage(e)))
        rows[[length(rows) + 1L]] <- data.frame(candidate = grid$candidate[j], fraction = grid$fraction[j], 
            eta = grid$eta[j], split = i, ARI = result$ari, reason = result$reason, seconds = proc.time()[["elapsed"]] - 
                tick)
        write.csv(do.call(rbind, rows), file.path(progress, "split_scores.csv"), row.names = FALSE)
    }
    splits <- do.call(rbind, rows)
    grid$valid_splits <- 0L
    grid$prediction_strength <- NA_real_
    for (j in seq_len(nrow(grid))) {
        a <- splits$ARI[splits$candidate == grid$candidate[j]]
        grid$valid_splits[j] <- sum(is.finite(a))
        if (all(is.finite(a))) 
            grid$prediction_strength[j] <- mean(a)
    }
    selected <- list()
    fullscales <- paper_scales(Z, initial)
    for (mode in c("strict_paper", "paper_plus_ridge")) {
        candidates <- which(if (mode == "strict_paper") 
            grid$eta == 0
        else grid$eta > 0)
        candidates <- candidates[is.finite(grid$prediction_strength[candidates])]
        candidates <- candidates[order(-grid$prediction_strength[candidates], -grid$fraction[candidates], 
            -grid$eta[candidates])]
        fit <- NULL
        choice <- NULL
        attempts <- list()
        for (j in candidates) {
            value <- tryCatch(paper_fit(Z, initial, grid$fraction[j], grid$eta[j], fullscales), error = identity)
            attempts[[length(attempts) + 1L]] <- list(candidate = grid$candidate[j], status = if (inherits(value, 
                "error")) conditionMessage(value) else "completed")
            if (!inherits(value, "error")) {
                fit <- value
                choice <- grid[j, , drop = FALSE]
                break
            }
        }
        selected[[mode]] <- list(fit = fit, choice = choice, refit_attempts = attempts)
    }
    list(selected = selected, candidates = grid, split_scores = splits, split_indices = ids, full_scales = fullscales, 
        settings = list(T0 = 10, kappa = 0.3, penalty_floor_ratio = 0.25, splits = 3, seed = seed, initialization = "original full-data K-means labels; independent 20-start K-means in each half", 
            ridge_definition = "eta * initial pooled within-cluster mean variance; fixed during each EM fit"))
}
