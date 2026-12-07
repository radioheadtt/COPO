copo_x_parts <- function(X) {
    centered <- is.list(X) && !is.null(X$matrix)
    A <- if (centered) 
        X$matrix
    else X
    if (length(dim(A)) != 2L || any(dim(A) < 1L)) 
        stop("X must have observations in rows")
    if (inherits(A, "Matrix") && !requireNamespace("Matrix", quietly = TRUE)) 
        stop("Matrix is required")
    entries <- if (inherits(A, "sparseMatrix")) 
        A@x
    else A
    if (any(!is.finite(entries))) 
        stop("X contains nonfinite entries")
    center <- if (centered) 
        as.numeric(copo_or(X$center, rep(0, ncol(A))))
    else rep(0, ncol(A))
    if (length(center) != ncol(A) || any(!is.finite(center))) 
        stop("Invalid feature-centering vector")
    list(matrix = A, center = center, n = nrow(A), p = ncol(A))
}
copo_x_dim <- function(X) {
    p <- copo_x_parts(X)
    c(p$n, p$p)
}
cp_matrix <- function(X) if (is.list(X) && !is.null(X$matrix)) X$matrix else X
cp_nrow <- function(X) nrow(cp_matrix(X))
cp_ncol <- function(X) ncol(cp_matrix(X))
copo_dense <- function(X, max_bytes = Inf) {
    p <- copo_x_parts(X)
    if (8 * as.double(p$n) * p$p > max_bytes) 
        stop("Dense baseline exceeds configured max_dense_bytes")
    sweep(as.matrix(p$matrix), 2L, p$center, "-")
}
copo_project <- function(X, projection) {
    p <- copo_x_parts(X)
    sweep(as.matrix(p$matrix %*% projection), 2L, as.numeric(crossprod(p$center, projection)), "-")
}
copo_row_squared <- function(parts) {
    A <- parts$matrix
    if (inherits(A, "sparseMatrix")) {
        A <- methods::as(A, "dgCMatrix")
        norms <- numeric(nrow(A))
        if (length(A@x)) 
            for (first in seq.int(1L, length(A@x), by = 1000000L)) {
                ix <- seq.int(first, min(length(A@x), first + 999999L))
                chunk <- rowsum(A@x[ix]^2, A@i[ix] + 1L, reorder = FALSE)
                rows <- as.integer(rownames(chunk))
                norms[rows] <- norms[rows] + chunk[, 1L]
            }
    }
    else norms <- rowSums(A^2)
    answer <- norms - 2 * as.numeric(A %*% parts$center) + sum(parts$center^2)
    if (any(answer < -1e-08 * max(1, norms, sum(parts$center^2)))) 
        stop("Invalid centered row norms")
    pmax(answer, 0)
}
copo_embedding <- function(X, rank, type = "dd", seed = 1L, dense_threshold = 500L, tol = 1e-09, maxitr = 5000L) {
    started <- proc.time()[["elapsed"]]
    parts <- copo_x_parts(X)
    rank <- copo_integer(rank, "rank", 1L)
    type <- switch(type, spectral = "svd", canonical = "svd", type)
    if (!type %in% c("dd", "svd")) 
        stop("Embedding type must be dd or svd")
    if (rank >= min(parts$n, parts$p)) 
        stop("Embedding rank must be smaller than n and p")
    result <- copo_with_seed(seed, function() {
        if (type == "svd") {
            if (min(parts$n, parts$p) <= dense_threshold) {
                fit <- svd(copo_dense(X), nu = rank, nv = 0L)
            }
            else {
                if (!requireNamespace("RSpectra", quietly = TRUE)) 
                  stop("RSpectra is required for large SVD embeddings")
                fit <- RSpectra::svds(parts$matrix, rank, nu = rank, nv = 0L, opts = list(center = parts$center, 
                  scale = FALSE, tol = tol, maxitr = maxitr))
            }
            if (!is.null(fit$nconv) && fit$nconv < rank) 
                stop("SVD did not converge")
            index <- order(fit$d, decreasing = TRUE)[seq_len(rank)]
            list(U = fit$u[, index, drop = FALSE], values = fit$d[index], scaled = sweep(fit$u[, index, 
                drop = FALSE], 2L, fit$d[index], "*"), backend = "svd")
        }
        else {
            diagonal <- copo_row_squared(parts)
            multiply <- function(v, args) {
                Atv <- as.numeric(if (inherits(parts$matrix, "Matrix")) Matrix::crossprod(parts$matrix, 
                  v) else crossprod(parts$matrix, v)) - parts$center * sum(v)
                as.numeric(parts$matrix %*% Atv) - sum(parts$center * Atv) - diagonal * v
            }
            if (parts$n <= dense_threshold || !requireNamespace("RSpectra", quietly = TRUE)) {
                if (parts$n > 2000L) 
                  stop("RSpectra is required for large matrix-free DD embeddings")
                A <- copo_dense(X)
                G <- tcrossprod(A)
                diag(G) <- 0
                fit <- eigen(G, symmetric = TRUE)
            }
            else fit <- RSpectra::eigs_sym(multiply, rank, n = parts$n, which = "LA", opts = list(tol = tol, 
                maxitr = maxitr, initvec = seq_len(parts$n)/parts$n))
            if (!is.null(fit$nconv) && fit$nconv < rank) 
                stop("DD eigensolver did not converge")
            index <- order(fit$values, decreasing = TRUE)[seq_len(rank)]
            U <- fit$vectors[, index, drop = FALSE]
            values <- fit$values[index]
            residual <- max(vapply(seq_len(rank), function(j) sqrt(sum((multiply(U[, j], NULL) - values[j] * 
                U[, j])^2))/max(1, abs(values[j])), numeric(1)))
            if (!is.finite(residual) || residual > max(1e-07, 100 * tol)) 
                stop("DD eigenpair residual check failed")
            list(U = U, values = values, scaled = if (all(values > 0)) sweep(U, 2L, sqrt(values), "*") else NULL, 
                backend = if (parts$n <= dense_threshold) "dense" else "operator", residual = residual)
        }
    })
    if (any(!is.finite(result$U)) || any(!is.finite(result$values))) 
        stop("Invalid embedding")
    result$type <- type
    result$rank <- rank
    result$seconds <- proc.time()[["elapsed"]] - started
    result
}
copo_initialize <- function(embedding, K, seed, nstart = 20L, iter.max = 100L) {
    if (is.null(embedding$scaled)) 
        stop("Spectral initialization requires positive leading eigenvalues")
    fit <- copo_with_seed(seed, function() stats::kmeans(embedding$scaled, centers = K, nstart = nstart, 
        iter.max = iter.max, algorithm = "Hartigan-Wong"))
    if (!is.null(fit$ifault) && fit$ifault != 0) 
        stop("Spectral K-means did not converge")
    as.integer(fit$cluster)
}
copo_kernel_embedding <- function(kernel, rank, type = c("dd", "gram", "normalized")) {
    type <- match.arg(type)
    G <- as.matrix(kernel)
    rank <- copo_integer(rank, "rank", 1L)
    if (!is.numeric(G) || nrow(G) != ncol(G) || any(!is.finite(G)) || max(abs(G - t(G))) > 1e-09 * max(1, 
        abs(G)) || rank >= nrow(G)) 
        stop("Invalid kernel Gram matrix")
    if (type %in% c("dd", "normalized")) 
        diag(G) <- 0
    if (type == "normalized") {
        if (any(G < -1e-12)) 
            stop("Normalized spectral clustering requires nonnegative affinities")
        degree <- rowSums(G)
        if (any(degree <= 0)) 
            stop("Zero affinity degree")
        G <- G * outer(1/sqrt(degree), 1/sqrt(degree))
    }
    fit <- eigen(G, symmetric = TRUE)
    ix <- seq_len(rank)
    U <- fit$vectors[, ix, drop = FALSE]
    values <- fit$values[ix]
    scaled <- if (type == "normalized") {
        norms <- sqrt(rowSums(U^2))
        if (any(norms <= 0)) 
            stop("Zero normalized spectral row")
        U/norms
    }
    else if (all(values > 0)) 
        sweep(U, 2L, sqrt(values), "*")
    else NULL
    list(U = U, values = values, scaled = scaled, type = paste0("kernel_", type), rank = rank)
}
