`%or%` <- function(x, y) if (is.null(x)) y else x
.gvec <- function(x, mode = "numeric") {
    x <- unlist(x, recursive = TRUE, use.names = FALSE)
    if (mode == "character") 
        as.character(x)
    else as.numeric(x)
}
.gseed <- function(seed, expression) {
    old_kind <- RNGkind()
    had <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
    if (had) 
        old <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
    on.exit({
        do.call(RNGkind, as.list(old_kind))
        if (had) assign(".Random.seed", old, .GlobalEnv) else if (exists(".Random.seed", .GlobalEnv, 
            inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    })
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(as.integer(seed))
    force(expression)
}
.gcounts <- function(n, K, counts = NULL) {
    weights <- if (is.null(counts)) 
        rep(1, K)
    else .gvec(counts)
    stopifnot(length(weights) == K, all(weights > 0), n >= K)
    expected <- n * weights/sum(weights)
    out <- pmax(1L, floor(expected))
    while (sum(out) < n) {
        i <- which.max(expected - out)
        out[i] <- out[i] + 1L
    }
    while (sum(out) > n) {
        i <- which.max(ifelse(out > 1, out - expected, -Inf))
        out[i] <- out[i] - 1L
    }
    as.integer(out)
}
.gphase_basis <- function(p) {
    cbind(rep(1/sqrt(p), p), sqrt(2/p) * cos(pi * (seq_len(p) - 0.5)/p))
}
.gbasis <- function(p, K) {
    z <- qr(matrix(rnorm(p * K), p, K))
    B <- qr.Q(z)[, seq_len(K), drop = FALSE]
    signs <- sign(diag(qr.R(z)))
    signs[signs == 0] <- 1
    sweep(B, 2L, signs, "*")
}
.ggaussian <- function(s) {
    n <- as.integer(s$n)
    p <- as.integer(s$p)
    K <- as.integer(s$K_true)
    counts <- .gcounts(n, K, s$counts)
    truth <- rep(seq_len(K), counts)
    B <- .gbasis(p, K)
    means <- (s$delta/sqrt(2)) * t(B)
    E <- matrix(rnorm(n * p), n, p)
    if (identical(s$covariance_type, "spike")) {
        h <- as.numeric(s$h)
        eta <- as.numeric(s$eta)
        common <- rep(1/sqrt(K), K)
        contrasts <- sqrt(K/(K - 1)) * (diag(K) - matrix(1/K, K, K))
        phi <- eta * acos(1/sqrt(K))
        directions <- B %*% (cos(phi) * matrix(common, K, K) + sin(phi) * contrasts)
        spike <- rnorm(n)
        base <- p/(p + h - 1)
        for (k in seq_len(K)) {
            ix <- which(truth == k)
            E[ix, ] <- sqrt(base) * (E[ix, , drop = FALSE] + sqrt(h - 1) * tcrossprod(spike[ix], directions[, 
                k]))
        }
        variances <- rep(base, K)
        covariance <- list(type = "spike", base = base, h = h, eta = eta, directions = directions)
    }
    else if (identical(s$covariance_type, "volume")) {
        broader <- if (identical(s$broader_component, "minority")) 
            which.min(counts)
        else which.max(counts)
        R <- as.numeric(s$variance_ratio)
        variances <- rep(1/(1 + (R - 1) * counts[broader]/n), K)
        variances[broader] <- R * variances[broader]
        E <- E * sqrt(variances[truth])
        covariance <- list(type = "volume", variances = variances)
    }
    else stop("Unsupported Gaussian covariance type.")
    X <- E + means[truth, , drop = FALSE]
    permutation <- sample.int(n)
    list(X = X[permutation, , drop = FALSE], truth = truth[permutation], metadata = list(means = means, 
        basis = B, counts = counts, covariance = covariance, delta = s$delta))
}
.gboundary <- function(s) {
    n <- s$n
    p <- s$p
    stopifnot(n%%2 == 0, p%%2 == 0)
    truth <- rep(1:2, each = n/2)
    alpha <- .gvec(s$alpha)
    B <- matrix(0, p, 2)
    B[seq_len(p/2), 1] <- 1/sqrt(p/2)
    B[p/2 + seq_len(p/2), 2] <- 1/sqrt(p/2)
    means <- diag(alpha * sqrt(log(n))/sqrt(2), 2) %*% t(B)
    sd <- matrix(.gvec(s$noise_sds), 2, byrow = TRUE)
    E <- matrix(rnorm(n * p), n, p)
    for (k in 1:2) for (j in 1:2) {
        ix <- which(truth == k)
        cols <- (j - 1) * (p/2) + seq_len(p/2)
        E[ix, cols] <- sd[k, j] * E[ix, cols, drop = FALSE]
    }
    list(X = means[truth, , drop = FALSE] + E, truth = truth, metadata = list(means = means, half_sds = sd, 
        counts = c(n/2, n/2)))
}
.gnon_gaussian <- function(s, profile) {
    n <- as.integer(s$n)
    p <- as.integer(s$p)
    J <- as.integer(s$J %or% p)
    if (profile == "smoke") 
        J <- if (s$distribution == "probit") 
            2L * floor(p/6L)
        else p
    stopifnot(n%%2 == 0, J%%2 == 0)
    truth <- rep(1:2, each = n/2)
    half <- n/2
    if (s$distribution == "gamma") {
        first <- cbind(matrix(rgamma(n * J/4, 1, scale = 1), half, J/2), matrix(rgamma(n * J/4, 0.2, 
            scale = 10), half, J/2))
        second <- cbind(matrix(rgamma(n * J/4, 2, scale = 1), half, J/2), matrix(rgamma(n * J/4, 1, scale = 1), 
            half, J/2))
        X <- rbind(first, second)
    }
    else if (s$distribution == "negative_binomial") {
        first <- cbind(matrix(rnbinom(n * J/4, size = 6, prob = 0.48), half, J/2), matrix(rnbinom(n * 
            J/4, size = 1, prob = 0.08), half, J/2))
        second <- cbind(matrix(rnbinom(n * J/4, size = 3, prob = 0.24), half, J/2), matrix(rnbinom(n * 
            J/4, size = 3, prob = 0.24), half, J/2))
        X <- rbind(first, second)
    }
    else if (s$distribution == "ising") {
        if (!requireNamespace("IsingSampler", quietly = TRUE)) 
            stop("IsingSampler is required for the canonical 0/1 Ising generator.")
        stopifnot(J%%4 == 0)
        graph <- function(rho) {
            a <- rho^abs(outer(1:4, 1:4, "-"))
            diag(a) <- 0
            a
        }
        first <- IsingSampler::IsingSampler(n * J/8, graph = graph(0.1), thresholds = rep(-1, 4))
        second <- IsingSampler::IsingSampler(n * J/8, graph = -graph(0.3), thresholds = c(-3, -3, -1, 
            -1))
        X <- rbind(matrix(as.vector(t(first)), half, J, byrow = TRUE), matrix(as.vector(t(second)), half, 
            J, byrow = TRUE))
    }
    else if (s$distribution == "probit") {
        latent <- lapply(1:2, function(k) {
            rho <- 0.5 * runif(J/2)
            G <- matrix(rnorm(half * J), half, J)
            for (j in seq_len(J/2)) {
                ix <- 2 * j - c(1, 0)
                A <- matrix(c(1, rho[j], rho[j], 1), 2)
                G[, ix] <- G[, ix, drop = FALSE] %*% chol(A)
            }
            G
        })
        thresholds <- list(c(rep(1, J/2), rep(0.1, J/2)), c(rep(1.5, J/2), rep(-0.2, J/2)))
        bits <- rbind(sweep(latent[[1]], 2, thresholds[[1]], ">="), sweep(latent[[2]], 2, thresholds[[2]], 
            ">="))
        X <- matrix(0, n, 3 * J)
        for (i in seq_len(n)) for (j in seq_len(J)) {
            column <- (j - 1L) * 3L + as.integer(bits[i, j])
            if (column > 0L) 
                X[i, column] <- 1
        }
    }
    else stop("Unknown non-Gaussian distribution.")
    list(X = X, truth = truth, metadata = list(distribution = s$distribution, J = J, actual_p = ncol(X), 
        spin_coding = if (s$distribution == "ising") "0/1" else NULL, smoke_dimension_note = if (profile == 
            "smoke" && s$distribution == "probit") "J26,observed78: retain complete 3J encoding and 2-variable latent blocks." else NULL))
}
.gsparse <- function(s, profile) {
    n <- s$n
    p <- s$p
    S <- as.integer(s$support)
    if (profile == "smoke") 
        S <- max(2L, 2L * floor(min(S, p)/2))
    alpha <- if (identical(s$panel, "dimension")) 
        4 * (p/n)^0.25
    else s$alpha
    means <- matrix(0, 2, p)
    means[1, seq_len(S/2)] <- alpha/sqrt(S)
    means[2, S/2 + seq_len(S/2)] <- alpha/sqrt(S)
    truth <- rep(1:2, each = n/2)
    rho <- s$rho
    rho2 <- s$rho_second
    covariance <- rho * diag(p) - 2 * crossprod(means, diag(c(rho - 1, rho - rho2), 2) %*% means)/alpha^2
    X <- matrix(rnorm(n * p), n, p) %*% chol(covariance) + means[truth, , drop = FALSE]
    list(X = X, truth = truth, metadata = list(support = S, alpha = alpha, means = means, covariance = covariance))
}
.ggaussian_em <- function(s) {
    b <- list(n = s$n, p = s$p, alpha = c(s$mean_amplitude, s$mean_amplitude)/sqrt(log(s$n)), noise_sds = s$noise_sds)
    .gboundary(b)
}
.ggeometry <- function(delta, n, p, variances) {
    q <- 4 * p/(n * delta^2)
    v1 <- variances[1]
    v2 <- variances[2]
    S1 <- diag(v1, 2) + q * v1 * diag(c((1 - 2/n) * v1, v2))
    S2 <- diag(v2, 2) + q * v2 * diag(c(v1, (1 - 2/n) * v2))
    w1 <- c(delta/sqrt(2), 0)
    w2 <- rev(w1)
    P1 <- solve(S1)
    P2 <- solve(S2)
    at <- function(a) {
        x <- solve(a * P1 + (1 - a) * P2, a * P1 %*% w1 + (1 - a) * P2 %*% w2)
        c(sum((x - w1) * (P1 %*% (x - w1))), sum((x - w2) * (P2 %*% (x - w2))))
    }
    a <- uniroot(function(a) {
        v <- at(a)
        v[1] - v[2]
    }, c(0, 1), tol = 1e-13)$root
    list(snr = sqrt(max(at(a))), effective_covariances = list(S1, S2), equal_cost_residual = diff(at(a)))
}
.gweak <- function(s) {
    n <- s$n
    p <- s$p
    v <- .gvec(s$variances)
    target <- s$target_snr_multiplier * sqrt(log(log(n)))
    upper <- max(1, sum(sqrt(v)) * target)
    while (.ggeometry(upper, n, p, v)$snr < target) upper <- 2 * upper
    delta <- uniroot(function(d) .ggeometry(d, n, p, v)$snr - target, c(1e-04, upper), tol = 1e-11)$root
    B <- .gphase_basis(p)
    means <- (delta/sqrt(2)) * t(B)
    truth <- sample(rep(1:2, each = n/2))
    X <- matrix(rnorm(n * p), n, p) * sqrt(v[truth]) + means[truth, , drop = FALSE]
    list(X = X, truth = truth, metadata = c(list(delta = delta, target_snr = target, variances = v, means = means), 
        .ggeometry(delta, n, p, v)))
}
.gphase <- function(s) {
    n <- s$n
    p <- s$p
    L <- 2 * log(n)
    delta <- 2 * sqrt(L/s$x)
    tr2 <- n * L * s$y/((1 - 1/n) * s$x^2)
    v <- sqrt((tr2 - 2)/(p - 2))
    stopifnot(v > 0, n%%2 == 0)
    B <- .gphase_basis(p)
    truth <- sample(rep(1:2, each = n/2))
    G <- matrix(rnorm(n * p), n, p)
    parallel <- G %*% B
    perpendicular <- G - tcrossprod(parallel, B)
    centers <- matrix(0, n, 2)
    centers[cbind(seq_len(n), truth)] <- delta/sqrt(2)
    X <- tcrossprod(centers + parallel, B) + sqrt(v) * perpendicular
    list(X = X, truth = truth, metadata = list(x = s$x, y = s$y, delta = delta, orthogonal_variance = v, 
        trace_sigma2 = tr2, snr = sqrt(L/(s$x + s$y)), rho = 1/sqrt(s$x + s$y), snr_mod = sqrt(L/s$x), 
        snr_exc = sqrt(L/s$y)))
}
.gr3 <- function(s) {
    n <- s$n
    p <- s$p
    stopifnot(n%%2 == 0, p%%8 == 0)
    B <- matrix(0, p, 2)
    B[seq_len(p/2), 1] <- sqrt(2/p)
    B[p/2 + seq_len(p/2), 2] <- sqrt(2/p)
    vars <- switch(s$covariance, isotropic = matrix(1, 2, 2), equal = matrix(1, 2, 2), volume = matrix(c(1.8, 
        1.8, 0.2, 0.2), 2, byrow = TRUE), shape = matrix(c(1.8, 0.2, 0.2, 1.8), 2, byrow = TRUE), stop("Unknown R3 covariance."))
    truth <- sample(rep(1:2, each = n/2))
    noise <- s$noise %or% "gaussian"
    E <- switch(noise, gaussian = matrix(rnorm(n * p), n, p), bounded = matrix(sample(c(-1, 1), n * p, 
        replace = TRUE), n, p), gamma = matrix(rgamma(n * p, shape = 1) - 1, n, p), stop("Unknown R3 noise."))
    if (noise != "gaussian") {
        rho <- 0.3
        root <- sqrt(1 - rho)
        common <- (sqrt(1 + 3 * rho) - root)/4
        for (start in seq.int(1L, p, 4L)) {
            ix <- start + 0:3
            block <- E[, ix, drop = FALSE]
            E[, ix] <- root * block + common * rowSums(block)
        }
    }
    for (j in 1:2) {
        ix <- (j - 1) * (p/2) + seq_len(p/2)
        E[, ix] <- E[, ix, drop = FALSE] * sqrt(vars[truth, j])
    }
    means <- (s$delta/sqrt(2)) * t(B)
    list(X = E + means[truth, , drop = FALSE], truth = truth, metadata = list(delta = s$delta, half_variances = vars, 
        means = means, initializer = s$initializer, corruption = s$corruption, initialization_repeats = s$initialization_repeats))
}
.gcircles <- function(s) {
    n <- s$n
    truth <- rep(1:2, each = n/2)
    angle <- runif(n, 0, 2 * pi)
    radius <- c(s$inner_radius, s$outer_radius)[truth]
    X <- cbind(radius * cos(angle), radius * sin(angle)) + matrix(rnorm(2 * n, sd = s$noise), n, 2)
    ix <- sample.int(n)
    X <- X[ix, , drop = FALSE]
    truth <- truth[ix]
    D <- pmax(outer(rowSums(X^2), rowSums(X^2), "+") - 2 * tcrossprod(X), 0)
    width <- s$bandwidth_factor * median(sqrt(D[upper.tri(D)]))
    stopifnot(width > 0)
    kernel <- exp(-D/(2 * width^2))
    diag(kernel) <- 1
    list(X = X, truth = truth, kernel = kernel, metadata = list(noise = s$noise, bandwidth = width, bandwidth_factor = s$bandwidth_factor, 
        inner_radius = s$inner_radius, outer_radius = s$outer_radius, kernel_interpretation = "Gram matrix, not feature matrix."))
}
.gsingle_cache <- new.env(parent = emptyenv())
.gread_single <- function(data_config) {
    path <- data_config$single_cell %or% data_config$cell_data
    if (is.null(path) || !file.exists(path)) 
        stop("Provide the external single_cell RDS; no biological substitute is generated.")
    md5 <- unname(tools::md5sum(path))
    canonical <- "70217072f9c4014968451300c67d59af"
    expected <- data_config$single_cell_md5 %or% canonical
    if (!identical(md5, expected)) 
        stop("Single-cell file MD5 does not match the pinned input digest.")
    key <- paste(normalizePath(path), md5)
    if (exists(key, .gsingle_cache, inherits = FALSE)) 
        return(get(key, .gsingle_cache))
    object <- readRDS(path)
    if (inherits(object, "Seurat")) {
        if (!requireNamespace("SeuratObject", quietly = TRUE)) 
            stop("SeuratObject is required to read a Seurat RDS.")
        counts <- tryCatch(SeuratObject::GetAssayData(object, assay = "RNA", layer = "counts"), error = function(e) SeuratObject::GetAssayData(object, 
            assay = "RNA", slot = "counts"))
        labels <- as.character(object[[]]$cell_type)
    }
    else if (is.list(object) && !is.null(object$counts) && !is.null(object$cell_type)) {
        if (!identical(as.character(object$source_md5), canonical)) 
            stop("Portable counts list must record the canonical source_md5.")
        counts <- object$counts
        labels <- as.character(object$cell_type)
    }
    else stop("Expected a Seurat object or list(counts,cell_type,source_md5).")
    expected_counts <- c(`endothelial cell` = 156, `smooth muscle cell` = 165, `stromal cell` = 15607, 
        pericyte = 2104, leukocyte = 283)
    if (!identical(as.integer(dim(counts)), c(19298L, 18315L)) || length(labels) != 18315L || anyNA(labels)) 
        stop("Single-cell input dimensions/labels do not match the canonical data.")
    if (!identical(as.integer(table(factor(labels, levels = names(expected_counts)))), as.integer(expected_counts))) 
        stop("Canonical five cell-type counts do not match.")
    values <- if (inherits(counts, "sparseMatrix")) 
        counts@x
    else as.numeric(counts)
    if (any(!is.finite(values)) || any(values < 0) || any(values != floor(values))) 
        stop("Input must contain nonnegative integer activity counts.")
    result <- list(counts = counts, labels = labels, md5 = md5, source_md5 = canonical)
    assign(key, result, .gsingle_cache)
    result
}
.gsingle <- function(s, data_config, profile) {
    if (!requireNamespace("Matrix", quietly = TRUE)) 
        stop("Matrix is required for cell-count workflows.")
    types <- .gvec(s$cell_types, "character")
    if (profile == "smoke") {
        n <- 40L
        p <- 80L
        K <- length(types)
        truth <- rep(seq_len(K), .gcounts(n, K))
        rates <- matrix(0.15, p, K)
        for (k in seq_len(K)) rates[seq.int(k, p, by = K), k] <- 1.5
        C <- matrix(rpois(p * n, lambda = as.vector(rates[, truth, drop = FALSE])), p, n)
        C[1, ] <- C[1, ] + 1
        C <- Matrix::Matrix(C, sparse = TRUE)
        selected <- seq_len(n)
        labels <- types[truth]
        input <- list(md5 = NA_character_, source_md5 = NA_character_)
    }
    else {
        input <- .gread_single(data_config)
        groups <- lapply(types, function(type) which(input$labels == type))
        if (identical(s$cell_selection, "random")) 
            groups <- lapply(groups, function(ix) sample(ix, length(ix)))
        if (!identical(s$cell_selection, "full")) 
            groups <- lapply(groups, function(ix) head(ix, as.integer(s$cap)))
        selected <- unlist(groups, use.names = FALSE)
        if (identical(s$cell_selection, "full")) 
            selected <- sort(selected)
        else if (identical(s$cell_selection, "random")) 
            selected <- sample(selected, length(selected))
        C <- input$counts[, selected, drop = FALSE]
        labels <- input$labels[selected]
        truth <- match(labels, types)
    }
    totals <- Matrix::colSums(C)
    if (any(totals <= 0)) 
        stop("A selected cell has zero total activity.")
    scaled <- if (inherits(C, "sparseMatrix")) 
        C %*% Matrix::Diagonal(x = 100/totals)
    else sweep(C, 2, 100/totals, "*")
    logged <- log1p(scaled)
    center <- if (isFALSE(s$feature_centering)) 
        rep(0, nrow(logged))
    else as.numeric(Matrix::rowMeans(logged))
    X <- list(matrix = if (inherits(logged, "Matrix")) Matrix::t(logged) else t(logged), center = center)
    list(X = X, truth = as.integer(truth), metadata = list(synthetic_fixture = profile == "smoke", source_rows = selected, 
        cell_types = types, input_md5 = input$md5, canonical_source_md5 = input$source_md5, actual_n = length(truth), 
        actual_p = nrow(C), scale_factor = 100, transformation = "log1p", centering = if (isFALSE(s$feature_centering)) "none" else "feature means over CURRENT selected cells", 
        variance_scaling = FALSE, feature_selection = "none", cell_totals_range = range(totals), source_labels = labels))
}
.gsimplex <- function(s) {
    n <- s$n
    p <- s$p
    K <- s$K_true
    r <- K - 1
    stopifnot(K %in% c(3L, 4L, 5L), p >= r)
    angles <- 2 * pi * (seq_len(p) - 1)/p
    B <- sqrt(2/p) * cbind(cos(angles), sin(angles), cos(2 * angles), sin(2 * angles))[, seq_len(r), 
        drop = FALSE]
    contrasts <- contr.helmert(K)
    contrasts <- sweep(contrasts, 2, sqrt(colSums(contrasts^2)), "/")
    vertices <- sqrt(K/(K - 1)) * contrasts
    gap <- s$minimum_separation * (log(n)/log(s$n_reference))^s$separation_log_exponent
    radius <- gap * sqrt((K - 1)/(2 * K))
    means <- radius * vertices %*% t(B)
    truth <- rep(seq_len(K), .gcounts(n, K))
    X <- means[truth, , drop = FALSE] + matrix(rnorm(n * p), n, p)
    list(X = X, truth = truth, metadata = list(means = means, minimum_separation = gap, signal_rank = r, 
        selection_family = "gaussian"))
}
generate_study_data <- function(study, setting, seed, data_config = list(), profile = "full") {
    if (!profile %in% c("full", "pilot", "smoke")) 
        stop("Unknown generation profile.")
    s <- setting
    if (profile == "smoke") {
        s$n <- 40L
        s$p <- 80L
        if (study$family == "circles") 
            s$p <- 2L
        if (!is.null(s$counts)) 
            s$counts <- .gcounts(s$n, s$K_true, s$counts)
    }
    used_seed <- if (study$family == "boundary" && profile != "smoke" && !is.null(s$original_seed)) 
        s$original_seed
    else seed
    result <- .gseed(used_seed, switch(study$family, gaussian = .ggaussian(s), boundary = .gboundary(s), 
        non_gaussian = .gnon_gaussian(s, profile), sparse = .gsparse(s, profile), gaussian_em = .ggaussian_em(s), 
        phase = .gphase(s), weak = .gweak(s), r3 = .gr3(s), circles = .gcircles(s), single_cell = .gsingle(s, 
            data_config, profile), cluster_selection = .gsimplex(s), analytic = stop("Analytic geometry has no generated dataset."), 
        stop("Unknown scientific family: ", study$family)))
    if (is.null(result$metadata)) 
        result$metadata <- list()
    dimX <- if (is.list(result$X)) 
        dim(result$X$matrix)
    else dim(result$X)
    stopifnot(length(result$truth) == dimX[1], all(is.finite(result$truth)), length(unique(result$truth)) == 
        s$K_true)
    result$metadata <- c(result$metadata, list(study_id = study$id, setting_id = setting$setting_id, 
        profile = profile, generation_seed = as.integer(used_seed), requested_seed = as.integer(seed), 
        actual_dimensions = dimX, algorithm_results = "Fresh data; no archived numerical outcomes reused."))
    result
}
