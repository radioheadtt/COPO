external_source_records <- function(method, data_config) {
    if (method == "ifpca") {
        path <- io_or(data_config$ifpca_source, "")
        if (dir.exists(path)) 
            path <- file.path(path, "ifpca.m")
        list(list(path = path, sha256 = "311364d9911723a61f496d3e15e2c3d0ca2e54b33adcc8d85d1f624da1281f14"))
    }
    else if (method == "chime") {
        folder <- io_or(data_config$chime_source, "")
        hashes <- c(CHIME.m = "e2712e81bcefcc479a1dc14d6c45453066e9c656a1cb64e883f387d3f41cbec2", clime.m = "48506489b6463b94be3382a3d830e4eb173088af29f3d367565e83cea3a1500e", 
            RandIndex.m = "7580236a517874539b914a3ae050a3a57ae6891c4b94ffa78856c30bfe78b522", Contingency.m = "7068f5201fe710c0016032077f770af3b08c3d8a4a4f94b23c76590fecaf2870")
        lapply(names(hashes), function(name) list(path = file.path(folder, name), sha256 = unname(hashes[[name]])))
    }
    else list()
}
external_problem <- function(method, data_config, K) {
    if (!method %in% c("ifpca", "chime")) 
        return(NULL)
    if (method == "chime" && K != 2L) 
        return(NULL)
    for (record in external_source_records(method, data_config)) {
        if (!nzchar(record$path) || !file.exists(record$path)) 
            return(paste("Missing pinned", method, "source; see third_party/README.md"))
        if (!identical(io_sha256(record$path), record$sha256)) 
            return(paste("Pinned", method, "source checksum mismatch"))
    }
    command <- io_or(data_config$matlab_command, "matlab")
    executable <- if (file.exists(command)) 
        command
    else unname(Sys.which(command))
    if (!nzchar(executable)) 
        return("MATLAB executable unavailable; provide --matlab-command")
    if (!requireNamespace("R.matlab", quietly = TRUE)) 
        return("R.matlab is required for the official MATLAB adapters")
    NULL
}
external_preflight <- function(methods, data_config, policy, K) {
    if (!identical(policy, "require")) 
        return(invisible(TRUE))
    for (method in intersect(methods, c("ifpca", "chime"))) {
        problem <- external_problem(method, data_config, K)
        if (!is.null(problem)) 
            stop(problem)
    }
    invisible(TRUE)
}
external_fit <- function(method, X, K, seed, control, data_config, repo) {
    if (!method %in% c("ifpca", "chime")) 
        return(benchmark_result(NULL, "unavailable", paste("Unknown external method", method)))
    if (method == "chime" && K != 2L) 
        return(benchmark_result(NULL, "not_applicable", "Authors' CHIME is a two-component method"))
    problem <- external_problem(method, data_config, K)
    if (!is.null(problem)) 
        return(benchmark_result(NULL, "unavailable", problem))
    Z <- copo_dense(X, io_or(control$max_dense_bytes, Inf))
    if (method == "ifpca") {
        keep <- apply(Z, 2L, stats::sd) > 0
        Z <- Z[, keep, drop = FALSE]
        if (ncol(Z) < K) 
            return(benchmark_result(NULL, "failed", "Too few nonconstant IF-PCA features"))
    }
    initial <- if (method == "chime") 
        copo_with_seed(seed, function() stats::kmeans(Z, centers = K, nstart = io_or(control$chime_nstart, 
            20L), iter.max = io_or(control$chime_kmeans_iterations, 100L))$cluster)
    else rep(1L, nrow(Z))
    work <- tempfile(paste0("copo-", method, "-"))
    dir.create(work)
    on.exit(unlink(work, recursive = TRUE), add = TRUE)
    input <- file.path(work, "input.mat")
    output <- file.path(work, "result")
    R.matlab::writeMat(input, Z = Z, initial = as.double(initial), K = as.double(K), seed = as.double(seed), 
        chime_rho = as.double(io_or(control$chime_rho, 0.05)), chime_lambda = as.double(io_or(control$chime_lambda, 
            0.1)), chime_max_iterations = as.double(io_or(control$chime_max_iterations, 50)), chime_tolerance = as.double(io_or(control$chime_tolerance, 
            1e-06)))
    source <- external_source_records(method, data_config)[[1L]]$path
    source <- if (method == "chime") 
        dirname(source)
    else source
    quote_matlab <- function(s) paste0("'", gsub("'", "''", normalizePath(s, mustWork = FALSE), fixed = TRUE), 
        "'")
    expression <- paste0("addpath(", quote_matlab(file.path(repo, "scripts", "matlab")), ");copo_external(", 
        quote_matlab(input), ",", quote_matlab(output), ",'", method, "',", quote_matlab(source), ")")
    command <- io_or(data_config$matlab_command, "matlab")
    log <- file.path(work, "matlab.log")
    timeout <- as.numeric(io_or(control$external_timeout, 21600))
    if (!is.finite(timeout) || timeout <= 0) 
        stop("external_timeout must be positive")
    status <- system2(command, c("-singleCompThread", "-batch", shQuote(expression)), stdout = log, stderr = log, 
        timeout = timeout)
    if (!file.exists(paste0(output, "_status.csv"))) {
        message <- if (file.exists(log)) 
            paste(tail(readLines(log, warn = FALSE), 12), collapse = " | ")
        else "No MATLAB log"
        return(benchmark_result(NULL, "unavailable", paste("MATLAB process did not publish a result; exit", 
            status, message)))
    }
    state <- read.csv(paste0(output, "_status.csv"), stringsAsFactors = FALSE)
    if (!state$status[1] %in% c("ok", "nonconverged")) 
        return(benchmark_result(NULL, state$status[1], state$reason[1]))
    labels <- read.csv(paste0(output, "_labels.csv"))$prediction
    if (length(labels) != nrow(Z) || anyNA(labels) || any(!labels %in% seq_len(K))) 
        return(benchmark_result(NULL, "failed", "Invalid labels from MATLAB"))
    fit <- benchmark_result(as.integer(labels), state$status[1], state$reason[1], as.integer(state$iterations[1]))
    fit$external <- list(source_sha256 = lapply(external_source_records(method, data_config), `[[`, "sha256"), 
        MATLAB = state$matlab[1], removed_constant_features = cp_ncol(X) - ncol(Z), driver_sha256 = io_sha256(file.path(repo, 
            "scripts", "matlab", "copo_external.m")))
    fit
}
.reference_external_fit <- external_fit
external_fit <- function(method, X, K, seed, control, data_config, repo) {
    if (method != "chime" || K != 2L || !isTRUE(control$paper_chime)) 
        return(.reference_external_fit(method, X, K, seed, control, data_config, repo))
    source(file.path(repo, "scripts/chime/chime.R"))
    source(file.path(repo, "scripts/chime/trial.R"))
    Z <- copo_dense(X)
    initial <- copo_with_seed(seed, function() stats::kmeans(Z, 2, nstart = 20, iter.max = 100)$cluster)
    work <- tempfile("chime-tuning-")
    dir.create(work)
    on.exit(unlink(work, recursive = TRUE))
    v <- paper_tune(Z, initial, seed, work)
    a <- v$selected$paper_plus_ridge
    fit <- benchmark_result(if (is.null(a$fit)) 
        NULL
    else a$fit$cluster, if (is.null(a$fit)) 
        "failed"
    else "ok", if (is.null(a$fit)) 
        "No valid stabilized CHIME candidate"
    else "Accelerated paper quadratic CHIME, explicitly stabilized; same tuning as centered comparison", 
        10L)
    fit$external <- list(backend_id = "chime-paper-quadratic-stabilized-v1", tuning = v, source_sha256 = setNames(lapply(c("chime.R", 
        "chime_solver.R", "trial.R"), function(f) io_sha256(file.path(repo, "scripts/chime", f))), c("chime.R", 
        "chime_solver.R", "trial.R")))
    fit
}
