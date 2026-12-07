args <- commandArgs(TRUE)
root <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
for (f in c("runtime", "copo", "embedding", "baselines", "scoring", "generators", "selection", "external")) source(file.path(root, 
    "R", paste0(f, ".R")))

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1L)
run <- load_run(args[1], root)
repo <- root
batch <- as.integer(args[2])
runtime <- list(R = R.version.string, BLAS = extSoftVersion()[["BLAS"]], packages = as.data.frame(installed.packages()[, 
    c("Package", "Version")]))
seed_offset <- function(seed, key) {
    value <- as.double(seed)
    for (code in utf8ToInt(as.character(key))) value <- (value * 131 + code)%%2147483646
    as.integer(value + 1)
}
oracle_initial <- function(truth, K, corruption, seed) {
    if (length(unique(truth)) != K) 
        stop("Oracle diagnostic requires K_fit = K_true")
    copo_with_seed(seed, function() {
        z <- as.integer(truth)
        for (k in seq_len(K)) {
            indices <- which(truth == k)
            number <- as.integer(round(length(indices) * corruption))
            if (number > 0L) {
                selected <- indices[sample.int(length(indices), number)]
                alternatives <- setdiff(seq_len(K), k)
                z[selected] <- alternatives[sample.int(length(alternatives), number, replace = TRUE)]
            }
        }
        z
    })
}
embedding_capture <- function(operation) tryCatch(operation(), error = function(e) list(error = conditionMessage(e), 
    U = NULL, scaled = NULL, seconds = 0))
required_baselines <- function(methods, run, K) {
    packages <- unique(unname(c(dd_gmm = "mclust", dd_em = "mclust", hddc = "HDclassif", ambient_em = "mixtools", 
        rp_em = "mclust", rp_ensemble = "mclust")[methods]))
    missing <- packages[!is.na(packages) & !vapply(packages, function(p) {
        if (is.na(p)) 
            TRUE
        else requireNamespace(p, quietly = TRUE)
    }, logical(1))]
    if (identical(run$config$baseline_policy, "require") && length(missing)) 
        stop("Required baseline packages missing: ", paste(missing, collapse = ", "))
    external_preflight(methods, run$config$data, run$config$baseline_policy, K)
}
control_for <- function(study, setting, n) {
    control <- utils::modifyList(io_or(study$control, list()), io_or(setting$control, list()))
    for (key in c("updates", "stopping", "max_updates", "inverse", "embedding_rank")) if (!is.null(setting[[key]])) 
        control[[key]] <- setting[[key]]
    if (is.character(control$updates)) {
        if (!identical(control$updates, "floor(log(n))")) 
            stop("Unknown update-budget expression")
        control$updates <- max(1L, as.integer(floor(log(n))))
    }
    control$updates <- as.integer(io_or(control$updates, max(1L, floor(log(n)))))
    control$keep_history <- TRUE
    control
}
run_unit <- function(task, run) {
    study_index <- which(vapply(run$config$studies, function(s) identical(s$id, task$study_id), logical(1)))
    if (length(study_index) != 1L) 
        stop("Study absent from frozen run configuration")
    study <- run$config$studies[[study_index]]
    setting <- jsonlite::fromJSON(task$setting_json, simplifyVector = FALSE)
    if (!identical(setting$setting_id, task$setting_id)) 
        stop("Setting identity mismatch")
    methods <- as.character(unlist(io_or(setting$methods, study$methods), use.names = FALSE))
    if (!length(methods) || anyDuplicated(methods)) 
        stop("Invalid method set")
    K <- as.integer(io_or(setting$K_fit, setting$K_true))
    required_baselines(methods, run, K)
    generation_seconds <- system.time(data <- generate_study_data(study, setting, task$seed, data_config = run$config$data, 
        profile = run$config$profile))[["elapsed"]]
    if (is.null(data$X) || is.null(data$truth) || cp_nrow(data$X) != length(data$truth)) 
        stop("Generator returned invalid observations/labels")
    n <- length(data$truth)
    control <- control_for(study, setting, n)
    if (any(methods == "cluster_selection")) {
        if (!identical(methods, "cluster_selection")) 
            stop("Selection has its own task schema")
        fit <- run_selection_study(data, setting, seed_offset(task$seed, "selection"), control)
        return(list(schema_version = "copo-task-v1", algorithm_id = COPO_ALGORITHM_ID, task_id = task$task_id, 
            study_id = task$study_id, setting_id = task$setting_id, replicate = task$replicate, seed = task$seed, 
            setting = setting, methods = methods, selection = fit, results = data.frame(), trajectories = data.frame(), 
            fits = list(), data = list(truth = data$truth, n = n, p = cp_ncol(data$X), metadata = data$metadata), 
            runtime = runtime, generation_seconds = generation_seconds))
    }
    rank <- as.integer(io_or(setting$embedding_rank, K))
    embedding_seed <- as.integer(io_or(setting$embedding_seed, seed_offset(task$seed, "embedding")))
    embeddings <- list()
    if (!is.null(data$kernel)) {
        embeddings$dd <- embedding_capture(function() copo_kernel_embedding(data$kernel, rank, "dd"))
        embeddings$svd <- embedding_capture(function() copo_kernel_embedding(data$kernel, rank, "gram"))
    }
    else {
        embeddings$dd <- embedding_capture(function() copo_embedding(data$X, rank, "dd", embedding_seed))
        if (any(methods %in% c("spectral", "svd_spectral", "copo_svd"))) 
            embeddings$svd <- embedding_capture(function() copo_embedding(data$X, rank, "svd", embedding_seed))
    }
    repeats <- as.integer(io_or(setting$initialization_repeats, io_or(control$initialization_repeats, 
        1L)))
    initializer <- io_or(setting$initializer, io_or(setting$initialization, "dd20"))
    if (!initializer %in% c("dd20", "dd1", "oracle")) 
        stop("Unsupported initializer: ", initializer)
    fits <- rows <- trajectory_rows <- list()
    for (attempt in seq_len(repeats)) {
        initial_seed <- seed_offset(task$seed, paste0("initializer-", attempt))
        context <- list(initialization_seed = initial_seed, kernel = data$kernel, external_fit = function(method, 
            X, K, seed, control) external_fit(method, X, K, seed, control, data_config = run$config$data, 
            repo = repo))
        attempt_control <- control
        if (initializer == "dd1") 
            attempt_control$nstart <- 1L
        if (initializer == "oracle") 
            context$initial <- oracle_initial(data$truth, K, as.numeric(io_or(setting$corruption, 0)), 
                initial_seed)
        for (method in methods) {
            method_seed <- seed_offset(task$seed, paste0("fit-", method, "-", attempt))
            method_control <- utils::modifyList(attempt_control, io_or(attempt_control$method_controls[[method]], 
                list()))
            fit <- fit_benchmark(method, data$X, embeddings, K, method_seed, method_control, context)
            if (fit$status == "unavailable" && identical(run$config$baseline_policy, "require")) 
                stop("Required baseline unavailable: ", method, ": ", fit$reason)
            if (method %in% c("copo", "copo_stable", "copo_svd") && !identical(fit$algorithm_id, COPO_ALGORITHM_ID)) 
                stop("Unversioned or obsolete COPO fitter was invoked")
            final <- score_partition(data$truth, fit$cluster)
            last <- io_or(fit$last_cluster, if (length(fit$history)) 
                tail(fit$history, 1L)[[1L]]
            else fit$cluster)
            last_score <- score_partition(data$truth, last)
            initial <- if (method %in% c("copo", "copo_stable", "copo_svd") && length(fit$history)) 
                fit$history[[1L]]
            else NULL
            initial_score <- score_partition(data$truth, initial)
            key <- paste(method, attempt, sep = "/")
            fits[[key]] <- fit
            rows[[length(rows) + 1L]] <- data.frame(task_id = task$task_id, study_id = task$study_id, 
                setting_id = task$setting_id, replicate = task$replicate, initialization = attempt, method = method, 
                algorithm_id = fit$algorithm_id, status = fit$status, reason = io_or(fit$reason, ""), 
                matched_error = final$matched_error, ARI = final$ARI, macro_recall = final$macro_recall, 
                realized_K = final$realized_K, last_recorded_error = last_score$matched_error, initial_error = initial_score$matched_error, 
                iterations = as.integer(io_or(fit$iterations, 0L)), partition_stable = isTRUE(fit$partition_stable), 
                seconds = io_or(fit$seconds, NA_real_), n = n, p = cp_ncol(data$X), K_fit = K, embedding_rank = rank, 
                fit_seed = method_seed, initialization_seed = initial_seed, oracle_initialization = initializer == 
                  "oracle", warnings = paste(io_or(fit$warnings, ""), collapse = "; "), stringsAsFactors = FALSE)
            if (length(fit$history)) 
                for (j in seq_along(fit$history)) {
                  z <- fit$history[[j]]
                  score <- score_partition(data$truth, z)
                  trajectory_rows[[length(trajectory_rows) + 1L]] <- data.frame(task_id = task$task_id, 
                    study_id = task$study_id, setting_id = task$setting_id, replicate = task$replicate, 
                    initialization = attempt, method = method, iteration = j - 1L, matched_error = score$matched_error, 
                    ARI = score$ARI, min_size = min(tabulate(z, nbins = K)), changed_fraction = if (j == 
                      1L) 
                      NA_real_
                    else mean(z != fit$history[[j - 1L]]))
                }
        }
    }
    list(schema_version = "copo-task-v1", algorithm_id = COPO_ALGORITHM_ID, task_id = task$task_id, study_id = task$study_id, 
        setting_id = task$setting_id, replicate = task$replicate, seed = task$seed, setting = setting, 
        methods = methods, results = do.call(rbind, rows), fits = fits, trajectories = if (length(trajectory_rows)) do.call(rbind, 
            trajectory_rows) else data.frame(), data = list(truth = data$truth, n = n, p = cp_ncol(data$X), 
            metadata = data$metadata, coordinates = if (is.matrix(data$X) && ncol(data$X) <= 3L) data$X else NULL, 
            generation_seed = io_or(data$metadata$generation_seed, task$seed)), embeddings = embeddings, 
        runtime = runtime, generation_seconds = generation_seconds)
}
for (index in which(run$tasks$batch_id == batch)) {
    task <- as.list(run$tasks[index, , drop = FALSE])
    path <- file.path(run$run_dir, "checkpoints", sprintf("task-%07d.rds", task$task_id))
    if (file.exists(path)) {
        v <- readRDS(path)
        stopifnot(identical(v$task_id, task$task_id), identical(v$seed, task$seed), identical(v$setting_id, 
            task$setting_id))
        next
    }
    lock <- paste0(path, ".lock")
    if (!dir.create(lock, showWarnings = FALSE)) 
        stop("Task already in progress: ", task$task_id)
    tryCatch({
        v <- run_unit(task, run)
        temp <- paste0(path, ".pending")
        saveRDS(v, temp)
        stopifnot(file.rename(temp, path))
        cat("Completed", task$study_id, task$setting_id, "replicate", task$replicate, "\n")
        flush.console()
    }, finally = unlink(lock, recursive = TRUE))
}
