collection_bind <- function(rows) {
    rows <- Filter(function(x) is.data.frame(x) && nrow(x), rows)
    if (!length(rows)) 
        return(data.frame())
    keys <- unique(unlist(lapply(rows, names), use.names = FALSE))
    rows <- lapply(rows, function(x) {
        for (k in setdiff(keys, names(x))) x[[k]] <- NA
        x[keys]
    })
    do.call(rbind, rows)
}
collection_scalar <- function(x) {
    keys <- names(x)[vapply(x, function(v) !is.list(v) && length(v) == 1L && (is.atomic(v) || is.null(v)), 
        logical(1))]
    x[keys]
}
collection_json_equal <- function(a, b) {
    identical(as.character(jsonlite::toJSON(a, auto_unbox = TRUE, null = "null", na = "null", digits = 16)), 
        as.character(jsonlite::toJSON(b, auto_unbox = TRUE, null = "null", na = "null", digits = 16)))
}
collection_setting <- function(value) {
    info <- collection_scalar(value$setting)
    for (key in c("snr", "rho", "snr_mod", "snr_exc", "orthogonal_variance", "trace_sigma2", "target_snr", 
        "bandwidth")) {
        x <- value$data$metadata[[key]]
        if (!is.null(x) && length(x) == 1L) 
            info[[key]] <- x
    }
    for (key in c("cell_types", "counts", "variances")) if (!is.null(value$setting[[key]])) 
        info[[key]] <- paste(unlist(value$setting[[key]]), collapse = " | ")
    info$n <- value$data$n
    info$p <- value$data$p
    info
}
collection_expected <- function(study, setting) {
    methods <- as.character(unlist(io_or(setting$methods, study$methods), use.names = FALSE))
    control <- utils::modifyList(io_or(study$control, list()), io_or(setting$control, list()))
    repeats <- as.integer(io_or(setting$initialization_repeats, io_or(control$initialization_repeats, 
        1L)))
    if (!length(methods) || anyDuplicated(methods) || !is.finite(repeats) || repeats < 1) 
        stop("Invalid expected method/initialization coverage")
    expand.grid(method = methods, initialization = seq_len(repeats), stringsAsFactors = FALSE)
}
collection_validate <- function(value, task, study, run) {
    for (k in c("study_id", "setting_id")) if (!identical(value[[k]], task[[k]])) 
        stop("Payload ", k, " mismatch")
    if (value$replicate != task$replicate || !identical(value$schema_version, "copo-task-v1")) 
        stop("Payload replicate/schema mismatch")
    setting <- jsonlite::fromJSON(task$setting_json, simplifyVector = FALSE)
    if (!collection_json_equal(value$setting, setting)) 
        stop("Payload scientific settings differ from frozen task")
    methods <- as.character(unlist(io_or(setting$methods, study$methods), use.names = FALSE))
    if (!setequal(methods, value$methods) || length(methods) != length(value$methods)) 
        stop("Payload method set mismatch")
    if (length(value$data$truth) != value$data$n || value$data$n < 1 || value$data$p < 1) 
        stop("Invalid saved data dimensions")
    if (identical(methods, "cluster_selection")) {
        s <- value$selection
        coefficients <- as.numeric(unlist(setting$penalty_coefficients))
        if (!is.list(s) || !is.data.frame(s$selections) || nrow(s$selections) != length(coefficients) || 
            anyDuplicated(s$selections$coefficient) || !setequal(s$selections$coefficient, coefficients)) 
            stop("Selection coefficient coverage mismatch")
        if (identical(s$status, "ok") && (!is.data.frame(s$candidate_costs) || !identical(as.integer(s$candidate_costs$k), 
            seq_len(as.integer(setting$k_max))))) 
            stop("Selection candidate-K coverage mismatch")
        if (identical(s$status, "ok")) {
            costs <- s$candidate_costs
            if (any(!is.finite(costs$cost) | costs$cost < 0)) 
                stop("Invalid saved selection candidate costs")
            if (any(!s$selections$selected_k %in% seq_len(as.integer(setting$k_max)))) 
                stop("Selection outside candidate-K range")
            for (j in seq_len(nrow(s$selections))) {
                sel <- s$selections[j, , drop = FALSE]
                penalty <- sel$coefficient * (log(value$data$n)/log(io_or(setting$n_reference, 300)))^io_or(setting$penalty_exponent, 
                  -0.5)
                if (!isTRUE(all.equal(as.numeric(sel$penalty), penalty, tolerance = 1e-10))) 
                  stop("Selection penalty differs from frozen rule")
                criterion <- costs$cost + penalty * costs$k
                if (sel$selected_k != costs$k[which.min(criterion)]) 
                  stop("Saved selected K differs from saved candidate criterion")
                margin <- sort(criterion)[2L] - min(criterion)
                if (!isTRUE(all.equal(as.numeric(sel$criterion_margin), margin, tolerance = 1e-10))) 
                  stop("Saved selection margin differs from saved criterion")
            }
        }
        return(invisible(TRUE))
    }
    expected <- collection_expected(study, setting)
    r <- value$results
    required <- c("task_id", "study_id", "setting_id", "replicate", "method", "initialization", "algorithm_id", 
        "status", "matched_error", "ARI", "last_recorded_error", "iterations")
    if (!is.data.frame(r) || !all(required %in% names(r)) || nrow(r) != nrow(expected)) 
        stop("Incomplete result method/initialization coverage")
    keys <- paste(r$method, r$initialization, sep = "/")
    wanted <- paste(expected$method, expected$initialization, sep = "/")
    if (anyDuplicated(keys) || anyDuplicated(names(value$fits)) || length(value$fits) != nrow(expected) || 
        !setequal(keys, wanted) || !setequal(names(value$fits), wanted)) 
        stop("Duplicate or missing method/initialization results/fits")
    for (k in c("task_id", "study_id", "setting_id", "replicate")) if (any(r[[k]] != task[[k]])) 
        stop("Result-row task identity mismatch")
    if (any(!r$status %in% c("ok", "failed", "nonconverged", "unavailable", "not_applicable"))) 
        stop("Unknown result status")
    for (j in seq_len(nrow(r))) {
        fit <- value$fits[[keys[j]]]
        if (!identical(fit$status, r$status[j]) || !identical(fit$algorithm_id, r$algorithm_id[j])) 
            stop("Fit/result status or algorithm identity mismatch")
        if (r$method[j] %in% c("copo", "copo_svd", "copo_stable") && !identical(r$algorithm_id[j], COPO_ALGORITHM_ID)) 
            stop("Obsolete COPO algorithm row")
        labels <- fit$cluster
        if (!is.null(labels) && length(labels) != value$data$n) 
            stop("Invalid saved partition length")
        scored <- score_partition(value$data$truth, labels)$matched_error
        if (!isTRUE(all.equal(scored, r$matched_error[j], tolerance = 1e-12))) 
            stop("Saved returned error fails independent rescore")
        last <- io_or(fit$last_cluster, if (length(fit$history)) 
            tail(fit$history, 1L)[[1L]]
        else fit$cluster)
        if (!isTRUE(all.equal(score_partition(value$data$truth, last)$matched_error, r$last_recorded_error[j], 
            tolerance = 1e-12))) 
            stop("Saved last-recorded error fails rescore")
        history <- fit$history
        tr <- value$trajectories
        if (nrow(tr)) 
            tr <- tr[tr$method == r$method[j] & tr$initialization == r$initialization[j], , drop = FALSE]
        if (nrow(tr) != length(history) || (length(history) && !identical(as.integer(tr$iteration), seq_along(history) - 
            1L))) 
            stop("Incomplete or duplicate saved history coverage")
        if (length(history) && any(vapply(history, length, integer(1)) != value$data$n)) 
            stop("Invalid history partition length")
    }
    if (nrow(value$trajectories)) {
        tr <- value$trajectories
        for (k in c("task_id", "study_id", "setting_id", "replicate")) if (any(tr[[k]] != task[[k]])) 
            stop("Trajectory task identity mismatch")
        if (any(!paste(tr$method, tr$initialization, sep = "/") %in% wanted)) 
            stop("Unknown trajectory method/initialization")
        if (any(!is.finite(tr$matched_error) | tr$matched_error < 0 | tr$matched_error > 1)) 
            stop("Invalid recorded trajectory errors")
    }
    invisible(TRUE)
}
collection_interval <- function(x, independent = TRUE, bounds = c(-Inf, Inf)) {
    x <- x[is.finite(x)]
    n <- length(x)
    if (!n) 
        return(c(mean = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_, datasets = 0))
    m <- mean(x)
    se <- if (n > 1L && independent) 
        sd(x)/sqrt(n)
    else NA_real_
    half <- if (is.finite(se)) 
        qt(0.975, n - 1) * se
    else NA_real_
    c(mean = m, se = se, lower = if (is.finite(half)) max(bounds[1], m - half) else NA_real_, upper = if (is.finite(half)) min(bounds[2], 
        m + half) else NA_real_, datasets = n)
}
collection_wilson <- function(successes, n, level = 0.95) {
    if (n < 1) 
        return(c(mean = NA_real_, se = NA_real_, lower = NA_real_, upper = NA_real_, datasets = 0))
    p <- successes/n
    z <- qnorm((1 + level)/2)
    denominator <- 1 + z * z/n
    center <- (p + z * z/(2 * n))/denominator
    radius <- z * sqrt(p * (1 - p)/n + z * z/(4 * n * n))/denominator
    c(mean = p, se = sqrt(p * (1 - p)/n), lower = max(0, center - radius), upper = min(1, center + radius), 
        datasets = n)
}
collection_mean <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
collection_unit <- function(value, study) {
    r <- value$results
    if (!nrow(r)) 
        return(data.frame())
    output <- lapply(unique(r$method), function(method) {
        x <- r[r$method == method, , drop = FALSE]
        z <- data.frame(task_id = value$task_id, study_id = value$study_id, setting_id = value$setting_id, 
            replicate = value$replicate, method = method, attempts = nrow(x), ok = sum(x$status == "ok"), 
            failed = sum(x$status == "failed"), nonconverged = sum(x$status == "nonconverged"), unavailable = sum(x$status == 
                "unavailable"), not_applicable = sum(x$status == "not_applicable"), returned = sum(is.finite(x$matched_error)), 
            last_recorded = sum(is.finite(x$last_recorded_error)), returned_error = collection_mean(x$matched_error), 
            ok_error = collection_mean(x$matched_error[x$status == "ok"]), last_recorded_error = collection_mean(x$last_recorded_error), 
            ARI = collection_mean(x$ARI), macro_recall = collection_mean(x$macro_recall), minority_recall = collection_mean(x$minority_recall), 
            initial_error = collection_mean(x$initial_error), seconds = collection_mean(x$seconds), iterations = collection_mean(x$iterations), 
            exact_recovery = mean(x$status == "ok" & is.finite(x$matched_error) & ifelse(is.finite(x$matched_error), 
                x$matched_error == 0, FALSE)), completion_rate = mean(x$status == "ok"), returned_rate = mean(is.finite(x$matched_error)), 
            stringsAsFactors = FALSE)
        for (k in names(collection_setting(value))) if (!k %in% names(z)) 
            z[[k]] <- collection_setting(value)[[k]]
        z$uncertainty_type <- if (study$family == "single_cell") 
            if (identical(value$setting$cell_selection, "full") || identical(value$setting$cell_selection, 
                "first")) 
                "optimizer-only on one fixed biological dataset; no biological confidence interval"
            else "conditional repeated subsampling of one biological dataset"
        else "independent simulated datasets; nested starts averaged within dataset"
        z
    })
    collection_bind(output)
}
collection_summary <- function(units) {
    if (!nrow(units)) 
        return(data.frame())
    index <- split(seq_len(nrow(units)), paste(units$study_id, units$setting_id, units$method, sep = "\r"))
    metrics <- c("returned_error", "ok_error", "last_recorded_error", "ARI", "macro_recall", "minority_recall", 
        "initial_error", "seconds", "iterations", "exact_recovery", "completion_rate", "returned_rate")
    collection_bind(lapply(index, function(ids) {
        x <- units[ids, , drop = FALSE]
        z <- x[1, , drop = FALSE]
        for (k in c("task_id", "replicate", metrics)) z[[k]] <- NULL
        for (k in c("attempts", "ok", "failed", "nonconverged", "unavailable", "not_applicable", "returned", 
            "last_recorded")) z[[k]] <- sum(x[[k]])
        z$data_units <- nrow(x)
        independent <- !grepl("optimizer-only", x$uncertainty_type[1], fixed = TRUE)
        for (metric in metrics) {
            bounds <- if (metric %in% c("ARI")) 
                c(-1, 1)
            else if (metric %in% c("seconds", "iterations")) 
                c(0, Inf)
            else c(0, 1)
            binomial <- independent && all(x$attempts == 1L) && metric %in% c("exact_recovery", "completion_rate", 
                "returned_rate")
            ci <- if (binomial) 
                collection_wilson(sum(x[[metric]]), nrow(x))
            else collection_interval(x[[metric]], independent, bounds)
            z[[paste0(metric, "_interval_method")]] <- if (binomial) 
                "Wilson binomial"
            else if (independent) 
                "Student t across independent dataset means"
            else "No biological interval for fixed-data optimizer repetitions"
            for (k in names(ci)) z[[paste(metric, k, sep = "_")]] <- ci[[k]]
        }
        z
    }))
}
collection_iteration_unit <- function(value, study) {
    if (!identical(study$family, "r3") || !nrow(value$trajectories)) 
        return(data.frame())
    rows <- list()
    grid <- 0:as.integer(io_or(value$setting$max_updates, 200L))
    r <- value$results
    for (method in intersect(unique(r$method), c("copo", "copo_stable", "copo_svd", "hard_qda", "hard_em"))) {
        x <- r[r$method == method, , drop = FALSE]
        m <- matrix(NA_real_, nrow(x), length(grid))
        stable <- failure <- cycle <- cap <- matrix(0, nrow(x), length(grid))
        for (i in seq_len(nrow(x))) {
            f <- value$fits[[paste(method, x$initialization[i], sep = "/")]]
            tr <- value$trajectories[value$trajectories$method == method & value$trajectories$initialization == 
                x$initialization[i], , drop = FALSE]
            if (nrow(tr)) 
                for (j in seq_along(grid)) {
                  idx <- which(tr$iteration <= grid[j] & is.finite(tr$matched_error))
                  if (length(idx)) 
                    m[i, j] <- tail(tr$matched_error[idx], 1L)
                }
            unchanged_event <- grepl("unchanged labels", io_or(f$reason, ""), ignore.case = TRUE) && 
                length(f$history) >= 2L && identical(tail(f$history, 2L)[[1L]], tail(f$history, 1L)[[1L]])
            if (identical(f$status, "ok") && ((isTRUE(f$partition_stable) && identical(f$stopping, "stable")) || 
                unchanged_event)) 
                stable[i, ] <- as.numeric(grid >= f$iterations)
            if (identical(f$status, "failed")) 
                failure[i, ] <- as.numeric(grid >= io_or(f$failed_update, as.integer(io_or(f$iterations, 
                  0L)) + 1L))
            if (identical(f$status, "nonconverged") && grepl("cycle", io_or(f$reason, ""), ignore.case = TRUE)) 
                cycle[i, ] <- as.numeric(grid >= f$iterations)
            if (identical(f$status, "nonconverged") && grepl("cap", io_or(f$reason, ""), ignore.case = TRUE)) 
                cap[i, ] <- as.numeric(grid >= f$iterations)
        }
        z <- data.frame(task_id = value$task_id, study_id = value$study_id, setting_id = value$setting_id, 
            replicate = value$replicate, method = method, iteration = grid, attempts = nrow(x), available = colSums(is.finite(m)), 
            last_available_error = apply(m, 2, collection_mean), stable_fraction = colMeans(stable), 
            failed_fraction = colMeans(failure), cycle_fraction = colMeans(cycle), cap_fraction = colMeans(cap))
        for (k in names(collection_setting(value))) if (!k %in% names(z)) 
            z[[k]] <- collection_setting(value)[[k]]
        rows[[length(rows) + 1L]] <- z
    }
    collection_bind(rows)
}
collection_iteration_summary <- function(units) {
    if (!nrow(units)) 
        return(data.frame())
    groups <- split(seq_len(nrow(units)), paste(units$study_id, units$setting_id, units$method, units$iteration, 
        sep = "\r"))
    collection_bind(lapply(groups, function(ids) {
        x <- units[ids, , drop = FALSE]
        z <- x[1, , drop = FALSE]
        z$task_id <- z$replicate <- NULL
        z$attempts <- sum(x$attempts)
        z$available <- sum(x$available)
        for (metric in c("last_available_error", "stable_fraction", "failed_fraction", "cycle_fraction", 
            "cap_fraction")) {
            ci <- collection_interval(x[[metric]], TRUE, c(0, 1))
            for (k in names(ci)) z[[paste(metric, k, sep = "_")]] <- ci[k]
            z[[metric]] <- NULL
        }
        z
    }))
}
collection_append <- function(value, path, columns = NULL) {
    if (!is.data.frame(value) || !nrow(value)) 
        return(invisible(NULL))
    if (!is.null(columns)) {
        for (k in setdiff(columns, names(value))) value[[k]] <- NA
        value <- value[columns]
    }
    exists <- file.exists(path)
    suppressWarnings(write.table(value, path, sep = ",", row.names = FALSE, col.names = !exists, append = exists, 
        na = "", qmethod = "double"))
}
collection_save_csv <- function(x, path) {
    if (ncol(x)) 
        write.csv(x, path, row.names = FALSE, na = "")
    else writeLines("", path)
}
jrssb_methods <- list(colors = c(kmeans = "#222222", spectral = "#0072B2", svd_spectral = "#0072B2", 
    dd_spectral = "#666666", copo = "#D55E00", copo_stable = "#AA3377", copo_svd = "#E69F00", dd_gmm = "#7B3294", 
    dd_em = "#7B3294", soft_em = "#7B3294", hard_em = "#9970AB", hard_qda = "#CC6677", reg_projected_gmm = "#882255", 
    hddc = "#009E73", rp_em = "#56B4E9", rp_ensemble = "#B8860B", normalized_spectral = "#009E73", ifpca = "#E69F00", 
    chime = "#CC79A7", ambient_em = "#44AA99"), shapes = c(kmeans = 0, spectral = 1, svd_spectral = 1, 
    dd_spectral = 4, copo = 16, copo_stable = 17, copo_svd = 8, dd_gmm = 2, dd_em = 2, soft_em = 2, hard_em = 6, 
    hard_qda = 5, reg_projected_gmm = 3, hddc = 15, rp_em = 5, rp_ensemble = 18, normalized_spectral = 17, 
    ifpca = 3, chime = 7, ambient_em = 2), linetypes = c(kmeans = "dotted", spectral = "dotdash", svd_spectral = "dotdash", 
    dd_spectral = "dashed", copo = "solid", copo_stable = "longdash", copo_svd = "dotted", dd_gmm = "twodash", 
    dd_em = "twodash", soft_em = "solid", hard_em = "dashed", hard_qda = "longdash", reg_projected_gmm = "dotted", 
    hddc = "dotdash", rp_em = "dotted", rp_ensemble = "longdash", normalized_spectral = "longdash", ifpca = "dotted", 
    chime = "longdash", ambient_em = "twodash"), linewidths = c(kmeans = 0.65, spectral = 0.7, svd_spectral = 0.7, 
    dd_spectral = 0.7, copo = 0.95, copo_stable = 0.8, copo_svd = 0.7, dd_gmm = 0.75, dd_em = 0.75, soft_em = 0.75, 
    hard_em = 0.7, hard_qda = 0.7, reg_projected_gmm = 0.7, hddc = 0.7, rp_em = 0.65, rp_ensemble = 0.7, 
    normalized_spectral = 0.7, ifpca = 0.65, chime = 0.7, ambient_em = 0.75))
collection_labels <- c(kmeans = "K-means", spectral = "SVD spectral", svd_spectral = "SVD spectral", 
    dd_spectral = "DD spectral", copo = "COPO", copo_stable = "COPO (until stable)", copo_svd = "COPO (SVD)", 
    dd_gmm = "DD+EM", dd_em = "DD+EM", reg_projected_gmm = "Regularized projected GMM", hddc = "HDDC", 
    rp_em = "RP+EM", rp_ensemble = "RP ensemble", normalized_spectral = "Normalized spectral", ifpca = "IF-PCA", 
    chime = "CHIME", ambient_em = "EM", hard_qda = "Hard QDA", hard_em = "Hard EM", soft_em = "Soft EM")
collection_colors <- jrssb_methods$colors
collection_label <- function(x) {
    z <- unname(collection_labels[x])
    z[is.na(z)] <- x[is.na(z)]
    z
}
collection_color <- function(x) {
    z <- unname(collection_colors[x])
    z[is.na(z)] <- "#333333"
    z
}
jrssb_require <- function() {
    for (p in c("ggplot2", "patchwork", "scales")) if (!requireNamespace(p, quietly = TRUE)) 
        stop("Publication graphics require ", p, ". Restore the updated dependency profile before collection.")
    if (!isTRUE(capabilities("cairo"))) 
        stop("Publication graphics require an R build with Cairo support.")
    invisible(TRUE)
}
theme_jrssb <- function(base_size = 9, base_family = "Helvetica") {
    jrssb_require()
    pt <- 72.27/25.4
    ggplot2::theme_classic(base_size = base_size, base_family = base_family) + ggplot2::theme(panel.background = ggplot2::element_rect(fill = "white", 
        colour = NA), panel.border = ggplot2::element_rect(fill = NA, colour = "#CCCCCC", linewidth = 0.4/pt), 
        axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_line(colour = "#333333", 
            linewidth = 0.5/pt), axis.ticks.length = grid::unit(0.12, "cm"), panel.grid.major = ggplot2::element_line(colour = "#EEEEEE", 
            linewidth = 0.35/pt), panel.grid.minor = ggplot2::element_blank(), strip.background = ggplot2::element_blank(), 
        strip.text = ggplot2::element_text(size = 9, face = "bold", colour = "#222222", margin = ggplot2::margin(t = 2, 
            b = 4)), axis.title = ggplot2::element_text(size = 9, colour = "#111111"), axis.text = ggplot2::element_text(size = 8.5, 
            colour = "#333333"), plot.title = ggplot2::element_text(size = 9, face = "bold"), plot.subtitle = ggplot2::element_text(size = 8.5), 
        legend.position = "bottom", legend.title = ggplot2::element_blank(), legend.background = ggplot2::element_blank(), 
        legend.key = ggplot2::element_blank(), legend.key.width = grid::unit(1.3, "lines"), legend.key.height = grid::unit(0.9, 
            "lines"), legend.text = ggplot2::element_text(size = 8.5), legend.margin = ggplot2::margin(t = 2), 
        legend.box.spacing = grid::unit(2, "pt"), panel.spacing = grid::unit(0.9, "lines"), plot.margin = ggplot2::margin(4, 
            5, 4, 4))
}
jrssb_strip_expr <- function(x) {
    vapply(as.character(x), function(v) {
        if (grepl("^(Delta|sqrt\\(R\\)|rho|[Knp]|p/n)\\s*==", v)) 
            return(v)
        if (grepl("^Delta = ", v)) 
            return(sub("^Delta = ", "Delta==", v))
        encodeString(v, quote = "\"")
    }, character(1))
}
jrssb_labeller <- function() {
    ggplot2::as_labeller(jrssb_strip_expr, default = ggplot2::label_parsed)
}
jrssb_order <- function(methods) {
    preferred <- c("kmeans", "spectral", "svd_spectral", "dd_spectral", "copo", "copo_stable", "dd_gmm", 
        "dd_em", "soft_em", "hard_em", "hddc", "rp_em", "rp_ensemble")
    unique(c(intersect(preferred, methods), setdiff(methods, preferred)))
}
jrssb_style <- function(methods) {
    methods <- jrssb_order(as.character(methods))
    out <- jrssb_methods
    unknown <- setdiff(methods, names(out$colors))
    for (i in seq_along(unknown)) {
        k <- unknown[i]
        out$colors[k] <- c("#222222", "#0072B2", "#009E73", "#AA3377")[(i - 1L)%%4 + 1L]
        out$shapes[k] <- c(0, 1, 2, 5)[(i - 1L)%%4 + 1L]
        out$linetypes[k] <- c("solid", "dashed", "dotdash", "longdash")[(i - 1L)%%4 + 1L]
        out$linewidths[k] <- 0.7
    }
    out
}
jrssb_scales <- function(methods, labels = NULL) {
    methods <- jrssb_order(as.character(methods))
    style <- jrssb_style(methods)
    if (is.null(labels)) 
        labels <- collection_label(methods)
    else if (!is.null(names(labels))) 
        labels <- unname(labels[methods])
    list(ggplot2::scale_colour_manual(values = style$colors, breaks = methods, labels = labels, name = NULL), 
        ggplot2::scale_shape_manual(values = style$shapes, breaks = methods, labels = labels, name = NULL), 
        ggplot2::scale_linetype_manual(values = style$linetypes, breaks = methods, labels = labels, name = NULL), 
        ggplot2::scale_linewidth_manual(values = style$linewidths, guide = "none"), ggplot2::scale_fill_manual(values = style$colors, 
            guide = "none"))
}
jrssb_line <- function(data, x, metric, xlab = NULL, ylab = NULL, percent = TRUE, facets = NULL, ncol = NULL, 
    xscale = "", ylim = NULL, xbreaks = NULL, xlabels = NULL, uncertainty = "auto", marker_x = NULL, 
    labels = NULL, true_k = NULL, completion = FALSE) {
    jrssb_require()
    d <- data
    stopifnot(x %in% names(d), paste0(metric, "_mean") %in% names(d))
    d$.x <- d[[x]]
    d$.mean <- as.numeric(d[[paste0(metric, "_mean")]])
    d$.lower <- if (paste0(metric, "_lower") %in% names(d)) 
        as.numeric(d[[paste0(metric, "_lower")]])
    else NA_real_
    d$.upper <- if (paste0(metric, "_upper") %in% names(d)) 
        as.numeric(d[[paste0(metric, "_upper")]])
    else NA_real_
    methods <- jrssb_order(unique(as.character(d$method)))
    d$method <- factor(d$method, levels = methods)
    d <- d[order(d$method, d$.x), , drop = FALSE]
    npoints <- max(table(d$method), 1L)
    if (identical(uncertainty, "auto")) 
        uncertainty <- if (length(unique(d$.x)) <= 8L) 
            "bars"
        else "ribbon"
    g <- ggplot2::ggplot(d, ggplot2::aes(x = .x, y = .mean, colour = method, group = method))
    if (!is.null(true_k)) 
        g <- g + ggplot2::geom_vline(xintercept = true_k, colour = "#999999", linetype = "dashed", linewidth = 0.35)
    draw_order <- c(setdiff(methods, "copo"), intersect(methods, "copo"))
    if (uncertainty == "ribbon") 
        for (method in draw_order) {
            z <- d[d$method == method, , drop = FALSE]
            z <- z[is.finite(z$.lower) & is.finite(z$.upper), , drop = FALSE]
            if (nrow(z)) 
                g <- g + ggplot2::geom_ribbon(data = z, ggplot2::aes(x = .x, ymin = .lower, ymax = .upper, 
                  fill = method, group = method), inherit.aes = FALSE, alpha = 0.14, colour = NA, show.legend = FALSE)
        }
    for (method in draw_order) {
        z <- d[d$method == method, , drop = FALSE]
        if (uncertainty == "bars") {
            intervals <- z[is.finite(z$.lower) & is.finite(z$.upper), , drop = FALSE]
            if (nrow(intervals)) 
                g <- g + ggplot2::geom_errorbar(data = intervals, ggplot2::aes(ymin = .lower, ymax = .upper), 
                  width = 0, linewidth = 0.45, alpha = 0.8, na.rm = TRUE, show.legend = FALSE)
        }
        g <- g + ggplot2::geom_line(data = z, ggplot2::aes(linetype = method, linewidth = method), na.rm = TRUE)
        shown <- z
        if (!is.null(marker_x)) 
            shown <- shown[vapply(shown$.x, function(v) any(abs(v - marker_x) < 1e-09), logical(1)), 
                , drop = FALSE]
        if (nrow(shown)) 
            g <- g + ggplot2::geom_point(data = shown, ggplot2::aes(shape = method), size = if (method == 
                "copo") 
                2
            else 1.75, stroke = 0.5, na.rm = TRUE)
    }
    g <- g + jrssb_scales(methods, labels) + ggplot2::labs(x = xlab, y = ylab) + theme_jrssb() + ggplot2::guides(colour = ggplot2::guide_legend(nrow = ceiling(length(methods)/4), 
        byrow = TRUE), shape = ggplot2::guide_legend(nrow = ceiling(length(methods)/4), byrow = TRUE), 
        linetype = ggplot2::guide_legend(nrow = ceiling(length(methods)/4), byrow = TRUE))
    if (!is.null(facets) && length(facets)) 
        g <- g + ggplot2::facet_wrap(facets, ncol = ncol, labeller = jrssb_labeller())
    if (is.null(ylim) && completion) 
        ylim <- c(0, 1.02)
    if (percent) 
        g <- g + ggplot2::scale_y_continuous(labels = scales::label_percent(), limits = ylim, breaks = if (completion) 
            c(0, 0.5, 1)
        else ggplot2::waiver(), expand = ggplot2::expansion(mult = c(0.04, 0.06)))
    else if (!is.null(ylim)) 
        g <- g + ggplot2::scale_y_continuous(limits = ylim)
    if (xscale %in% c("log2", "log10")) 
        g <- g + ggplot2::scale_x_continuous(trans = xscale, breaks = if (is.null(xbreaks)) 
            sort(unique(d$.x))
        else xbreaks)
    else if (xscale == "log1p") 
        g <- g + ggplot2::scale_x_continuous(trans = "log1p", breaks = xbreaks, labels = xlabels)
    else if (!is.null(xbreaks)) 
        g <- g + ggplot2::scale_x_continuous(breaks = xbreaks, labels = if (is.null(xlabels)) 
            ggplot2::waiver()
        else xlabels)
    g
}
jrssb_save <- function(path, plot, width = 6.2, height = 3.2) {
    jrssb_require()
    if (!isTRUE(all.equal(width, 6.2)) && !isTRUE(all.equal(width, 3))) 
        stop("Use final print widths 6.2 or 3.0 inches.")
    if (width == 3 && inherits(plot, "ggplot") && "method" %in% names(plot$data)) {
        rows <- ceiling(length(unique(plot$data$method))/2)
        plot <- plot + ggplot2::guides(colour = ggplot2::guide_legend(nrow = rows, byrow = TRUE), shape = ggplot2::guide_legend(nrow = rows, 
            byrow = TRUE), linetype = ggplot2::guide_legend(nrow = rows, byrow = TRUE))
    }
    collection_device(path, function() plot, width, height)
    invisible(plot)
}
collection_device <- function(path, draw, width = 6.2, height = 3.2) {
    jrssb_require()
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    render <- function() {
        result <- draw()
        if (inherits(result, c("ggplot", "patchwork"))) 
            print(result)
        invisible(NULL)
    }
    before <- grDevices::dev.cur()
    withCallingHandlers(grDevices::cairo_pdf(paste0(path, ".pdf"), width = width, height = height, family = "Helvetica", 
        pointsize = 9, bg = "white", fallback_resolution = 300), warning = function(w) stop("Cairo PDF export failed: ", 
        conditionMessage(w)))
    if (grDevices::dev.cur() == before || !identical(names(grDevices::dev.cur()), "cairo_pdf")) 
        stop("Cairo did not open a PDF device; export aborted.")
    tryCatch(render(), finally = grDevices::dev.off())
    withCallingHandlers(grDevices::png(paste0(path, ".png"), width = width, height = height, units = "in", 
        res = 300, type = "cairo", bg = "white"), warning = function(w) stop("Cairo PNG export failed: ", 
        conditionMessage(w)))
    tryCatch(render(), finally = grDevices::dev.off())
    invisible(NULL)
}
collection_facets <- function(data, fields) {
    fields <- fields[fields %in% names(data)]
    fields <- fields[vapply(data[fields], function(x) length(unique(x[!is.na(x)])) > 1L, logical(1))]
    if (!length(fields)) 
        return(rep("", nrow(data)))
    mapped <- c(delta = "Delta", sd_ratio = "sqrt(R)", p_over_n = "p/n", n = "n", p = "p", K_true = "K", 
        K_fit = "hat(K)", h = "h", eta = "eta")
    vapply(seq_len(nrow(data)), function(i) paste(vapply(fields, function(k) {
        v <- as.character(data[[k]][i])
        if (k %in% names(mapped) && !is.na(suppressWarnings(as.numeric(v)))) 
            paste0(mapped[[k]], "==", v)
        else encodeString(if (k == "covariance") 
            switch(v, isotropic = "Isotropic", shape = "Opposite shapes", volume = "Unequal volumes", 
                v)
        else paste(gsub("_", " ", k), v, sep = ": "), quote = "\"")
    }, character(1)), collapse = "*\", \"*"), character(1))
}
collection_filter <- function(d, filter) {
    if (is.null(filter)) 
        return(d)
    for (k in names(filter)) {
        if (k == "blocks_contains") {
            if ("blocks" %in% names(d)) 
                d <- d[grepl(filter[[k]], d$blocks, fixed = TRUE), , drop = FALSE]
        }
        else if (k %in% names(d)) 
            d <- d[!is.na(d[[k]]) & d[[k]] %in% unlist(filter[[k]]), , drop = FALSE]
    }
    d
}
collection_xlab <- function(x) {
    switch(x, delta = expression(Delta), sd_ratio = expression(sqrt(R)), p_over_n = expression(p/n), 
        n = expression(n), p = expression(p), J = expression(J), K_true = expression(K), K_fit = expression(hat(K)), 
        noise = "Coordinate noise SD", minority_proportion = "Minority proportion", cap_index = "Per-type size cap", 
        gsub("_", " ", x))
}
collection_metric_label <- function(metric) {
    switch(metric, returned_error = "Misclustering rate", last_recorded_error = "Last-recorded error", 
        ARI = "Adjusted Rand index", macro_recall = "Macro recall", minority_recall = "Minority recall", 
        completion_rate = "Completed", exact_recovery = "Exact recovery", accuracy = "Clustering accuracy", 
        seconds = "Elapsed seconds", gsub("_", " ", metric))
}
collection_line_panel <- function(d, x, metric, ylab, xlab = NULL, xscale = "", ylim = NULL, xlabels = NULL) {
    if (!is.numeric(d[[x]])) {
        values <- unique(as.character(d[[x]]))
        d[[x]] <- match(d[[x]], values)
        if (is.null(xlabels)) 
            xlabels <- values
    }
    at <- if (!is.null(xlabels)) 
        sort(unique(d[[x]]))
    else NULL
    shown <- if (!is.null(xlabels)) 
        if (all(at >= 1 & at <= length(xlabels) & at == floor(at))) 
            xlabels[at]
        else xlabels[seq_along(at)]
    else NULL
    g <- jrssb_line(d, x, metric, xlab = if (is.null(xlab)) 
        collection_xlab(x)
    else xlab, ylab = ylab, percent = !metric %in% c("ARI", "seconds", "iterations"), xscale = xscale, 
        ylim = ylim, xbreaks = at, xlabels = shown, completion = metric == "completion_rate", true_k = if (x == 
            "K_fit" && "K_true" %in% names(d) && length(unique(d$K_true)) == 1) 
            d$K_true[1]
        else NULL)
    if (x == "cap_index" && length(unique(d[[x]])) > 8) 
        g <- g + ggplot2::guides(x = ggplot2::guide_axis(angle = 45))
    g
}
collection_line_plot <- function(d, study, path, metric = "returned_error", x = NULL, facets = NULL, 
    filter = NULL) {
    d <- collection_filter(d, filter)
    d <- d[!d$method %in% c("copo_svd", "reg_projected_gmm"), , drop = FALSE]
    if (!nrow(d)) 
        return(invisible(NULL))
    spec <- study$plot
    if (is.null(x)) 
        x <- spec$x
    if (!x %in% names(d)) 
        x <- "setting_id"
    if (is.null(facets)) 
        facets <- unlist(spec$facets)
    d$facet_label <- collection_facets(d, facets)
    groups <- unique(d$facet_label)
    chunks <- split(groups, ceiling(seq_along(groups)/6))
    for (page in seq_along(chunks)) {
        z <- d[d$facet_label %in% chunks[[page]], , drop = FALSE]
        g <- collection_line_panel(z, x, metric, collection_metric_label(metric), xscale = io_or(spec$x_scale, 
            ""), xlabels = if (x == "cap_index") 
            unlist(spec$x_labels)
        else NULL)
        count <- length(chunks[[page]])
        if (count > 1L) 
            g <- g + ggplot2::facet_wrap(~facet_label, ncol = min(2, count), labeller = ggplot2::label_parsed)
        jrssb_save(if (length(chunks) > 1) 
            paste0(path, "-", page)
        else path, g, height = if (count > 1) 
            2.1 * ceiling(count/2) + 0.6
        else 3.2)
    }
}
collection_phase_panel <- function(d, metric, title = NULL, limit = NULL, rhos = c(0.75, 1, 1.25), methods = TRUE) {
    jrssb_require()
    d$.value <- d[[paste0(metric, "_mean")]]
    error <- metric %in% c("returned_error", "last_recorded_error")
    if (is.null(limit)) 
        limit <- if (error) 
            max(0.01, ceiling(max(d$.value, 0, na.rm = TRUE) * 100)/100)
        else 1
    xs <- range(d$x)
    ys <- range(d$y)
    lines <- do.call(rbind, lapply(rhos, function(r) {
        s <- 1/r^2
        a <- max(xs[1], s - ys[2])
        b <- min(xs[2], s - ys[1])
        if (b <= a) 
            return(NULL)
        data.frame(x = a, y = s - a, xend = b, yend = s - b, lx = a + 0.55 * (b - a), ly = s - a - 0.55 * 
            (b - a), label = paste0("rho==", r))
    }))
    g <- ggplot2::ggplot(d, ggplot2::aes(x = x, y = y, fill = .value)) + ggplot2::geom_tile() + ggplot2::geom_abline(slope = 1, 
        intercept = 0, linetype = "dashed", colour = "#BBBBBB", linewidth = 0.3) + ggplot2::scale_fill_viridis_c(limits = c(0, 
        limit), direction = if (error) 
        -1
    else 1, na.value = "#EEEEEE", name = if (is.null(title)) 
        collection_metric_label(metric)
    else title, labels = scales::label_percent(), guide = ggplot2::guide_colourbar(title.position = "top", 
        barwidth = grid::unit(1.5, "in"), barheight = grid::unit(0.09, "in"))) + ggplot2::labs(x = expression(italic(x)), 
        y = expression(italic(y))) + ggplot2::coord_equal(expand = FALSE) + theme_jrssb() + ggplot2::theme(legend.title = ggplot2::element_text(size = 9), 
        legend.box = "horizontal")
    if (!is.null(lines) && nrow(lines)) 
        g <- g + ggplot2::geom_segment(data = lines, ggplot2::aes(x = x, y = y, xend = xend, yend = yend), 
            inherit.aes = FALSE, colour = "white", linewidth = 0.4) + ggplot2::geom_label(data = lines, 
            ggplot2::aes(x = lx, y = ly, label = label), inherit.aes = FALSE, parse = TRUE, angle = -45, 
            size = 8.5/(72.27/25.4), family = "Helvetica", label.size = 0, label.padding = grid::unit(0.07, 
                "lines"), fill = "#FFFFFF99", colour = "#444444")
    if (methods) {
        dmethod <- setNames(collection_label(unique(d$method)), unique(d$method))
        g <- g + ggplot2::facet_wrap(~method, ncol = 2, labeller = ggplot2::as_labeller(dmethod))
    }
    g
}
collection_heatmaps <- function(d, study, path) {
    d <- d[!d$method %in% c("copo_svd", "reg_projected_gmm"), , drop = FALSE]
    for (metric in c("returned_error", "completion_rate", "last_recorded_error", "exact_recovery")) {
        g <- collection_phase_panel(d, metric, rhos = unlist(io_or(study$plot$rho_contours, c(0.75, 1, 
            1.25))))
        jrssb_save(paste0(path, "-", metric), g, height = 2.2 * ceiling(length(unique(d$method))/2) + 
            0.6)
    }
}
collection_iteration_figure <- function(z) {
    ticks <- c(0, 1, 2, 5, 10, 20, 50, 100, 200)
    ticks <- ticks[ticks <= max(z$iteration)]
    common <- list(data = z, x = "iteration", xlab = "Update", xscale = "log1p", xbreaks = ticks, xlabels = ticks, 
        uncertainty = "ribbon", marker_x = ticks)
    a <- do.call(jrssb_line, c(common, list(metric = "stable_fraction", ylab = "Stable-partition fraction", 
        ylim = c(0, 1.02))))
    b <- do.call(jrssb_line, c(common, list(metric = "last_available_error", ylab = "Current partition error")))
    a <- a + ggplot2::geom_vline(xintercept = 5, colour = "#999999", linetype = "dashed", linewidth = 0.3)
    b <- b + ggplot2::geom_vline(xintercept = 5, colour = "#999999", linetype = "dashed", linewidth = 0.3)
    (a + b) + patchwork::plot_layout(guides = "collect") & ggplot2::theme(legend.position = "bottom")
}
collection_iteration_plot <- function(d, study, path) {
    if (!nrow(d)) 
        return(invisible(NULL))
    d <- d[!d$method %in% c("copo_svd", "reg_projected_gmm"), , drop = FALSE]
    for (setting in unique(d$setting_id)) jrssb_save(paste0(path, "-", setting), collection_iteration_figure(d[d$setting_id == 
        setting, , drop = FALSE]), height = 3.2)
}
collection_scatter <- function(value, path, embedding = FALSE) {
    coordinates <- if (embedding) 
        value$embeddings$dd$U
    else value$data$coordinates
    if (is.null(coordinates) || ncol(coordinates) < 2) 
        return(invisible(NULL))
    methods <- setdiff(value$methods, c("copo_svd", "reg_projected_gmm"))
    rows <- list()
    boundaries <- list()
    for (method in c("truth", methods)) {
        fit <- if (method == "truth") 
            NULL
        else value$fits[[paste(method, 1, sep = "/")]]
        labels <- if (method == "truth") 
            value$data$truth
        else io_or(fit$cluster, fit$last_cluster)
        if (is.null(labels)) 
            next
        shown <- if (method == "truth") 
            as.character(labels)
        else match_display_labels(value$data$truth, labels)
        panel <- if (method == "truth") 
            "True labels"
        else collection_label(method)
        rows[[method]] <- data.frame(x = coordinates[, 1], y = coordinates[, 2], type = as.character(shown), 
            wrong = shown != as.character(value$data$truth), panel = panel)
        if (embedding && method %in% c("copo", "copo_stable", "hard_qda") && ncol(coordinates) == 2L) {
            parameters <- if (length(fit$states) >= 2L) 
                fit$states[[length(fit$states) - 1L]]$parameters
            else fit$parameters
            if (is.list(parameters) && is.matrix(parameters$means) && nrow(parameters$means) == 2L) {
                xs <- seq(min(coordinates[, 1]), max(coordinates[, 1]), length.out = 120)
                ys <- seq(min(coordinates[, 2]), max(coordinates[, 2]), length.out = 120)
                grid <- as.matrix(expand.grid(xs, ys))
                cost <- copo_costs(grid, parameters)
                curves <- contourLines(xs, ys, matrix(cost[, 2] - cost[, 1], length(xs)), levels = 0)
                if (length(curves)) 
                  boundaries[[method]] <- do.call(rbind, lapply(seq_along(curves), function(j) data.frame(x = curves[[j]]$x, 
                    y = curves[[j]]$y, piece = j, panel = panel)))
            }
        }
    }
    z <- collection_bind(rows)
    if (!nrow(z)) 
        return(invisible(NULL))
    z$panel <- factor(z$panel, levels = unique(z$panel))
    g <- ggplot2::ggplot(z, ggplot2::aes(x, y, colour = type)) + ggplot2::geom_point(size = 0.65, alpha = 0.75) + 
        ggplot2::geom_point(data = z[z$wrong, ], shape = 1, colour = "#222222", size = 1, stroke = 0.3) + 
        ggplot2::facet_wrap(~panel, ncol = min(3, length(unique(z$panel)))) + ggplot2::coord_equal() + 
        ggplot2::scale_colour_manual(values = c("#0072B2", "#E69F00", "#009E73", "#AA3377", "#D55E00")) + 
        ggplot2::scale_x_continuous(n.breaks = 3) + ggplot2::scale_y_continuous(n.breaks = 3) + ggplot2::labs(x = if (embedding) 
        expression(U[1])
    else "Coordinate 1", y = if (embedding) 
        expression(U[2])
    else "Coordinate 2", colour = NULL) + theme_jrssb()
    if (length(boundaries)) 
        g <- g + ggplot2::geom_path(data = collection_bind(boundaries), ggplot2::aes(x, y, group = interaction(panel, 
            piece)), inherit.aes = FALSE, linetype = "dashed", colour = "#333333", linewidth = 0.4)
    jrssb_save(path, g, height = 1.8 * ceiling(length(unique(z$panel))/3) + 0.5)
}
collection_selection_summary <- function(rows) {
    if (!nrow(rows)) 
        return(data.frame())
    groups <- split(seq_len(nrow(rows)), paste(rows$study_id, rows$setting_id, rows$coefficient, sep = "\r"))
    collection_bind(lapply(groups, function(ids) {
        x <- rows[ids, , drop = FALSE]
        z <- x[1, , drop = FALSE]
        for (k in c("task_id", "replicate", "seed", "selected_k", "penalty", "criterion_margin", "status", 
            "reason")) z[[k]] <- NULL
        z$attempts <- nrow(x)
        z$ok <- sum(x$status == "ok")
        z$failed <- sum(x$status != "ok")
        z$interval_method <- "Wilson binomial"
        z$method <- paste0("c = ", x$coefficient[1])
        for (metric in c("exact", "under", "over")) {
            v <- if (metric == "exact") 
                x$status == "ok" & x$selected_k == x$K_true
            else if (metric == "under") 
                x$status == "ok" & x$selected_k < x$K_true
            else x$status == "ok" & x$selected_k > x$K_true
            v[is.na(v)] <- FALSE
            ci <- collection_wilson(sum(v), length(v))
            for (k in names(ci)) z[[paste0("selection_", metric, "_", k)]] <- ci[k]
        }
        z
    }))
}
collection_make_plots <- function(summary, iterations, selections, run, stage, examples) {
    folder <- file.path(stage, "plots")
    dir.create(folder, showWarnings = FALSE)
    for (study in run$config$studies) {
        d <- summary[summary$study_id == study$id, , drop = FALSE]
        base <- file.path(folder, study$id)
        if (identical(study$execution, "analytic")) 
            next
        if (identical(study$family, "cluster_selection")) {
            ss <- selections[selections$study_id == study$id, , drop = FALSE]
            if (nrow(ss)) 
                for (metric in c("selection_exact", "selection_under", "selection_over")) collection_line_plot(ss, 
                  study, paste0(base, "-", metric), metric)
            next
        }
        if (!nrow(d)) 
            next
        if (study$id == "single-cell-response" && !is.null(study$plot$reported_setting_ids)) {
            ids <- as.character(unlist(study$plot$reported_setting_ids))
            original <- vapply(study$settings, function(s) s$setting_id, character(1))
            labels <- as.character(unlist(study$plot$x_labels))[match(ids, original)]
            d <- d[d$setting_id %in% ids, , drop = FALSE]
            d$cap_index <- match(d$setting_id, ids)
            study$plot$x_labels <- as.list(labels)
        }
        if (study$family == "phase") {
            collection_heatmaps(d, study, base)
            next
        }
        if (study$family == "weak") {
            collection_line_plot(d, study, paste0(base, "-error"))
            ratio <- d
            ratio$returned_error_mean <- log(d$returned_error_mean)/log(log(d$n))
            ratio$returned_error_lower <- ratio$returned_error_upper <- NA_real_
            ratio$returned_error_mean[!is.finite(ratio$returned_error_mean)] <- NA_real_
            a <- jrssb_line(d, "n", "returned_error", expression(n), "Misclustering rate", xscale = "log2")
            b <- jrssb_line(ratio, "n", "returned_error", expression(n), expression(log(bar(h))/log(log(n))), 
                percent = FALSE, xscale = "log2")
            jrssb_save(paste0(base, "-log-rate"), b, width = 3, height = 3)
            jrssb_save(paste0(base, "-two-panel"), (a + b) + patchwork::plot_layout(guides = "collect") & 
                ggplot2::theme(legend.position = "bottom"), height = 3.2)
        }
        else if (study$family == "circles") {
            accuracy <- d
            accuracy$accuracy_mean <- 1 - d$returned_error_mean
            accuracy$accuracy_lower <- 1 - d$returned_error_upper
            accuracy$accuracy_upper <- 1 - d$returned_error_lower
            collection_line_plot(accuracy, study, paste0(base, "-accuracy"), "accuracy")
        }
        else if (study$id == "gaussian-robustness") {
            for (view in study$plot$views) {
                vv <- collection_filter(d, view$filter)
                if (!nrow(vv)) 
                  next
                if (identical(view$id, "misspecified")) {
                  vv <- vv[vv$K_true == 4, , drop = FALSE]
                  vv$rank_setting <- ifelse(vv$embedding_rank == vv$K_fit, "Rank equals fitted K", paste0("Rank ", 
                    vv$embedding_rank))
                }
                collection_line_plot(vv, study, paste0(base, "-", view$id), io_or(view$metric, "ARI"), 
                  x = view$x, facets = c(unlist(view$facets), if ("rank_setting" %in% names(vv)) "rank_setting"))
            }
        }
        else if (study$family == "r3" && study$id == "initialization") {
            collection_line_plot(d, study, paste0(base, "-oracle-error"), filter = list(initializer = "oracle"), 
                facets = c("delta", "covariance"))
            collection_line_plot(d, study, paste0(base, "-oracle-completion"), "completion_rate", filter = list(initializer = "oracle"), 
                facets = c("delta", "covariance"))
        }
        else if (study$plot$kind != "iteration") 
            collection_line_plot(d, study, paste0(base, "-error"))
        if (study$id == "unequal-sizes") 
            collection_line_plot(d, study, paste0(base, "-minority-recall"), "minority_recall")
        if (study$family == "single_cell" && study$id == "single-cell-response") {
            collection_line_plot(d, study, paste0(base, "-ARI"), "ARI")
            collection_line_plot(d, study, paste0(base, "-macro-recall"), "macro_recall")
            collection_line_plot(d, study, paste0(base, "-completion"), "completion_rate")
            visible <- d[!d$method %in% c("copo_svd", "reg_projected_gmm"), , drop = FALSE]
            parts <- lapply(c("returned_error", "ARI", "macro_recall"), function(metric) collection_line_panel(visible, 
                "cap_index", metric, collection_metric_label(metric), xlabels = unlist(study$plot$x_labels)))
            jrssb_save(paste0(base, "-three-panel"), patchwork::wrap_plots(parts, ncol = 3, guides = "collect") & 
                ggplot2::theme(legend.position = "bottom"), height = 2.6)
        }
        if (any(d$failed + d$nonconverged + d$unavailable + d$not_applicable > 0)) {
            if (study$id != "single-cell-response") 
                collection_line_plot(d, study, paste0(base, "-completion"), "completion_rate")
            collection_line_plot(d, study, paste0(base, "-last-recorded"), "last_recorded_error")
        }
        it <- iterations[iterations$study_id == study$id, , drop = FALSE]
        if (nrow(it)) {
            if (study$id == "initialization") 
                it <- collection_filter(it, list(initializer = "dd20", delta = 4, covariance = "shape"))
            collection_iteration_plot(it, study, paste0(base, "-iterations"))
        }
    }
    for (example in examples) {
        value <- readRDS(example$path)
        prefix <- file.path(folder, example$study_id)
        collection_scatter(value, paste0(prefix, "-", example$setting_id, "-assignments"))
        collection_scatter(value, paste0(prefix, "-", example$setting_id, "-embedding"), TRUE)
    }
    invisible(list.files(folder, recursive = TRUE))
}
