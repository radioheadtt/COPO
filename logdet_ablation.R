args <- commandArgs(TRUE)
root <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
for (f in c("runtime", "copo", "scoring", "plotting")) source(file.path(root, "R", paste0(f, ".R")))

out <- if (length(args)) args[1] else file.path(root, "results/logdet-ablation")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
input <- readRDS(if(length(args)>1L)args[2] else file.path(root, "data/logdet_ablation.rds"))
source(file.path(root,'R/ablation.R'))
oldfit<-function(U,z,K,stopping,max_updates,inverse)r3_hard_fit(U,z,'copo',list(max_iterations=max_updates))
curves <- fits <- list()
grid <- 0:10
for (rep in seq_along(input)) {
    x <- input[[rep]]
    saved <- file.path(out, sprintf("rep-%04d.rds", rep))
    if (file.exists(saved)) 
        v <- readRDS(saved)
    else {
        v <- lapply(x$initial, function(z) list(without = oldfit(x$U, z, 2, stopping = "stable", max_updates = 200, 
            inverse = "pinv"), with = copo_fit(x$U, z, 2, stopping = "stable", max_updates = 200, inverse = "pinv")))
        saveRDS(v, saved)
    }
    fits[[rep]] <- v
    for (method in c("without", "with")) {
        errors <- failures <- matrix(0, length(grid), length(v))
        for (j in seq_along(v)) {
            f <- v[[j]][[method]]
            h <- vapply(f$history, function(z) score_partition(x$truth, z)$matched_error, numeric(1))
            errors[, j] <- h[pmin(grid, length(h) - 1) + 1]
            if (f$status == "failed") 
                failures[, j] <- as.numeric(grid >= io_or(f$failed_update,f$iterations+1L))
        }
        curves[[length(curves) + 1L]] <- data.frame(replicate = rep, method = method, iteration = grid, 
            error = rowMeans(errors), failure = rowMeans(failures))
    }
}
d <- do.call(rbind, curves)
write.csv(d, file.path(out, "dataset_curves.csv"), row.names = FALSE)
jrssb_methods$colors["copo_nologdet"] <- "#666666"
jrssb_methods$shapes["copo_nologdet"] <- 1
jrssb_methods$linetypes["copo_nologdet"] <- "dashed"
jrssb_methods$linewidths["copo_nologdet"] <- 0.7
collection_labels[c("copo_nologdet", "copo")] <- c("Without log determinant", "With log determinant (COPO)")
summary <- collection_bind(lapply(split(d, list(d$method, d$iteration), drop = TRUE), function(x) {
    se <- sd(x$error)/sqrt(nrow(x))
    sf <- sd(x$failure)/sqrt(nrow(x))
    q <- qt(0.975, nrow(x) - 1)
    data.frame(method = if (x$method[1] == "with") 
        "copo"
    else "copo_nologdet", iteration = x$iteration[1], error_mean = mean(x$error), error_lower = max(0, 
        mean(x$error) - q * se), error_upper = min(0.5, mean(x$error) + q * se), failure_mean = mean(x$failure), 
        failure_lower = max(0, mean(x$failure) - q * sf), failure_upper = min(1, mean(x$failure) + q * 
            sf))
}))
write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
a <- jrssb_line(summary, "iteration", "error", "Update", "Mean recorded error", uncertainty = "ribbon", 
    xbreaks = c(0, 1, 2, 5, 10))
b <- jrssb_line(summary, "iteration", "failure", "Update", "Fraction of failed runs", uncertainty = "ribbon", 
    xbreaks = c(0, 1, 2, 5, 10))
jrssb_save(file.path(out, "r3c3_logdet_average_error"), patchwork::wrap_plots(a, b, guides = "collect") & 
    ggplot2::theme(legend.position = "bottom"), 6.2, 2.6)
x <- input[[2]]
pointlist <- list()
for (method in c("without", "with")) for (step in c(0, 1, 5, 9)) {
    f <- fits[[2]][[1]][[method]]
    z <- f$history[[min(step + 1L, length(f$history))]]
    shown <- match_display_labels(x$truth, z)
    pointlist[[length(pointlist) + 1L]] <- data.frame(x = x$U[, 1], y = x$U[, 2], label = factor(shown), 
        wrong = shown != x$truth, method = if (method == "with") 
            "With log determinant"
        else "Without log determinant", panel = paste0("Update ", step, "\n", sprintf("%.1f%% error", 
            100 * mean(shown != x$truth))))
}
p <- do.call(rbind, pointlist)
p$panel <- factor(p$panel, unique(p$panel))
centers <- aggregate(cbind(x, y) ~ method + panel + label, p, mean)
g <- ggplot2::ggplot(p, ggplot2::aes(x, y, colour = label)) + ggplot2::geom_point(size = 0.5, alpha = 0.7) + 
    ggplot2::geom_point(data = p[p$wrong, ], shape = 1, colour = "#222222", size = 0.8) + ggplot2::geom_point(data = centers, 
    shape = 4, size = 2) + ggplot2::facet_wrap(~method + panel, ncol = 4) + ggplot2::scale_colour_manual(values = c("#0072B2", 
    "#D55E00")) + ggplot2::coord_equal() + theme_jrssb() + ggplot2::labs(x = expression(U[1]), y = expression(U[2]))
jrssb_save(file.path(out, "r3c3_logdet_example"), g, 6.2, 4.4)

io_write_json(list(datasets=length(input),starts_per_dataset=10L,variants=2L,status='complete'),file.path(out,'COMPLETION.json'))
