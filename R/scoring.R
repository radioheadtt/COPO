score_partition <- function(truth, labels) {
    empty <- list(matched_error = NA_real_, ARI = NA_real_, macro_recall = NA_real_, realized_K = NA_integer_, 
        mapping = NULL, recalls = NULL)
    if (is.null(labels)) 
        return(empty)
    if (length(labels) != length(truth) || anyNA(labels) || anyNA(truth)) 
        stop("Cannot score an invalid partition")
    a <- factor(as.character(labels))
    b <- factor(as.character(truth))
    tab <- table(a, b)
    size <- max(dim(tab))
    padded <- matrix(0, size, size)
    padded[seq_len(nrow(tab)), seq_len(ncol(tab))] <- tab
    if (!requireNamespace("clue", quietly = TRUE)) 
        stop("Evaluation requires the clue package")
    assignment <- as.integer(clue::solve_LSAP(padded, maximum = TRUE))
    correct <- sum(padded[cbind(seq_len(size), assignment)])
    recalls <- numeric(ncol(tab))
    for (k in seq_len(ncol(tab))) {
        row <- which(assignment == k)
        recalls[k] <- if (length(row) && row <= nrow(tab)) 
            tab[row, k]/sum(tab[, k])
        else 0
    }
    choose2 <- function(x) x * (x - 1)/2
    total <- choose2(length(truth))
    joint <- sum(choose2(tab))
    rows <- sum(choose2(rowSums(tab)))
    cols <- sum(choose2(colSums(tab)))
    expected <- if (total > 0) 
        rows * cols/total
    else 0
    denominator <- (rows + cols)/2 - expected
    ari <- if (abs(denominator) < .Machine$double.eps) {
        if (correct == length(truth)) 
            1
        else 0
    }
    else (joint - expected)/denominator
    list(matched_error = 1 - correct/length(truth), ARI = ari, macro_recall = mean(recalls), realized_K = nrow(tab), 
        mapping = setNames(ifelse(assignment[seq_len(nrow(tab))] <= ncol(tab), levels(b)[pmin(assignment[seq_len(nrow(tab))], 
            ncol(tab))], NA_character_), levels(a)), recalls = setNames(recalls, levels(b)))
}
match_display_labels <- function(truth, labels) {
    score <- score_partition(truth, labels)
    if (is.null(labels)) 
        return(NULL)
    unname(score$mapping[as.character(labels)])
}
dataset_interval <- function(values, dataset_id, level = 0.95, lower = 0, upper = 1) {
    means <- vapply(split(values, dataset_id), function(x) {
        x <- x[is.finite(x)]
        if (length(x)) 
            mean(x)
        else NA_real_
    }, numeric(1))
    means <- means[is.finite(means)]
    if (!length(means)) 
        return(c(mean = NA, se = NA, lower = NA, upper = NA, datasets = 0))
    avg <- mean(means)
    se <- if (length(means) > 1L) 
        sd(means)/sqrt(length(means))
    else NA_real_
    radius <- if (is.finite(se)) 
        qt((1 + level)/2, length(means) - 1L) * se
    else NA_real_
    c(mean = avg, se = se, lower = if (is.finite(radius)) max(lower, avg - radius) else NA_real_, upper = if (is.finite(radius)) min(upper, 
        avg + radius) else NA_real_, datasets = length(means))
}
