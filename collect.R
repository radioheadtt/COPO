args <- commandArgs(TRUE)
root <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
for (f in c("runtime", "copo", "embedding", "baselines", "scoring", "generators", "selection", "plotting")) source(file.path(root, 
    "R", paste0(f, ".R")))

run <- load_run(args[1], root)
folder <- file.path(run$run_dir, "tables")
dir.create(folder, showWarnings = FALSE)
units <- iteration_units <- selections <- costs <- examples <- list()
raw_path <- file.path(folder, "results.csv")
if (file.exists(raw_path)) file.remove(raw_path)
for (i in seq_len(nrow(run$tasks))) {
    task <- as.list(run$tasks[i, , drop = FALSE])
    path <- file.path(run$run_dir, "checkpoints", sprintf("task-%07d.rds", task$task_id))
    if (!file.exists(path)) 
        stop("Missing task ", task$task_id)
    v <- readRDS(path)
    study <- Filter(function(s) s$id == task$study_id, run$config$studies)[[1]]
    collection_validate(v, task, study, run)
    if (!is.null(v$selection)) {
        z <- v$selection$selections
        for (k in c("task_id", "study_id", "setting_id", "replicate", "seed")) z[[k]] <- task[[k]]
        for (k in names(collection_setting(v))) if (!k %in% names(z)) 
            z[[k]] <- collection_setting(v)[[k]]
        selections[[length(selections) + 1L]] <- z
        z <- v$selection$candidate_costs
        if (!is.null(z)) {
            for (k in c("task_id", "study_id", "setting_id", "replicate", "seed")) z[[k]] <- task[[k]]
            costs[[length(costs) + 1L]] <- z
        }
    }
    else {
        r <- v$results
        v$results <- r
        units[[length(units) + 1L]] <- collection_unit(v, study)
        collection_append(r, raw_path)
        it <- collection_iteration_unit(v, study)
        if (nrow(it)) 
            iteration_units[[length(iteration_units) + 1L]] <- it
        example <- task$replicate == 1L && (study$family == "boundary" || (study$family == "circles" && 
            v$setting$noise == 0.25) || study$id == "single-cell-first100")
        if (example) 
            examples[[length(examples) + 1L]] <- list(path = path, study_id = study$id, setting_id = task$setting_id)
    }
    if (i%%100 == 0) 
        cat("Collected", i, "of", nrow(run$tasks), "\n")
}
u <- collection_bind(units)
s <- collection_summary(u)
it <- collection_iteration_summary(collection_bind(iteration_units))
sel <- collection_bind(selections)
ss <- collection_selection_summary(sel)
for (name in c("dataset_metrics", "summary", "iteration_summary", "selection_results", "selection_summary", 
    "selection_costs")) {
    x <- switch(name, dataset_metrics = u, summary = s, iteration_summary = it, selection_results = sel, 
        selection_summary = ss, selection_costs = collection_bind(costs))
    collection_save_csv(x, file.path(folder, paste0(name, ".csv")))
}
collection_make_plots(s, it, ss, run, run$run_dir, examples)
source(file.path(root, "scripts/figures.R"))
make_figures(run, u, s, examples)
if(isTRUE(run$config$include_logdet_ablation)){
 p<-file.path(run$run_dir,'logdet-ablation/COMPLETION.json');if(!file.exists(p))stop('Logdet ablation is incomplete')
 for(name in c('r3c3_logdet_average_error','r3c3_logdet_example'))for(ext in c('.pdf','.png'))stopifnot(file.copy(file.path(run$run_dir,'logdet-ablation',paste0(name,ext)),file.path(run$run_dir,'plots',paste0(name,ext)),overwrite=TRUE))
}
io_write_json(list(completed_tasks = nrow(run$tasks), algorithm_id = COPO_ALGORITHM_ID), file.path(run$run_dir, 
    "COMPLETION.json"))
cat("Results:", run$run_dir, "\n")
