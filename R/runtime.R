io_or <- function(x, fallback) if (is.null(x)) fallback else x
io_require <- function(package) if (!requireNamespace(package, quietly = TRUE)) stop("Required package missing: ", 
    package)
io_sha256 <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
io_json <- function(path) jsonlite::fromJSON(path, simplifyVector = FALSE)
io_write_json <- function(value, path) jsonlite::write_json(value, path, auto_unbox = TRUE, pretty = TRUE, 
    null = "null", na = "null", digits = 16)
load_run <- function(path, root) {
    config <- io_json(file.path(path, "config.json"))
    for (f in names(config$source_hashes)) if (io_sha256(file.path(root, f)) != config$source_hashes[[f]]) 
        stop("Changed source: ", f)
    tasks <- read.csv(file.path(path, "tasks.csv"), stringsAsFactors = FALSE)
    list(run_dir = normalizePath(path), config = config, tasks = tasks)
}
