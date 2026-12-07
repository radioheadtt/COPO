root <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(root, "R/runtime.R"))

if(getRversion()!=package_version("4.3.1"))stop("Use R 4.3.1 for the pinned installation.")
pins <- read.csv(file.path(root, "config/packages.csv"))
repos <- "https://cloud.r-project.org"
pending <- seq_len(nrow(pins))
order <- integer()
while (length(pending)) {
    ready <- pending[vapply(pending, function(i) {
        deps <- strsplit(pins$dependencies[i], ";", fixed = TRUE)[[1]]
        !any(deps %in% pins$package[pending])
    }, logical(1))]
    if (!length(ready)) 
        stop("Unresolved dependency order")
    order <- c(order, ready)
    pending <- setdiff(pending, ready)
}
for (i in order) {
    package <- pins$package[i]
    version <- pins$version[i]
    current <- tryCatch(as.character(packageVersion(package)), error = function(e) "")
    if (nzchar(current) && package_version(current) == package_version(version)) 
        next
    source <- tempfile(fileext = ".tar.gz")
    urls <- c(paste0(repos, "/src/contrib/", package, "_", version, ".tar.gz"), paste0(repos, "/src/contrib/Archive/", 
        package, "/", package, "_", version, ".tar.gz"))
    ok <- FALSE
    for (url in urls) if (tryCatch({
        download.file(url, source, mode = "wb", quiet = TRUE)
        TRUE
    }, error = function(e) FALSE)) {
        ok <- TRUE
        break
    }
    if (!ok) 
        stop("Cannot obtain ", package, " ", version)
    install.packages(source, repos = NULL, type = "source", lib = Sys.getenv("R_LIBS_USER"))
    if (as.character(packageVersion(package)) != as.character(package_version(version))) 
        stop("Installation failed: ", package)
    unlink(source)
}
