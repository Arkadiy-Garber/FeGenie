# Exercise installer success, offline failure and missing-library behavior using base R.
# Package downloads and package availability are simulated; no CRAN access is needed.
installer <- normalizePath("install_r_packages.R", mustWork = TRUE)
run_case <- function(already_installed = FALSE, fail_install = FALSE, no_library = FALSE) {
    directory <- tempfile("fegenie R library ")
    original_libraries <- .libPaths()
    original_user <- Sys.getenv("R_LIBS_USER", unset = NA_character_)
    original_cran <- Sys.getenv("FEGENIE_CRAN_REPO", unset = NA_character_)
    on.exit({
        .libPaths(original_libraries)
        if (is.na(original_user)) Sys.unsetenv("R_LIBS_USER") else Sys.setenv(R_LIBS_USER = original_user)
        if (is.na(original_cran)) Sys.unsetenv("FEGENIE_CRAN_REPO") else Sys.setenv(FEGENIE_CRAN_REPO = original_cran)
        unlink(directory, recursive = TRUE)
    })
    Sys.setenv(R_LIBS_USER = if (no_library) "" else directory)
    Sys.unsetenv("FEGENIE_CRAN_REPO")
    available <- character()
    calls <- list()
    context <- new.env(parent = globalenv())
    context$requireNamespace <- function(package, quietly = TRUE) {
        already_installed || package %in% available
    }
    context$install.packages <- function(pkgs, repos, lib) {
        calls[[length(calls) + 1L]] <<- list(packages = pkgs, repository = repos, library = lib)
        if (!fail_install) available <<- union(available, pkgs)
    }
    error <- tryCatch({ source(installer, local = context); NULL }, error = identity)
    if (no_library) {
        stopifnot(inherits(error, "error"), grepl("R_LIBS_USER is unset", conditionMessage(error)),
                  length(calls) == 0L)
    } else if (fail_install) {
        stopifnot(inherits(error, "error"), grepl("installation failed", conditionMessage(error)))
    } else {
        stopifnot(is.null(error))
        if (already_installed) {
            stopifnot(length(calls) == 0L)
        } else {
            stopifnot(length(calls) == 1L,
                      identical(calls[[1L]]$repository, "https://cloud.r-project.org"),
                      identical(calls[[1L]]$library, directory),
                      !("grid" %in% calls[[1L]]$packages))
        }
    }
}
run_case()
run_case(already_installed = TRUE)
run_case(fail_install = TRUE)
run_case(no_library = TRUE)
cat("R installer regression checks passed\n")
