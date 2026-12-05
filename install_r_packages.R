# Install only missing plotting dependencies into a user-writable library.
cran <- Sys.getenv("FEGENIE_CRAN_REPO", unset = "https://cloud.r-project.org")
user_libraries <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1]]
if (!length(user_libraries) || !nzchar(user_libraries[1])) {
    stop("R_LIBS_USER is unset. Set it to a writable directory for installation and later FeGenie runs.")
}
user_library <- path.expand(user_libraries[1])
dir.create(user_library, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(user_library) || file.access(user_library, 2) != 0) {
    stop("Cannot write to R library: ", user_library, ". Set R_LIBS_USER to a writable directory.")
}
.libPaths(c(user_library, .libPaths()))
packages <- c("ggpubr", "ggplot2", "reshape", "reshape2", "argparse", "ggdendro", "pvclust")
missing_packages <- function() {
    packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
}
needed <- missing_packages()
if (length(needed)) {
    install.packages(needed, repos = cran, lib = user_library)
}
# install.packages can warn instead of failing when a mirror or build fails.
remaining <- missing_packages()
if (length(remaining)) {
    stop("Plotting package installation failed: ", paste(remaining, collapse = ", "),
         ". Check the CRAN connection and package build messages above, or use setup-conda-env.sh.")
}
message("All FeGenie plotting packages are available. R library: ", user_library)
