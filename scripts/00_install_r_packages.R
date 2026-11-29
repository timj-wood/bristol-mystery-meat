# Installs the R packages used by scripts 03, 08 and 09.
# Run once from the top folder of the repository: Rscript scripts/00_install_r_packages.r
# Safe to rerun: packages that are already installed are skipped.

# Rscript has no CRAN mirror set, so install.packages() stops unless one is chosen here
options(repos = c(CRAN = "https://cloud.r-project.org"))

# Linux compiles most packages from source, so build two at a time
options(Ncpus = 2)


# ====================
# 1. Personal library
# ====================

# On Linux the main R library belongs to root. The R console offers to create a
# personal library instead, but Rscript cannot ask, so it is created here.
if (file.access(.libPaths()[1], mode = 2) != 0) {
  user_lib <- Sys.getenv("R_LIBS_USER")
  dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(user_lib, .libPaths()))
}

# install.packages() only gives a warning when a package fails to install,
# so this stops the script if any of the packages still cannot be found
check_installed <- function(packages) {
  failed <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
  if (length(failed) > 0) {
    stop("Could not install: ", paste(failed, collapse = ", "),
         ". Check the messages above (on Linux, see README section 3.1).", call. = FALSE)
  }
}


# =================
# 2. CRAN packages
# =================

cran_packages <- c("cluster", "ggplot2", "remotes")
missing <- cran_packages[!sapply(cran_packages, requireNamespace, quietly = TRUE)]

if (length(missing) > 0) install.packages(missing)
check_installed(cran_packages)


# ==============================
# 3. treesurgeon (GitHub only)
# ==============================

# Also installs ape, phangorn and phytools. upgrade = "never" leaves packages
# that are already installed at their current versions.
if (!requireNamespace("treesurgeon", quietly = TRUE)) {
  remotes::install_github("evo-palaeo/treesurgeon", upgrade = "never")
}
check_installed("treesurgeon")


# ======================
# 4. Installed versions
# ======================

cat("\nR packages ready:\n")
for (p in c(cran_packages, "treesurgeon")) {
  cat(" ", p, as.character(packageVersion(p)), "\n")
}