# Restore the analysis environment on R 4.6.1 (arm64).
# The R 4.5.2 library used for the original analysis is gone after the R upgrade.
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 1200)

lib <- Sys.getenv("R_LIBS_USER")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
cat("Installing into:", lib, "\n")

cran_wave1 <- c(
  "BiocManager", "dplyr", "tidyr", "tibble", "stringr", "purrr", "readr",
  "ggplot2", "ggrepel", "hexbin", "patchwork", "pheatmap", "readxl", "forcats",
  "scales", "gridExtra", "glmnet", "Matrix", "matrixStats", "here", "sessioninfo"
)

need <- function(p) !requireNamespace(p, quietly = TRUE)

for (p in cran_wave1) {
  if (need(p)) {
    cat("\n### CRAN:", p, "\n")
    try(install.packages(p, type = "binary", quiet = FALSE), silent = FALSE)
  } else cat("ok:", p, "\n")
}

# msigdbr is CRAN but pulls a large data package
if (need("msigdbr")) try(install.packages("msigdbr", type = "binary"))

BiocManager::install(version = "3.23", ask = FALSE, update = FALSE)
bioc <- c("GSVA", "fgsea", "limma", "DESeq2", "viper", "dorothea", "decoupleR")
for (p in bioc) {
  if (need(p)) {
    cat("\n### Bioc:", p, "\n")
    try(BiocManager::install(p, ask = FALSE, update = FALSE, type = "binary"), silent = FALSE)
  } else cat("ok:", p, "\n")
}

cat("\n\n===== FINAL STATUS =====\n")
all_p <- c(cran_wave1, "msigdbr", bioc)
for (p in all_p) {
  cat(sprintf("%-14s %s\n", p,
      if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "MISSING"))
}
