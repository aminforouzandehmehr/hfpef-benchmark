# =========================================================
# 17. SENSITIVITY TO THE DETECTION FILTER
#
# Every cross-laboratory estimate keeps only genes with non-zero signal in at least two
# samples of both cohorts. This script asks whether that choice matters. It recomputes the
# gene-level concordance under four filter rules, with the same sex-stratified estimator
# as R/18.
#
# Pairings: the three primary pairings, and the three pairings with GSE236584 under both
# possible label assignments (sensitivity only).
#
# Run from repo root, after R/25:  Rscript R/17_sensitivity_detection_filter.R
# Writes results/sensitivity_detection_filter.csv (Table S1)
# =========================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
})
PROJ <- getwd(); RES <- file.path(PROJ, "results")

# cohort loaders: the top of R/13, up to the line `COHORTS <- list(...)`
s <- readLines(file.path(PROJ, "R/13_hfdlname_four_cohorts.R"))
eval(parse(text = paste(s[1:(grep("^COHORTS <- list", s)[1] - 1)], collapse = "\n")), envir = globalenv())

# ---------------------------------------------------------
# Cohorts, with the sex of every animal
# ---------------------------------------------------------
with_sex <- function(x, sex_control, sex_disease) {
  x$sex_ct <- sex_control
  x$sex_ds <- sex_disease
  x
}
all_male <- function(x) with_sex(x, rep("M", length(x$ct)), rep("M", length(x$ds)))

cohorts <- list(
  GSE284354 = with_sex(load_GSE284354(), c("M", "M", "F", "F"), c("M", "M", "F", "F")),
  GSE180065 = all_male(load_GSE180065()),
  GSE194151 = GSE194151_set("unflagged"),     # the 18 samples that pass the tissue-identity screen (R/25)
  GSE236584 = all_male(load_GSE236584()))

# GSE236584 with the two group labels exchanged
reversed <- cohorts$GSE236584
reversed$ct <- cohorts$GSE236584$ds
reversed$ds <- cohorts$GSE236584$ct
reversed$sex_ct <- cohorts$GSE236584$sex_ds
reversed$sex_ds <- cohorts$GSE236584$sex_ct

# Disease minus control within each sex present in both groups, then the average over sexes
sex_effect <- function(expression, cohort) {
  sexes <- intersect(unique(cohort$sex_ct), unique(cohort$sex_ds))
  per_sex <- vapply(sexes, function(sex) {
    disease <- rowMeans(expression[, cohort$ds[cohort$sex_ds == sex], drop = FALSE])
    control <- rowMeans(expression[, cohort$ct[cohort$sex_ct == sex], drop = FALSE])
    disease - control
  }, numeric(nrow(expression)))
  if (is.null(dim(per_sex))) per_sex <- matrix(per_sex, ncol = 1)
  setNames(rowMeans(per_sex), rownames(expression))
}

# ---------------------------------------------------------
# Four rules for which genes enter the comparison
# (A and B are the two log expression matrices, genes in rows)
# ---------------------------------------------------------
FILTERS <- list(
  `none` = function(A, B, genes) genes,

  `non-zero in >=2 samples of both (primary rule)` = function(A, B, genes)
    genes[rowSums(A[genes, , drop = FALSE] > 0) >= 2 &
          rowSums(B[genes, , drop = FALSE] > 0) >= 2],

  `non-zero in >=half the samples of both` = function(A, B, genes)
    genes[rowSums(A[genes, , drop = FALSE] > 0) >= ncol(A) / 2 &
          rowSums(B[genes, , drop = FALSE] > 0) >= ncol(B) / 2],

  `mean log expression >=1 in both` = function(A, B, genes)
    genes[rowMeans(A[genes, , drop = FALSE]) >= 1 &
          rowMeans(B[genes, , drop = FALSE]) >= 1])

# ---------------------------------------------------------
# The pairings
# ---------------------------------------------------------
pairings <- list(
  list(set = "primary", a = "GSE284354", b = "GSE180065", second = cohorts$GSE180065),
  list(set = "primary", a = "GSE284354", b = "GSE194151", second = cohorts$GSE194151),
  list(set = "primary", a = "GSE180065", b = "GSE194151", second = cohorts$GSE194151))

for (a in c("GSE284354", "GSE180065", "GSE194151")) {
  deposited <- list(set = "GSE236584 as deposited", a = a, b = "GSE236584", second = cohorts$GSE236584)
  exchanged <- list(set = "GSE236584 reversed",     a = a, b = "GSE236584", second = reversed)
  pairings <- c(pairings, list(deposited, exchanged))
}

# ---------------------------------------------------------
# Gene-level concordance for every pairing and every rule
# ---------------------------------------------------------
rows <- list()
for (p in pairings) {
  A <- cohorts[[p$a]]
  B <- p$second
  shared <- intersect(rownames(A$L), rownames(B$L))

  for (rule in names(FILTERS)) {
    genes <- FILTERS[[rule]](A$L, B$L, shared)
    effect_a <- sex_effect(A$L[genes, , drop = FALSE], A)
    effect_b <- sex_effect(B$L[genes, , drop = FALSE], B)
    ok <- is.finite(effect_a) & is.finite(effect_b) & (abs(effect_a) + abs(effect_b)) > 0
    rho <- suppressWarnings(cor(effect_a[ok], effect_b[ok], method = "spearman"))

    rows[[length(rows) + 1]] <- tibble(set = p$set, pair = paste(p$a, "vs", p$b), filter = rule,
                                       n_genes = sum(ok), rho_gene = rho)
  }
}
result <- bind_rows(rows)
write_csv(result, file.path(RES, "sensitivity_detection_filter.csv"))

# range of the estimate across the four rules
print(as.data.frame(result %>% group_by(set, pair) %>%
  summarise(min = round(min(rho_gene), 3), max = round(max(rho_gene), 3),
            span = round(max(rho_gene) - min(rho_gene), 3), .groups = "drop")), row.names = FALSE)
message("Wrote results/sensitivity_detection_filter.csv")
