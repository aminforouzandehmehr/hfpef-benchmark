# =========================================================
# 20. INDEPENDENCE OF COHORTS AND SELECTED STRESS MARKERS
#
# (a) Independence of cohorts (Methods; Figure S1). For every pair of HFD+L-NAME cohorts,
#     each sample's difference from its own cohort's gene means is correlated (Spearman)
#     with that of every sample of the other cohort. A shared animal would stand out.
#     Positive control: GSE285966 deposits the same 15 db/db+Aldo animals as GSE284354
#     again, so its matched animals show what a shared sample looks like.
#
# (b) Selected stress markers (Figure S9; Table S10). Log expression of every animal, and
#     the sex-stratified effect (disease minus control) with an animal-resampling interval.
#     These are descriptive: HFpEF status in these cohorts rests on the physiology reported
#     in the source publications, not on any transcript panel, and no marker is scored
#     pass or fail. Every GSE194151 animal is listed with its tissue-identity flag from
#     R/25. The effects use its 18 unflagged samples only, because the flagged libraries
#     carry liver-associated reads, which lower the share of every cardiac transcript.
#
# Run from repo root, after R/25:  Rscript R/20_supplementary_inputs.R
# Writes results/independence_residual_correlations.csv, results/markers_per_animal.csv
#        and results/markers_effects.csv
# =========================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(readxl)
})
PROJ <- getwd(); RES <- file.path(PROJ, "results")

# cohort loaders and download helpers: the top of R/13 (which loads the top of R/11)
s <- readLines(file.path(PROJ, "R/13_hfdlname_four_cohorts.R"))
eval(parse(text = paste(s[1:(grep("^COHORTS <- list", s)[1] - 1)], collapse = "\n")), envir = globalenv())
set.seed(20260919)

cohorts <- list(GSE284354 = load_GSE284354(), GSE180065 = load_GSE180065(),
                GSE194151 = load_GSE194151(), GSE236584 = load_GSE236584())

# ---------------------------------------------------------
# (a) Independence of cohorts
# ---------------------------------------------------------
# Spearman correlation between every sample of A and every sample of B, after removing
# each cohort's own gene means, so that only the differences between animals remain.
residual_correlation <- function(A, B) {      # A, B: log expression, genes in rows
  genes <- intersect(rownames(A), rownames(B))
  genes <- genes[rowSums(A[genes, , drop = FALSE] > 0) >= 2 &
                 rowSums(B[genes, , drop = FALSE] > 0) >= 2]
  a <- A[genes, , drop = FALSE]
  b <- B[genes, , drop = FALSE]
  a <- a - rowMeans(a)
  b <- b - rowMeans(b)
  varies <- apply(a, 1, sd) > 0 & apply(b, 1, sd) > 0
  suppressWarnings(cor(a[varies, ], b[varies, ], method = "spearman"))
}

# the six pairs of HFD+L-NAME cohorts
rows <- list()
for (i in 1:3) for (j in (i + 1):4) {
  M <- residual_correlation(cohorts[[i]]$L, cohorts[[j]]$L)
  rows[[length(rows) + 1]] <- tibble(comparison = paste(names(cohorts)[i], "vs", names(cohorts)[j]),
                                     type = "independent cohorts", rho = as.vector(M))
}

# positive control: the same 15 animals deposited twice
workbook_284354 <- as.data.frame(suppressMessages(read_excel(gse284354_workbook())))
file_285966 <- "GSE285966_NC_batchnormalized.xlsx"
workbook_285966 <- as.data.frame(suppressMessages(
  read_excel(fetch(GEO("GSE285966", file_285966), file_285966))))

# animal identifiers (column names) in the two workbooks, in the same order
ids_284354 <- c("6B", "7B", "961", "962", "980", "981", "985", "986",
                "2612", "2613", "2615", "2618", "2621", "2623", "2624")
ids_285966 <- c("6", "7", "961", "962", "980", "981", "985", "986",
                "2612", "2613", "2615", "2618", "2621", "2623", "2624")

by_symbol <- function(workbook, ids) {
  m <- as.matrix(workbook[, ids]); mode(m) <- "numeric"
  rownames(m) <- toupper(trimws(as.character(workbook$symbol)))
  collapse_symbols(lplain(m))
}
M <- residual_correlation(by_symbol(workbook_284354, ids_284354),
                          by_symbol(workbook_285966, ids_285966))

# the diagonal holds the matched animals, everything else the different animals
duplicate <- "GSE284354 vs GSE285966 (same animals)"
rows[[length(rows) + 1]] <- tibble(comparison = duplicate, type = "known duplicate: matched animal",
                                   rho = diag(M))
rows[[length(rows) + 1]] <- tibble(comparison = duplicate, type = "known duplicate: different animal",
                                   rho = M[row(M) != col(M)])

independence <- bind_rows(rows)
write_csv(independence, file.path(RES, "independence_residual_correlations.csv"))
print(as.data.frame(independence %>% group_by(comparison, type) %>%
  summarise(n = n(), median = round(median(rho), 3), max = round(max(rho), 3), .groups = "drop")),
  row.names = FALSE)

# ---------------------------------------------------------
# (b) Selected stress markers, animal by animal
# ---------------------------------------------------------
MARKERS <- c("NPPA", "NPPB", "MYH7", "MYH6", "COL1A1", "COL3A1")
N_RESAMPLE <- 2000
FLAGGED <- flagged_samples("GSE194151")       # written by R/25

# sex of each animal in a list of samples
animal_sex <- function(cohort_name, samples) {
  if (cohort_name == "GSE284354") return(c("M", "M", "F", "F"))
  if (cohort_name == "GSE194151") return(ifelse(grepl("^YF", samples), "F", "M"))
  rep("M", length(samples))
}

# draw animals with replacement within each sex
draw <- function(sex) {
  unlist(lapply(split(seq_along(sex), sex),
                function(i) i[sample.int(length(i), length(i), replace = TRUE)]), use.names = FALSE)
}

per_animal <- list()
effects <- list()
for (name in names(cohorts)) {
  x <- cohorts[[name]]
  sex_control <- animal_sex(name, x$ct)
  sex_disease <- animal_sex(name, x$ds)
  genes <- intersect(MARKERS, rownames(x$L))

  # log expression of every animal
  controls <- tibble(cohort = name, group = "Control",
                     sex = rep(sex_control, each = length(genes)),
                     sample = rep(x$ct, each = length(genes)),
                     marker = rep(genes, length(x$ct)),
                     log_expr = as.vector(x$L[genes, x$ct, drop = FALSE]))
  diseased <- tibble(cohort = name, group = "HFD+L-NAME",
                     sex = rep(sex_disease, each = length(genes)),
                     sample = rep(x$ds, each = length(genes)),
                     marker = rep(genes, length(x$ds)),
                     log_expr = as.vector(x$L[genes, x$ds, drop = FALSE]))
  per_animal[[name]] <- bind_rows(controls, diseased) %>%
    mutate(flagged = cohort == "GSE194151" & sample %in% FLAGGED)

  # the effects of GSE194151 use its unflagged samples only
  if (name == "GSE194151") {
    keep_control <- !x$ct %in% FLAGGED
    keep_disease <- !x$ds %in% FLAGGED
    x$ct <- x$ct[keep_control]
    x$ds <- x$ds[keep_disease]
    sex_control <- sex_control[keep_control]
    sex_disease <- sex_disease[keep_disease]
  }

  # cohorts with both sexes: the stratified estimate and each sex on its own
  both_sexes <- length(unique(c(sex_control, sex_disease))) > 1
  strata <- if (both_sexes) c("both sexes (stratified)", "male", "female") else "all (single sex)"

  for (stratum in strata) {
    in_control <- rep(TRUE, length(sex_control))
    in_disease <- rep(TRUE, length(sex_disease))
    if (stratum == "male")   { in_control <- sex_control == "M"; in_disease <- sex_disease == "M" }
    if (stratum == "female") { in_control <- sex_control == "F"; in_disease <- sex_disease == "F" }
    control <- x$ct[in_control]; control_sex <- sex_control[in_control]
    disease <- x$ds[in_disease]; disease_sex <- sex_disease[in_disease]

    # disease minus control within each sex, then the average over sexes;
    # i_control and i_disease say which animals enter (with repeats when resampling)
    marker_effect <- function(i_control, i_disease) {
      sexes <- intersect(unique(control_sex[i_control]), unique(disease_sex[i_disease]))
      per_sex <- vapply(sexes, function(sex) {
        diseased_animals <- disease[i_disease][disease_sex[i_disease] == sex]
        control_animals <- control[i_control][control_sex[i_control] == sex]
        rowMeans(x$L[genes, diseased_animals, drop = FALSE]) -
          rowMeans(x$L[genes, control_animals, drop = FALSE])
      }, numeric(length(genes)))
      rowMeans(per_sex)
    }

    estimate <- marker_effect(seq_along(control), seq_along(disease))
    resampled <- replicate(N_RESAMPLE, {
      i_control <- draw(control_sex)
      i_disease <- draw(disease_sex)
      marker_effect(i_control, i_disease)
    })

    effects[[length(effects) + 1]] <- tibble(
      cohort = name, stratum = stratum, marker = genes,
      n = sprintf("%dv%d", length(control), length(disease)), estimate = unname(estimate),
      lo = apply(resampled, 1, quantile, .025), hi = apply(resampled, 1, quantile, .975))
  }
}
write_csv(bind_rows(per_animal), file.path(RES, "markers_per_animal.csv"))
write_csv(bind_rows(effects), file.path(RES, "markers_effects.csv"))
message("Wrote independence_residual_correlations.csv, markers_per_animal.csv, markers_effects.csv")
