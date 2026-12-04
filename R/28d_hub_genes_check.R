# =========================================================
# 28d. Do the three hub genes of You et al. 2025 (Sci Rep, PMID 41422136) change in the same direction here?
#
# You et al. selected Vwa8, Mthfd2 and Decr1 from GSE194151 and validated them in GSE236584 and GSE180065.
# This script reports the disease effect (mean log2 expression in HFD+L-NAME minus control, equal weight
# for each sex) of these three genes in the three primary cohorts and in the versions of GSE194151.
#
# RUN (from the repository root):  Rscript R/28d_hub_genes_check.R
# WRITES results/hub_genes_check.csv
# =========================================================
library(dplyr)
library(readr)
library(tibble)
library(readxl)

# Load the cohort loaders of the main pipeline (they are defined at the top of R/12 and R/13)
for (script in c("R/12_pathway_collection_robustness.R", "R/13_hfdlname_four_cohorts.R")) {
  lines <- readLines(script)
  stop_at <- grep(if (grepl("R/12", script)) "^cur <- read_csv" else "^COHORTS <- list", lines)[1]
  eval(parse(text = paste(lines[1:(stop_at - 1)], collapse = "\n")), envir = globalenv())
}

# Mean difference (disease minus control) within each sex, averaged over the sexes present in both groups
disease_effect <- function(cohort) {
  sexes <- intersect(unique(cohort$sex_ct), unique(cohort$sex_ds))
  per_sex <- sapply(sexes, function(s) {
    disease_mean <- rowMeans(cohort$L[, cohort$ds[cohort$sex_ds == s], drop = FALSE])
    control_mean <- rowMeans(cohort$L[, cohort$ct[cohort$sex_ct == s], drop = FALSE])
    disease_mean - control_mean
  })
  if (is.null(dim(per_sex))) per_sex <- matrix(per_sex, ncol = 1, dimnames = list(rownames(cohort$L), NULL))
  rowMeans(per_sex)
}

# Add sex information to the cohorts that have no sex column
with_sex <- function(cohort, sex_control, sex_disease) { cohort$sex_ct <- sex_control; cohort$sex_ds <- sex_disease; cohort }
gse284354 <- with_sex(load_GSE284354(), c("M", "M", "F", "F"), c("M", "M", "F", "F"))
gse180065 <- load_GSE180065(); gse180065 <- with_sex(gse180065, rep("M", length(gse180065$ct)), rep("M", length(gse180065$ds)))

# Males only: the male columns of the "all 30" set
males <- GSE194151_set("as deposited")
keep_control <- males$sex_ct == "M"; keep_disease <- males$sex_ds == "M"
males$ct <- males$ct[keep_control]; males$ds <- males$ds[keep_disease]
males$sex_ct <- males$sex_ct[keep_control]; males$sex_ds <- males$sex_ds[keep_disease]

cohorts <- list("GSE284354" = gse284354, "GSE180065" = gse180065,
                "GSE194151 unflagged (primary)" = GSE194151_set("unflagged"),
                "GSE194151 all 30" = GSE194151_set("as deposited"),
                "GSE194151 females only" = GSE194151_set("females only"),
                "GSE194151 males only" = males)
genes <- c("VWA8", "MTHFD2", "DECR1")

rows <- list()
for (name in names(cohorts)) {
  expression <- cohorts[[name]]
  rownames(expression$L) <- toupper(rownames(expression$L))       # gene symbols in upper case
  effect <- disease_effect(expression)
  rows[[name]] <- tibble(cohort = name, gene = genes, log2_effect = round(effect[genes], 3))
}
result <- bind_rows(rows)
write_csv(result, "results/hub_genes_check.csv")
print(as.data.frame(result), row.names = FALSE)
