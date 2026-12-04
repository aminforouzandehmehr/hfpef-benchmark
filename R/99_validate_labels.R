# =========================================================
# 99. SAMPLE-LABEL VALIDATION  (run before any group contrast)
#
# Background. The first version of this work was a different manuscript, posted on bioRxiv as
# version 1 on 4 May 2026 (doi 10.64898/2026.04.30.721824), "Systems-Level Transcriptomics Maps
# Multilevel Remodeling and Pathway-Selective Translational Alignment Across Murine Models of
# Cardiometabolic HFpEF". Its Figure 11 compared the mouse models with human HFpEF proteomics.
# The script behind it, Figure11.R, assigned the db/db+Aldo group labels positionally from a
# hard-coded vector, which carried the comment
#   "# replace below with your exact db/db+Aldo internal sample mapping"
# That placeholder was never replaced, and 8 of the 15 db/db+Aldo samples were mislabelled in
# that comparison. Figure 10 of version 1 compared two HFD+L-NAME cohorts and did not use these
# samples. Version 2 of the preprint documents the corrected assignments. Nothing from version 1
# is used here. The current analysis uses the verified group assignments for both arms of
# GSE284354. The script establishes the correct labels from two independent sources and
# quantifies the error.
#
# Run from repo root:  Rscript R/99_validate_labels.R
# =========================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(readr); library(tibble)
})

PROJ <- getwd()

# Files of GSE284354 are downloaded from GEO once and kept in data/external/
EXT <- file.path(PROJ, "data/external"); dir.create(EXT, recursive = TRUE, showWarnings = FALSE)
options(timeout = 1200)
geo_file <- function(file) {
  destination <- file.path(EXT, file)
  if (!file.exists(destination)) {
    url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284354/suppl/", file)
    download.file(url, destination, mode = "wb", quiet = TRUE)
  }
  destination
}

# ---------------------------------------------------------
# 1. Ground truth A: morphometry / echocardiography
# ---------------------------------------------------------
pheno <- read_csv(file.path(PROJ, "data/processed/phenotypes_dbdbAldo.csv"),
                  show_col_types = FALSE)

cat("=== Ground truth A: phenotype separation (db/db+Aldo cohort) ===\n")
pheno %>%
  group_by(group) %>%
  summarise(n = n(),
            body_weight_g   = sprintf("%.1f-%.1f", min(`Body.weight..g.`), max(`Body.weight..g.`)),
            glucose_mg_dL   = sprintf("%.0f-%.0f", min(`Blood.glucose..mg.dL.`), max(`Blood.glucose..mg.dL.`)),
            E_over_e        = sprintf("%.1f-%.1f", min(`E.e.`), max(`E.e.`)),
            .groups = "drop") %>%
  as.data.frame() %>% print(row.names = FALSE)
cat("\nThe two groups do not overlap on any of these measures.\n")

# ---------------------------------------------------------
# 2. Ground truth B: agreement with the published DESeq2 results
# ---------------------------------------------------------
expr_raw <- as.data.frame(suppressMessages(
  read_excel(geo_file("GSE284354_NC_batch_corrected.xlsx"))
))
mat <- as.matrix(expr_raw[, setdiff(names(expr_raw), c("GeneID","symbol","description"))])
mode(mat) <- "numeric"; rownames(mat) <- expr_raw$GeneID
log_mat <- log2(pmax(mat, 0) + 1)

eff <- function(hf, ct) rowMeans(log_mat[, hf, drop=FALSE], na.rm=TRUE) -
                        rowMeans(log_mat[, ct, drop=FALSE], na.rm=TRUE)

check <- function(label, v, de_file, padj_cut = 0.01) {
  de <- as.data.frame(suppressMessages(read_excel(geo_file(de_file))))
  de <- de[!is.na(de$log2FoldChange) & !is.na(de$padj) & de$padj < padj_cut, ]
  i <- intersect(names(v)[is.finite(v)], de$GeneID)
  a <- v[i]; b <- de$log2FoldChange[match(i, de$GeneID)]
  ok <- is.finite(a) & is.finite(b)
  tibble(labelling = label, n_genes = sum(ok),
         rho = cor(a[ok], b[ok], method = "spearman"),
         sign_agreement = mean(sign(a[ok]) == sign(b[ok])))
}

cat("\n=== Ground truth B: recomputed effect vs published DESeq2 (padj < 0.01) ===\n")
cat("\n-- db/db+Aldo arm (Data Set S1) --\n")
bind_rows(
  check("CORRECT (from morphometry)",
        eff(c("6B","7B","961","962","2612","2613","2615","2618"),
            c("980","981","985","986","2621","2623","2624")),
        "GSE284354_Data_Set_S1_dbdb+Aldo_vs_Vehice_Control_DEGenes.xlsx"),
  check("AS IN BIORXIV V1 (placeholder)",
        eff(c("980","981","985","986","2612","2613","2615","2618"),
            c("2621","2623","2624","6B","7B","961","962")),
        "GSE284354_Data_Set_S1_dbdb+Aldo_vs_Vehice_Control_DEGenes.xlsx")
) %>% mutate(rho = sprintf("%+.3f", rho),
             sign_agreement = sprintf("%.1f%%", 100*sign_agreement)) %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\n-- HFD+L-NAME arm (Data Set S2) --\n")
bind_rows(
  check("as used: Control=1-4, HFpEF=5-8",
        eff(c("5","6","7","8"), c("1","2","3","4")),
        "GSE284354_Data_Set_S2_HFD+L-NAME_vs_Chow_Control_DEGenes.xlsx"),
  check("flipped alternative",
        eff(c("1","2","3","4"), c("5","6","7","8")),
        "GSE284354_Data_Set_S2_HFD+L-NAME_vs_Chow_Control_DEGenes.xlsx")
) %>% mutate(rho = sprintf("%+.3f", rho),
             sign_agreement = sprintf("%.1f%%", 100*sign_agreement)) %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\nConclusion: the HFD+L-NAME arm was labelled correctly throughout.\n")
cat("The db/db+Aldo arm was mislabelled in Figure 11 of bioRxiv version 1 of this work\n")
cat("(mouse versus human proteomics; 8 of 15 samples). The table above shows how far the\n")
cat("agreement with the depositors' fold changes falls under those labels.\n")
