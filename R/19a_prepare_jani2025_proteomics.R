# =========================================================
# 19a. HUMAN HFpEF PROTEOMICS: READ THE PUBLISHED TABLE
#
# Reads Supplementary Data Set S14 of Jani et al. 2025, J Am Heart Assoc 14:e038945
# (https://doi.org/10.1161/JAHA.124.038945). The file is JAH3-14-e038945-s001.xlsx. It is the
# journal's supplement, so it is not part of this repository: save it by hand as
#   data/external/jani2025/JAH3-14-e038945-s001.xlsx
# The sheet "DatasetS14.DIA-MS HFpEF v con" gives, for each protein, the log2 fold change and the
# adjusted p value of two HFpEF subgroups against non-failing controls. If a gene symbol appears in
# several rows, the fold changes are averaged and the smallest adjusted p value is kept.
# Writes data/external/jani2025/human_hfpef_proteomics.csv, which R/19 reads.
#
# Run from repo root:  Rscript R/19a_prepare_jani2025_proteomics.R
# =========================================================

suppressPackageStartupMessages({ library(dplyr); library(readr); library(readxl) })

DIR   <- file.path(getwd(), "data/external/jani2025")
infile <- file.path(DIR, "JAH3-14-e038945-s001.xlsx")
if (!file.exists(infile)) stop("Save Data Set S14 of Jani et al. 2025 as ", infile)

raw <- read_excel(infile, sheet = "DatasetS14.DIA-MS HFpEF v con")

prot <- raw %>%
  transmute(
    gene_symbol   = toupper(trimws(as.character(`Gene Symbol`))),
    protein_name  = `Protein Name`,
    hfpef1_log2FC = as.numeric(l2fc_hfpef1vsnf),
    hfpef1_padj   = as.numeric(padj_hfpef1vsnf),
    hfpef2_log2FC = as.numeric(l2fc_hfpef2vsnf),
    hfpef2_padj   = as.numeric(padj_hfpef2vsnf)
  ) %>%
  filter(!is.na(gene_symbol), gene_symbol != "") %>%
  group_by(gene_symbol) %>%
  summarise(
    protein_name  = protein_name[1],
    hfpef1_log2FC = mean(hfpef1_log2FC, na.rm = TRUE),
    hfpef1_padj   = suppressWarnings(min(hfpef1_padj, na.rm = TRUE)),
    hfpef2_log2FC = mean(hfpef2_log2FC, na.rm = TRUE),
    hfpef2_padj   = suppressWarnings(min(hfpef2_padj, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    hfpef1_padj = ifelse(is.infinite(hfpef1_padj), NA_real_, hfpef1_padj),
    hfpef2_padj = ifelse(is.infinite(hfpef2_padj), NA_real_, hfpef2_padj)
  )

write_csv(prot, file.path(DIR, "human_hfpef_proteomics.csv"))
message("Wrote ", nrow(prot), " genes to data/external/jani2025/human_hfpef_proteomics.csv")
