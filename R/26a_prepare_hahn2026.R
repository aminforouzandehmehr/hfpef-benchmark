# =========================================================
# 26a. HUMAN SINGLE-NUCLEUS REFERENCES FROM PUBLISHED TABLES
#
# Source: Hahn et al., Circulation Research 2026;139:e327433, Data Set tables
# (file circres-2025-327433-s02.xlsx, placed by hand in data/external/hahn2026/;
# PubMed Central serves it behind a CAPTCHA, so it is not fetched by script).
#
#   Supplemental Table 8   HFpEF vs control by cell type, limma-voom on
#                          per-donor pseudobulk, adjusted for sex and pool;
#                          every gene tested, for two count pipelines
#   Supplemental Table 16  (HFpEF vs control) minus (DCM vs control): ONLY the
#                          genes whose contrast is significant under both
#                          pipelines, with both component effects
#
# What is taken from them:
#   celltype_effects.csv        gene-level log2 fold changes (CellBender) for
#                               all nuclei pooled, cardiomyocytes, fibroblasts
#                               and the main endothelial cluster. Genes the
#                               authors' heuristic attributes to ambient RNA in
#                               that cell type (background > 0.40) are dropped.
#   hfpef_vs_dcm_contrast.csv   the formal between-disease contrast, with the
#                               HFpEF and DCM effects, for every cell type
#
# These are summary statistics: they enter every analysis as FIXED references.
# The donors overlap the earlier bulk RNA cohort (19 HFpEF, 20 controls), so
# they add resolution, not independent patients. HFpEF tissue is right septal
# biopsy and DCM tissue explanted left ventricle; the between-disease contrast
# therefore carries that difference as well.
#
# Run from repo root:  Rscript R/26a_prepare_hahn2026.R
# =========================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(readxl) })
DIR <- file.path(getwd(), "data/external/hahn2026"); f <- file.path(DIR, "circres-2025-327433-s02.xlsx")
stopifnot(file.exists(f))
clean <- function(x) trimws(gsub("\\s+", " ", x))

# ---- Supplemental Table 8 ----
# every column is read as text and converted explicitly: the sheets mix numbers, "NA" strings and blanks
d8 <- suppressMessages(read_excel(f, sheet = "ST8.HFpEFvsCtrl DEG", skip = 3, na = c("", "NA"), col_types = "text"))
names(d8) <- clean(names(d8))
stopifnot(all(c("Gene", "Cell type", "logFC: HFpEF vs Ctrl CellBender", "logFC: HFpEF vs Ctrl CellRanger",
                "Gene background probability heuristic") %in% names(d8)))
d8 <- d8 %>% transmute(gene = toupper(Gene), ensembl = `Ensembl ID`, cell_type = `Cell type`,
  n_hfpef = as.integer(`N sample HFpEF`), n_ctrl = as.integer(`N sample Ctrl`),
  logFC = as.numeric(`logFC: HFpEF vs Ctrl CellBender`), t = as.numeric(`t CellBender`), adj_p = as.numeric(`adj.P.Val CellBender`),
  logFC_cellranger = as.numeric(`logFC: HFpEF vs Ctrl CellRanger`), adj_p_cellranger = as.numeric(`adj.P.Val CellRanger`),
  background = as.numeric(`Gene background probability heuristic`)) %>% filter(is.finite(logFC))
REF <- c(`Pseudo-bulk` = "Human nuclear RNA, all nuclei", Cardiomyocyte = "Human nuclear RNA, cardiomyocyte",
         Fibroblast = "Human nuclear RNA, fibroblast", Endothelial1 = "Human nuclear RNA, endothelial")
ct <- d8 %>% filter(cell_type %in% names(REF)) %>% mutate(reference = REF[cell_type], ambient = !is.na(background) & background > 0.40)
cat("\nSupplemental Table 8: genes tested, dropped as ambient, donors\n")
print(as.data.frame(ct %>% group_by(reference) %>% summarise(tested = n(), dropped_ambient = sum(ambient), kept = sum(!ambient),
  hfpef = first(n_hfpef), control = first(n_ctrl),
  significant = sum(adj_p < 0.05 & adj_p_cellranger < 0.05 & sign(logFC) == sign(logFC_cellranger) & !ambient, na.rm = TRUE),
  median_logFC = round(median(logFC[!ambient]), 3), fraction_lower = round(mean(logFC[!ambient] < 0), 3),
  rho_pipelines = round(cor(logFC, logFC_cellranger, method = "spearman", use = "complete.obs"), 3), .groups = "drop")), row.names = FALSE)
ct <- ct %>% filter(!ambient) %>% group_by(reference) %>% filter(!duplicated(gene)) %>% ungroup() %>%
  mutate(reference = factor(reference, levels = REF)) %>% arrange(reference) %>%
  select(reference, gene, ensembl, logFC, t, adj_p, logFC_cellranger, adj_p_cellranger)
write_csv(ct, file.path(DIR, "celltype_effects.csv"))

# ---- Supplemental Table 16 ----
d16 <- suppressMessages(read_excel(f, sheet = "ST16.HFpEFvsCtrl-DCMvsCtrl DEG", skip = 4, na = c("", "NA"), col_types = "text",
                                   .name_repair = "minimal"))
nm <- clean(names(d16)); stopifnot(nm[1] == "Gene", nm[3] == "Cell type", grepl("^logFC: CellBender", nm[c(24, 34, 44)]),
                                   grepl("^adj.P.Val CellBender", nm[c(28, 38, 48)]), grepl("^logFC: CellRanger", nm[c(29, 39, 49)]))
num <- function(j) as.numeric(d16[[j]])
dc <- tibble(gene = toupper(d16[[1]]), ensembl = d16[[2]], cell_type = d16[[3]],
  contrast_logFC = num(24), contrast_adj_p = num(28), contrast_logFC_cellranger = num(29), contrast_adj_p_cellranger = num(33),
  hfpef_logFC = num(34), hfpef_adj_p = num(38), hfpef_adj_p_cellranger = num(43),
  dcm_logFC = num(44), dcm_adj_p = num(48), dcm_adj_p_cellranger = num(53),
  bg_max = pmax(num(16), num(17), num(18), num(19), na.rm = TRUE)) %>% filter(!is.na(gene))
# the published table lists significant contrasts only; assert that, so the set is what the paper reports
cat(sprintf("\nSupplemental Table 16: %d rows; contrast adj. P range CellBender %.4g to %.4g, CellRanger %.4g to %.4g; missing %d / %d\n", nrow(dc),
            min(dc$contrast_adj_p, na.rm = TRUE), max(dc$contrast_adj_p, na.rm = TRUE), min(dc$contrast_adj_p_cellranger, na.rm = TRUE),
            max(dc$contrast_adj_p_cellranger, na.rm = TRUE), sum(is.na(dc$contrast_adj_p)), sum(is.na(dc$contrast_adj_p_cellranger))))
stopifnot(all(dc$contrast_adj_p < 0.05, na.rm = TRUE), all(dc$contrast_adj_p_cellranger < 0.05, na.rm = TRUE))
dc <- dc %>% filter(is.finite(contrast_logFC), is.finite(hfpef_logFC), is.finite(dcm_logFC))
dc <- dc %>% mutate(class = case_when(
  hfpef_adj_p < 0.05 & hfpef_adj_p_cellranger < 0.05 & !(dcm_adj_p < 0.05 & dcm_adj_p_cellranger < 0.05) ~ "changed in HFpEF only",
  !(hfpef_adj_p < 0.05 & hfpef_adj_p_cellranger < 0.05) & dcm_adj_p < 0.05 & dcm_adj_p_cellranger < 0.05 ~ "changed in DCM only",
  hfpef_adj_p < 0.05 & hfpef_adj_p_cellranger < 0.05 & sign(hfpef_logFC) != sign(dcm_logFC) ~ "changed in both, opposite directions",
  hfpef_adj_p < 0.05 & hfpef_adj_p_cellranger < 0.05 ~ "changed in both, same direction, different size",
  TRUE ~ "contrast only"))
write_csv(dc, file.path(DIR, "hfpef_vs_dcm_contrast.csv"))
cat("\nSupplemental Table 16: genes whose HFpEF and DCM responses differ, by cell type and class\n")
print(as.data.frame(dc %>% count(cell_type, class) %>% pivot_wider(names_from = class, values_from = n, values_fill = 0) %>%
  mutate(total = rowSums(across(where(is.numeric)))) %>% arrange(desc(total))), row.names = FALSE)
cat(sprintf("\ncardiomyocyte contrast genes: %d; with background heuristic <= 0.10 in all four groups: %d\n",
            sum(dc$cell_type == "Cardiomyocyte"), sum(dc$cell_type == "Cardiomyocyte" & (is.na(dc$bg_max) | dc$bg_max <= 0.10))))
cat(sprintf("correlation of HFpEF and DCM effects across cardiomyocyte contrast genes: %.3f\n",
            with(dc[dc$cell_type == "Cardiomyocyte", ], cor(hfpef_logFC, dcm_logFC, method = "spearman"))))
message("\nWrote data/external/hahn2026/celltype_effects.csv and hfpef_vs_dcm_contrast.csv")
