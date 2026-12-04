# =========================================================
# 28c. One summary table for the GSE194151 sample selection and sex weighting analysis
#
# Reads the results of R/28a (cross-laboratory concordance) and R/28b (programs, oxidative
# phosphorylation, consensus against human references) and writes ONE table with one row per
# version of GSE194151. This is the supplementary table of the revision.
#
# RUN (from the repository root, after R/28a and R/28b):  Rscript R/28c_gse194151_sensitivity_summary.R
# WRITES results/gse194151_sensitivity_summary.csv
# =========================================================
library(dplyr)
library(readr)
library(tidyr)

results_folder <- file.path(getwd(), "results")

# A small helper: "estimate (lower to upper)" with two decimals
as_text <- function(estimate, lower, upper) sprintf("%.2f (%.2f to %.2f)", estimate, lower, upper)

# ---- 1. Concordance of GSE194151 with the other two cohorts at the Hallmark level (from R/28a)
concordance <- read_csv(file.path(results_folder, "gse194151_variants_concordance.csv"), show_col_types = FALSE)
concordance <- concordance %>%
  filter(level == "Hallmark 50") %>%
  mutate(
    version = recode(labels,
      "GSE194151 unflagged (primary)"            = "unflagged, equal weights (primary)",
      "GSE194151 unflagged, animal-weighted"     = "unflagged, animal-weighted",
      "GSE194151 as deposited"                   = "all 30, equal weights",
      "GSE194151 as deposited, animal-weighted"  = "all 30, animal-weighted",
      "GSE194151 females only"                   = "females only",
      "GSE194151 males only (as deposited)"      = "males only (as deposited)"),
    text = as_text(rho, lo, hi)) %>%
  select(version, partner = cohort_a, text) %>%
  pivot_wider(names_from = partner, values_from = text, names_prefix = "Hallmark concordance with ")

# ---- 2. Number of stable programs and how many of the primary nine stay stable (from R/28b)
stability <- read_csv(file.path(results_folder, "gse194151_variants_program_stability.csv"), show_col_types = FALSE)
programs <- stability %>%
  group_by(version = variant) %>%
  summarise(stable_programs_of_50 = sum(stable),
            primary_nine_still_stable = sum(stable & in_primary_nine),
            .groups = "drop")

# ---- 3. Oxidative phosphorylation on the program scale (own genes, and genes shared with human bulk and nuclear RNA)
oxphos <- read_csv(file.path(results_folder, "gse194151_variants_oxphos.csv"), show_col_types = FALSE) %>%
  filter(background %in% c("own", "mouse and human, all nuclei")) %>%
  mutate(text = as_text(r_rb, lo, hi),
         column = ifelse(background == "own", "OxPhos, own genes", "OxPhos, genes shared with human pooled nuclei")) %>%
  select(version = variant, column, text) %>%
  pivot_wider(names_from = column, values_from = text)

# ---- 4. Consensus of the three cohorts against human bulk and nuclear RNA (from R/28b)
consensus <- read_csv(file.path(results_folder, "gse194151_variants_reference_dependence.csv"), show_col_types = FALSE) %>%
  filter(dataset == "consensus of the three cohorts",
         statistic %in% c("bulk|gene", "nuc_all|gene", "bulk|program", "nuc_all|program",
                          "common nuc_all|program, nuclear minus bulk")) %>%
  mutate(text = as_text(rho, lo, hi),
         column = recode(statistic,
           "bulk|gene" = "Consensus vs human bulk RNA, gene level",
           "nuc_all|gene" = "Consensus vs human nuclear RNA, gene level",
           "bulk|program" = "Consensus vs human bulk RNA, Hallmark programs",
           "nuc_all|program" = "Consensus vs human nuclear RNA, Hallmark programs",
           "common nuc_all|program, nuclear minus bulk" = "Nuclear minus bulk, Hallmark programs, common genes")) %>%
  select(version = variant, column, text) %>%
  pivot_wider(names_from = column, values_from = text)

# ---- 5. Join and order the rows
order_of_versions <- c("unflagged, equal weights (primary)", "unflagged, animal-weighted", "females only",
                       "all 30, equal weights", "all 30, animal-weighted", "males only (as deposited)")
summary_table <- concordance %>%
  left_join(programs, by = "version") %>%
  left_join(oxphos, by = "version") %>%
  left_join(consensus, by = "version") %>%
  mutate(heart_libraries_only = version %in% order_of_versions[1:3]) %>%
  arrange(match(version, order_of_versions))

write_csv(summary_table, file.path(results_folder, "gse194151_sensitivity_summary.csv"))
print(as.data.frame(summary_table), right = FALSE)
