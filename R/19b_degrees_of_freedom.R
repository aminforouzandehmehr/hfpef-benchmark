# =========================================================
# 19b. DEGREES OF FREEDOM FOR EVERY RESAMPLED QUANTITY
#
# A resampling SD from a handful of animals is itself uncertain. Where the
# calibration (R/24) favors a t multiplier, its degrees of freedom are
#   one cohort        animals minus group x sex strata
#   a cohort pair     the smaller of the two
#   a consensus       Satterthwaite: (sum v_i)^2 / sum(v_i^2 / df_i), where v_i is
#                     cohort i's share of the consensus effect's sampling
#                     variance (mean over genes of the variance of its
#                     sex-stratified mean difference)
# Written to results/degrees_of_freedom.csv and read by R/18b.
#
# Run from repo root:  Rscript R/19b_degrees_of_freedom.R
# =========================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(tibble); library(purrr); library(readxl) })
PROJ <- getwd(); RES <- file.path(PROJ, "results")
s <- readLines(file.path(PROJ, "R/13_hfdlname_four_cohorts.R"))
eval(parse(text = paste(s[1:(grep("^COHORTS <- list", s)[1] - 1)], collapse = "\n")), envir = globalenv())
with_sex <- function(x, a, b) { x$sex_ct <- a; x$sex_ds <- b; x }
CO <- list(GSE284354 = with_sex(load_GSE284354(), c("M","M","F","F"), c("M","M","F","F")),
           GSE180065 = { x <- load_GSE180065(); with_sex(x, rep("M", length(x$ct)), rep("M", length(x$ds))) },
           `GSE194151 unflagged` = GSE194151_set("unflagged"), `GSE194151 as deposited` = GSE194151_set("as deposited"),
           `GSE194151 females only` = GSE194151_set("females only"),
           GSE236584 = { x <- load_GSE236584(); with_sex(x, rep("M", length(x$ct)), rep("M", length(x$ds))) })
one <- function(x) {
  st <- intersect(unique(x$sex_ct), unique(x$sex_ds)); S <- length(st); v <- 0; ss <- 0; dfw <- 0
  L <- x$L[rowSums(x$L[, c(x$ct, x$ds)] > 0) >= 2, ]
  for (k in st) for (arm in c("ct", "ds")) { cc <- x[[arm]][x[[paste0("sex_", arm)]] == k]; n <- length(cc)
    r <- L[, cc, drop = FALSE] - rowMeans(L[, cc, drop = FALSE]); ss <- ss + rowSums(r^2); dfw <- dfw + (n - 1) }
  s2 <- ss / dfw                                           # pooled within-stratum variance per gene
  w <- sum(vapply(st, function(k) 1 / sum(x$sex_ct == k) + 1 / sum(x$sex_ds == k), 1)) / S^2
  tibble(animals = length(x$ct) + length(x$ds), strata = 2 * S, df = dfw, effect_variance = mean(s2) * w)
}
tab <- imap_dfr(CO, function(x, n) bind_cols(tibble(cohort = n), one(x)))
satt <- function(names) { v <- tab$effect_variance[match(names, tab$cohort)] / length(names)^2; d <- tab$df[match(names, tab$cohort)]
  sum(v)^2 / sum(v^2 / d) }
cons <- tibble(consensus = c("primary: 3 label-resolved cohorts", "sensitivity: GSE194151 as deposited", "sensitivity: GSE194151 females only",
                             "sensitivity: 4 cohorts, GSE236584 as deposited", "sensitivity: 4 cohorts, GSE236584 reversed"),
  df = c(satt(c("GSE284354", "GSE180065", "GSE194151 unflagged")), satt(c("GSE284354", "GSE180065", "GSE194151 as deposited")),
         satt(c("GSE284354", "GSE180065", "GSE194151 females only")),
         satt(c("GSE284354", "GSE180065", "GSE194151 unflagged", "GSE236584")), satt(c("GSE284354", "GSE180065", "GSE194151 unflagged", "GSE236584"))))
write_csv(bind_rows(tab %>% transmute(kind = "cohort", name = cohort, animals, strata, df, effect_variance),
                    cons %>% transmute(kind = "consensus", name = consensus, df)), file.path(RES, "degrees_of_freedom.csv"))
print(as.data.frame(tab %>% mutate(effect_variance = signif(effect_variance, 3))), row.names = FALSE)
print(as.data.frame(cons %>% mutate(df = round(df, 1))), row.names = FALSE)
