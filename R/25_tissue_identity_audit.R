# =========================================================
# 25. TISSUE-IDENTITY AUDIT OF EVERY COHORT
#
# Why this exists: the interval calibration (R/24) estimated a noise model from
# GSE194151 and found that one component carried ~90% of the within-group
# variance, loading on albumin, apolipoproteins and major urinary proteins.
# That is a liver transcript programme inside libraries annotated as heart.
# Before any cohort is used as a reference, each sample is therefore screened
# for non-cardiac RNA with gene lists defined OUTSIDE this project.
#
# PART A  every cohort, every sample:
#   liver share    percent of the linear-scale library carried by liver-specific
#                  genes (union of two published tissue-specificity lists in
#                  MSigDB C2: HSIAO_LIVER_SPECIFIC_GENES and SU_LIVER)
#   Alb : Myh6     albumin relative to the main cardiac myosin, a unit-free
#                  ratio that is comparable across normalizations
#   flag           liver share above FLAG_FOLD x the cohort median AND Alb above
#                  FLAG_ALB of Myh6. This screen was introduced after initial
#                  exploration identified liver-associated variation. The same
#                  rule is applied to all cohorts without disease labels.
#
# PART B  GSE194151 only (the one cohort where flagged samples are numerous):
#   library size, detected genes and cardiac share by flag; whether the flag
#   tracks sex, diet or sample numbering; and how the estimated disease effect
#   and its agreement with the other cohorts change under three sample sets
#   (as deposited / unflagged samples / females only).
#
# Nothing is removed or regressed here. The script reports; R/18 and R/19 take
# the sample set as an explicit, named option.
#
# Run from repo root:  Rscript R/25_tissue_identity_audit.R
# =========================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(purrr); library(GSVA); library(msigdbr); library(readxl)
})
PROJ <- getwd(); RES <- file.path(PROJ, "results")
for (f in c("R/12_pathway_collection_robustness.R", "R/13_hfdlname_four_cohorts.R")) {
  s <- readLines(file.path(PROJ, f))
  cut <- grep(if (grepl("^R/12", f)) "^cur <- read_csv" else "^COHORTS <- list", s)[1]
  eval(parse(text = paste(s[1:(cut - 1)], collapse = "\n")), envir = globalenv())
}
FLAG_FOLD <- 5; FLAG_ALB <- 0.01

cg <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CGP")
LIVER <- unique(toupper(cg$gene_symbol[cg$gs_name %in% c("HSIAO_LIVER_SPECIFIC_GENES", "SU_LIVER")]))
CARDIAC <- c("MYH6", "TNNT2", "ACTC1", "MYL2", "MYL3", "TTN", "MB", "ATP2A2", "PLN", "TNNI3")
message(sprintf("liver-specific list: %d human symbols (Hsiao 2001 + Su 2004, MSigDB C2)", length(LIVER)))

# ---------------------------------------------------------
# PART A. Every cohort
# ---------------------------------------------------------
dbdb <- local({
  L <- readRDS(file.path(PROJ, "data/processed/expr_dbdbAldo_log.rds"))
  m <- read.csv(file.path(PROJ, "data/processed/samples_dbdbAldo.csv"), stringsAsFactors = FALSE)
  id <- sprintf("%03d", m$sample); id[!id %in% colnames(L)] <- as.character(m$sample)[!id %in% colnames(L)]
  stopifnot(all(id %in% colnames(L)))
  rownames(L) <- toupper(rownames(L))
  list(L = L, ct = id[m$treatment == "Control"], ds = id[m$treatment == "HFpEF"])
})
COH <- list(
  `HFD+L-NAME | GSE284354` = load_GSE284354(), `HFD+L-NAME | GSE180065` = load_GSE180065(),
  `HFD+L-NAME | GSE194151` = load_GSE194151(), `HFD+L-NAME | GSE236584` = load_GSE236584(),
  `db/db+Aldo | GSE284354` = dbdb)
for (p in ALL_PAIRS) if (p$model != "HFD+L-NAME") {
  COH[[paste(p$model, p$a, sep = " | ")]] <- p$fa(); COH[[paste(p$model, p$b, sep = " | ")]] <- p$fb()
}

per_sample <- function(nm, x) {
  L <- x$L[, c(x$ct, x$ds), drop = FALSE]; lin <- 2^L - 1; tot <- colSums(lin)
  g <- intersect(LIVER, rownames(L)); cg_ <- intersect(CARDIAC, rownames(L))
  one <- function(s) if (s %in% rownames(L)) lin[s, ] else rep(NA_real_, ncol(L))
  tibble(model = sub(" \\| .*$", "", nm), cohort = sub("^.* \\| ", "", nm), sample = colnames(L),
         group = ifelse(colnames(L) %in% x$ct, "control", "disease"),
         liver_genes_present = length(g),
         liver_share_pct = 100 * colSums(lin[g, , drop = FALSE]) / tot,
         cardiac_share_pct = 100 * colSums(lin[cg_, , drop = FALSE]) / tot,
         alb_to_myh6 = one("ALB") / one("MYH6"))
}
aud <- imap_dfr(COH, function(x, nm) per_sample(nm, x)) %>%
  group_by(model, cohort) %>%
  mutate(liver_fold_vs_median = liver_share_pct / median(liver_share_pct),
         flagged = liver_fold_vs_median > FLAG_FOLD & alb_to_myh6 > FLAG_ALB) %>% ungroup()
# GSE194151: when 12 of 30 samples are affected the cohort median is still a clean sample,
# so the fold rule works; assert that rather than assume it
stopifnot(median(aud$liver_share_pct[aud$cohort == "GSE194151"]) < 1)
write_csv(aud, file.path(RES, "tissue_identity_per_sample.csv"))

summ <- aud %>% group_by(model, cohort) %>%
  summarise(n = n(), flagged_control = sum(flagged & group == "control"),
            flagged_disease = sum(flagged & group == "disease"), n_flagged = sum(flagged),
            liver_share_median = median(liver_share_pct),
            max_fold_unflagged = max(liver_fold_vs_median[!flagged]),
            min_fold_flagged = if (any(flagged)) min(liver_fold_vs_median[flagged]) else NA_real_,
            alb_to_myh6_max_unflagged = max(alb_to_myh6[!flagged], na.rm = TRUE), .groups = "drop")
write_csv(summ, file.path(RES, "tissue_identity_summary.csv"))
cat("\n================ PART A: liver-specific RNA by cohort ================\n")
print(as.data.frame(summ %>% mutate(across(where(is.numeric), ~signif(.x, 3)))), row.names = FALSE)
cat("\nflagged samples:\n")
print(as.data.frame(aud %>% filter(flagged) %>%
  transmute(cohort, model, sample, group, liver_share_pct = round(liver_share_pct, 2),
            fold = round(liver_fold_vs_median, 1), alb_to_myh6 = signif(alb_to_myh6, 3),
            cardiac_share_pct = round(cardiac_share_pct, 2))), row.names = FALSE)

# ---------------------------------------------------------
# PART B. GSE194151 in detail (from the deposited counts)
# ---------------------------------------------------------
d <- suppressMessages(read_tsv(file.path(PROJ, "data/external/GSE194151_counts.txt.gz"),
                               show_col_types = FALSE, progress = FALSE))
m <- as.matrix(d[, -1]); sym <- from_ens(as.character(d[[1]])); lib <- colSums(m)
x <- load_GSE194151()
meta <- tibble(sample = colnames(m)) %>%
  mutate(sex = ifelse(grepl("^YF", sample), "F", "M"),
         diet = ifelse(sample %in% x$ct, "control", "HFD+L-NAME"),
         library_millions = lib / 1e6, genes_detected = colSums(m > 0),
         liver_share_pct = 100 * colSums(m[which(sym %in% LIVER), , drop = FALSE]) / lib,
         alb_pct = 100 * m[which(sym == "ALB")[1], ] / lib,
         cardiac_share_pct = 100 * colSums(m[which(sym %in% CARDIAC), , drop = FALSE]) / lib,
         mito_share_pct = 100 * colSums(m[grepl("^MT-", sym), , drop = FALSE]) / lib,
         ddx3y_cpm = 1e6 * m[which(sym == "DDX3Y")[1], ] / lib) %>%
  left_join(aud %>% filter(cohort == "GSE194151") %>% select(sample, flagged), by = "sample")
write_csv(meta, file.path(RES, "tissue_identity_GSE194151.csv"))
cat("\n================ PART B: GSE194151 ================\n")
cat("flag by sex and diet:\n"); print(table(flag = meta$flagged, paste(meta$sex, meta$diet)))
print(as.data.frame(meta %>% group_by(flagged) %>%
  summarise(n = n(), library_millions = median(library_millions), genes_detected = median(genes_detected),
            liver_share_pct = median(liver_share_pct), alb_pct = median(alb_pct),
            cardiac_share_pct = median(cardiac_share_pct), mito_share_pct = median(mito_share_pct),
            .groups = "drop") %>% mutate(across(where(is.numeric), ~signif(.x, 3)))), row.names = FALSE)
cat(sprintf("library size, flagged / unflagged medians: %.2f-fold\n",
            median(meta$library_millions[meta$flagged]) / median(meta$library_millions[!meta$flagged])))
cat(sprintf("cardiac share, flagged / unflagged medians: %.2f-fold\n",
            median(meta$cardiac_share_pct[meta$flagged]) / median(meta$cardiac_share_pct[!meta$flagged])))
cat("unflagged males:", paste(meta$sample[!meta$flagged & meta$sex == "M"], collapse = ", "), "\n")

# --- consequences for the estimated disease effect ---
sex_effect <- function(M, x, ic = seq_along(x$ct), id = seq_along(x$ds)) {
  ct <- x$ct[ic]; ds <- x$ds[id]; sc <- x$sex_ct[ic]; sd <- x$sex_ds[id]
  st <- intersect(unique(sc), unique(sd))
  e <- vapply(st, function(k) rowMeans(M[, ds[sd == k], drop = FALSE]) - rowMeans(M[, ct[sc == k], drop = FALSE]),
              numeric(nrow(M)))
  if (is.null(dim(e))) e <- matrix(e, ncol = 1)
  setNames(rowMeans(e), rownames(M))
}
sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))
sub194 <- function(keep) {
  y <- x; kc <- x$ct %in% keep; kd <- x$ds %in% keep
  y$ct <- x$ct[kc]; y$ds <- x$ds[kd]
  y$sex_ct <- ifelse(grepl("^YF", y$ct), "F", "M"); y$sex_ds <- ifelse(grepl("^YF", y$ds), "F", "M"); y
}
fl <- meta$sample[meta$flagged]; allS <- meta$sample
SETS <- list(`as deposited (15 v 15)` = sub194(allS),
             `unflagged samples (9 v 9)` = sub194(setdiff(allS, fl)),
             `females only (7 v 7)` = sub194(meta$sample[meta$sex == "F"]),
             `flagged males only (6 v 6)` = sub194(fl),
             `unflagged males only (2 v 2)` = sub194(meta$sample[!meta$flagged & meta$sex == "M"]))
gk <- rownames(x$L)[rowSums(x$L > 0) >= 2]
EFF <- sapply(SETS, function(y) sex_effect(x$L[gk, ], y))
cat("\nSpearman correlation between GSE194151 gene-level disease effects under each sample set:\n")
print(round(cor(EFF, method = "spearman"), 3))
liv <- intersect(LIVER, gk)
cat(sprintf("\nshare of the squared disease effect carried by the %d liver-specific genes (of %d genes):\n", length(liv), length(gk)))
print(round(100 * colSums(EFF[liv, ]^2) / colSums(EFF^2), 1))

OTH <- list(GSE284354 = { y <- load_GSE284354(); y$sex_ct <- c("M","M","F","F"); y$sex_ds <- c("M","M","F","F"); y },
            GSE180065 = { y <- load_GSE180065(); y$sex_ct <- rep("M", length(y$ct)); y$sex_ds <- rep("M", length(y$ds)); y })
cur <- suppressMessages(read_csv(file.path(PROJ, "data/genesets/pathway_gene_sets.csv"), show_col_types = FALSE)) %>%
  mutate(gene_symbol = toupper(gene_symbol))
HALL <- { h <- msigdbr(species = "Mus musculus", collection = "H"); split(toupper(h$gene_symbol), h$gs_name) }
run_ssgsea <- function(mat, gs) { gs <- lapply(gs, function(g) intersect(g, rownames(mat))); gs <- gs[lengths(gs) >= 5]
  suppressWarnings(GSVA::gsva(GSVA::ssgseaParam(exprData = mat, geneSets = gs), verbose = FALSE)) }
rows <- list(); HEFF <- list()
for (on in names(OTH)) {
  o <- OTH[[on]]; g <- intersect(rownames(o$L), rownames(x$L))
  g <- g[rowSums(o$L[g, ] > 0) >= 2 & rowSums(x$L[g, ] > 0) >= 2]
  so <- run_ssgsea(o$L[g, c(o$ct, o$ds)], HALL); sx <- run_ssgsea(x$L[g, ], HALL)
  pw <- intersect(rownames(so), rownames(sx)); eo <- sex_effect(o$L[g, ], o); ho <- sex_effect(so[pw, ], o)
  for (sn in names(SETS)[1:3]) {
    y <- SETS[[sn]]
    rows[[length(rows) + 1]] <- tibble(pair = paste(on, "vs GSE194151"), sample_set = sn,
      gene_rho = sp(eo, sex_effect(x$L[g, ], y)), gene_rho_excl_liver_genes = {
        k <- setdiff(g, LIVER); sp(eo[k], sex_effect(x$L[k, ], y)) },
      hallmark_rho = sp(ho, sex_effect(sx[pw, ], y)))
    if (on == "GSE284354") HEFF[[sn]] <- sex_effect(sx[pw, ], y)
  }
}
cons <- bind_rows(rows)
write_csv(cons, file.path(RES, "tissue_identity_consequences.csv"))
cat("\nagreement of GSE194151 with the other two cohorts under each sample set:\n")
print(as.data.frame(cons %>% mutate(across(where(is.numeric), ~round(.x, 3)))), row.names = FALSE)

H3 <- do.call(cbind, HEFF)
chg <- tibble(pathway = sub("^HALLMARK_", "", rownames(H3)), as_deposited = H3[, 1], unflagged = H3[, 2],
              females_only = H3[, 3]) %>%
  mutate(sign_flip = sign(as_deposited) != sign(unflagged), shift = unflagged - as_deposited) %>%
  arrange(desc(abs(shift)))
write_csv(chg, file.path(RES, "tissue_identity_hallmark_shift.csv"))
cat(sprintf("\nHallmark disease effects in GSE194151, as deposited vs unflagged: rho = %.3f; %d of %d change sign\n",
            sp(chg$as_deposited, chg$unflagged), sum(chg$sign_flip), nrow(chg)))
print(as.data.frame(head(chg, 12) %>% mutate(across(where(is.numeric), ~round(.x, 4)))), row.names = FALSE)

# male vs female response inside the cohort (rung R0 of R/19)
mf <- function(males) sp(sex_effect(x$L[gk, ], sub194(males)), EFF[, "females only (7 v 7)"])
cat(sprintf("\nmale vs female response, gene level: all males %.3f | flagged males %.3f | unflagged males (2 v 2) %.3f\n",
            mf(meta$sample[meta$sex == "M"]), mf(fl), mf(meta$sample[!meta$flagged & meta$sex == "M"])))
message("\nWrote results/tissue_identity_*.csv")
