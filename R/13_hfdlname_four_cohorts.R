# =========================================================
# 13. HFD+L-NAME ACROSS FOUR INDEPENDENT COHORTS
#
# The five-pair benchmark in R/11 mixes five different diseases, so a reader
# can object that it measures differences between models rather than between
# laboratories. Four laboratories have now deposited the same model:
#
#   GSE284354  Hegyi et al.; GEO submitter Univ. Washington   ctrl 4 / HFpEF 4 (2M+2F each; whole heart)
#   GSE180065  Sun et al. 2024; Capital Medical Univ.         ctrl 5 / HFpEF 10 (male; 5w and 7w pooled)
#   GSE194151  UCLA                                           ctrl 15 / HFpEF 15 (8M+7F each)
#   GSE236584  Army Medical Univ., Chongqing                  ctrl 6 / HFpEF 6 (male, 5 weeks)
# (institutions are the GEO contact records; GSE180065 is NOT the original
#  model paper's deposit - that model protocol is Schiattarella et al. 2019)
#
# That gives six pairwise cross-laboratory comparisons of ONE model, which
# separates "this model does not reproduce" from "these two deposits disagree",
# and - because GSE194151 is 15 v 15 - tests directly whether four mice per arm
# was the binding constraint.
#
# PART A is an independence audit. GSE285966 looked like an independent
# db/db+Aldo replicate and turned out to be the same 15 animals as GSE284354;
# a raw profile correlation did NOT reveal it (matched and mismatched animals
# correlate almost equally) because the common expression baseline dominates. The
# test that works is the correlation of per-sample residuals from each cohort's
# own mean. Every cohort pair here is screened that way before any of it is believed.
#
# PART B repeats the R/12 measurement (gene level, and pathway level under
# three collections) on all six pairs, with the pairwise gene universes used
# everywhere else in this project.
#
# NOTE FOR THIS RELEASE. Other scripts reuse only the top of this file: the loaders of the four
# HFD+L-NAME cohorts, up to the line `COHORTS <- list(...)`. The rest is the original analysis.
# It is not part of the run order.
#
# Run from repo root:  Rscript R/13_hfdlname_four_cohorts.R
# =========================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(purrr); library(GSVA); library(msigdbr); library(readxl)
})

PROJ <- getwd()
stopifnot(dir.exists(file.path(PROJ, "R")))
RES  <- file.path(PROJ, "results"); dir.create(RES, showWarnings = FALSE)
N_BOOT <- 2000; N_PERM <- 5000

# helpers + ens2sym + fetch, reused verbatim from R/11
src <- readLines(file.path(PROJ, "R/11_generality_across_models.R"))
eval(parse(text = paste(src[1:(grep("^sets <- read_csv", src)[1] - 1)], collapse = "\n")),
     envir = globalenv())

# ---------------------------------------------------------
# Loaders, one per cohort, all returning log matrices in symbol space
# ---------------------------------------------------------
.hfd_workbook <- function() as.data.frame(suppressMessages(
  read_excel(gse284354_workbook())))

load_GSE284354 <- function() {
  e <- .hfd_workbook()
  ct <- c("1", "2", "3", "4"); ds <- c("5", "6", "7", "8")
  m <- as.matrix(e[, c(ct, ds)]); mode(m) <- "numeric"
  rownames(m) <- toupper(trimws(as.character(e$symbol)))
  list(L = collapse_symbols(lplain(m)), ct = ct, ds = ds)
}

load_GSE180065 <- function() {
  e <- .hfd_workbook()
  id2sym <- setNames(toupper(trimws(as.character(e$symbol))), as.character(e$GeneID))
  fs <- list.files(gse180065_folder(),
                   pattern = "^GSM.*\\.txt\\.gz$", full.names = TRUE)
  stopifnot(length(fs) == 15)
  long <- map_dfr(fs, function(f) {
    d <- suppressMessages(read_tsv(f, show_col_types = FALSE, progress = FALSE))
    tibble(gene_id = as.character(d[[1]]), value = as.numeric(d[[2]]),
           sample = sub("^(GSM[0-9]+)_.*$", "\\1", basename(f)))
  })
  meta <- tibble(file = basename(fs),
                 sample = sub("^(GSM[0-9]+)_.*$", "\\1", basename(fs))) %>%
    mutate(grp = if_else(grepl("_con-", file), "Control", "HFpEF"))
  w <- long %>% mutate(symbol = unname(id2sym[gene_id])) %>%
    filter(!is.na(symbol), symbol != "", symbol != "NA") %>%
    group_by(symbol, sample) %>%
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = sample, values_from = value)
  m <- as.matrix(w[, -1]); rownames(m) <- w$symbol
  list(L = collapse_symbols(lplain(m)),
       ct = meta$sample[meta$grp == "Control"], ds = meta$sample[meta$grp == "HFpEF"])
}

load_GSE194151 <- function() {
  f <- fetch(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194151/suppl/",
                    "GSE194151_HFpEF_B6.mm10_Ensembl97.kallisto_counts.txt.gz"),
             "GSE194151_counts.txt.gz")
  d <- suppressMessages(read_tsv(f, show_col_types = FALSE, progress = FALSE))
  ct <- c(paste0("YF", c(2:8)), paste0("Y", 1:8))                       # control diet
  ds <- c(paste0("YF", c(9, 11, 12, 13, 15, 18, 20)),                   # HFD + L-NAME
          paste0("Y", c(10, 11, 12, 13, 14, 16, 47, 49)))
  stopifnot(all(c(ct, ds) %in% colnames(d)), length(ct) == 15, length(ds) == 15)
  m <- as.matrix(d[, c(ct, ds)]); rownames(m) <- from_ens(as.character(d[[1]]))
  list(L = collapse_symbols(lcpm(m)), ct = ct, ds = ds)
}

load_GSE236584 <- function() {
  f <- fetch(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236584/suppl/",
                    "GSE236584_HFpEF_CON_bulk_RNA-seq.txt.gz"),
             "GSE236584_bulk.txt.gz")
  d <- suppressMessages(read_tsv(f, show_col_types = FALSE, progress = FALSE))
  ct <- paste0("Count_ con-", 1:6); ds <- paste0("Count_ HF-", 1:6)
  stopifnot(all(c(ct, ds) %in% colnames(d)))
  m <- as.matrix(d[, c(ct, ds)]); mode(m) <- "numeric"
  rownames(m) <- toupper(trimws(as.character(d$symbol)))
  cn <- c(paste0("con", 1:6), paste0("HF", 1:6)); colnames(m) <- cn
  list(L = collapse_symbols(lcpm(m)), ct = cn[1:6], ds = cn[7:12])
}

# Tissue-identity flags written by R/25 (liver-specific RNA in libraries annotated as heart).
# In GSE194151, 12 of the 16 male libraries are flagged. Analyses that follow take the sample
# set as a named choice: "unflagged" (primary), "as deposited", or "females only".
flagged_samples <- function(cohort) {
  f <- file.path(PROJ, "results/tissue_identity_per_sample.csv")
  if (!file.exists(f)) stop("run R/25_tissue_identity_audit.R first")
  a <- suppressMessages(read_csv(f, show_col_types = FALSE))
  a$sample[a$cohort == cohort & a$model == "HFD+L-NAME" & a$flagged]
}
GSE194151_set <- function(which = c("unflagged", "as deposited", "females only")) {
  which <- match.arg(which); x <- load_GSE194151()
  drop <- switch(which, unflagged = flagged_samples("GSE194151"), `as deposited` = character(0),
                 `females only` = grep("^YF", c(x$ct, x$ds), value = TRUE, invert = TRUE))
  x$ct <- setdiff(x$ct, drop); x$ds <- setdiff(x$ds, drop)
  x$L <- x$L[, c(x$ct, x$ds), drop = FALSE]
  x$sex_ct <- ifelse(grepl("^YF", x$ct), "F", "M"); x$sex_ds <- ifelse(grepl("^YF", x$ds), "F", "M")
  x
}

COHORTS <- list(GSE284354 = load_GSE284354, GSE180065 = load_GSE180065,
                GSE194151 = load_GSE194151, GSE236584 = load_GSE236584)

message("loading four cohorts ...")
DAT <- lapply(names(COHORTS), function(n) {
  x <- COHORTS[[n]]()
  message(sprintf("  %-10s %6d symbols  ctrl %2d  HFpEF %2d",
                  n, nrow(x$L), length(x$ct), length(x$ds)))
  x
})
names(DAT) <- names(COHORTS)

# =========================================================
# PART A. INDEPENDENCE AUDIT
#
# For every ordered pair of cohorts, correlate each sample's residual
# (sample minus its own cohort's gene mean) against every sample of the other
# cohort. Independent cohorts give a background near zero. A shared animal
# shows up as an outlier near the within-animal value seen for GSE285966
# (median 0.77 there, against -0.06 for mismatched animals; computed in R/20).
# =========================================================
message("\n=== PART A: independence audit ===")
audit <- list()
cn <- names(DAT)
for (i in seq_along(cn)) for (j in seq_along(cn)) {
  if (j <= i) next
  A <- DAT[[i]]$L; B <- DAT[[j]]$L
  g <- intersect(rownames(A), rownames(B))
  g <- g[rowSums(A[g, , drop = FALSE] > 0) >= 2 & rowSums(B[g, , drop = FALSE] > 0) >= 2]
  Ar <- A[g, , drop = FALSE]; Br <- B[g, , drop = FALSE]
  Ar <- Ar - rowMeans(Ar);    Br <- Br - rowMeans(Br)
  keep <- apply(Ar, 1, sd) > 0 & apply(Br, 1, sd) > 0
  M <- suppressWarnings(cor(Ar[keep, ], Br[keep, ], method = "spearman"))
  audit[[length(audit) + 1]] <- tibble(
    cohort_a = cn[i], cohort_b = cn[j], n_genes = sum(keep),
    n_pairs = length(M), max_rho = max(M), median_rho = median(M),
    q99 = quantile(M, 0.99)[[1]],
    flagged = sum(M > 0.5))
  message(sprintf("  %-10s vs %-10s  %5d genes | max cross-sample rho %+.3f | median %+.3f | > 0.5: %d",
                  cn[i], cn[j], sum(keep), max(M), median(M), sum(M > 0.5)))
}
aud <- bind_rows(audit)
write_csv(aud, file.path(RES, "hfdlname_independence_audit.csv"))
if (any(aud$flagged > 0))
  warning("AUDIT: possible shared samples between cohorts - inspect before use")

# =========================================================
# PART B. SIX PAIRWISE COMPARISONS UNDER THREE COLLECTIONS
# =========================================================
cur <- read_csv(file.path(PROJ, "data/genesets/pathway_gene_sets.csv"),
                show_col_types = FALSE) %>% mutate(gene_symbol = toupper(gene_symbol))
msig <- function(coll, sub = NULL) {
  d <- if (is.null(sub)) msigdbr(species = "Mus musculus", collection = coll)
       else msigdbr(species = "Mus musculus", collection = coll, subcollection = sub)
  split(toupper(d$gene_symbol), d$gs_name)
}
COLLECTIONS <- list(
  `Curated 8`   = split(cur$gene_symbol, cur$pathway_id),
  `Hallmark 50` = msig("H"),
  `GO BP`       = { g <- msig("C5", "GO:BP"); g[lengths(g) >= 15 & lengths(g) <= 500] })

run_ssgsea <- function(mat, gs) {
  gs <- lapply(gs, function(g) intersect(g, rownames(mat)))
  gs <- gs[lengths(gs) >= 5]
  suppressWarnings(GSVA::gsva(GSVA::ssgseaParam(exprData = mat, geneSets = gs), verbose = FALSE))
}
spear <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))
summarise_pair <- function(x, y) {
  r  <- spear(x, y)
  bs <- replicate(N_BOOT, { i <- sample.int(length(x), length(x), replace = TRUE)
                            spear(x[i], y[i]) })
  ci <- quantile(bs, c(0.025, 0.975), na.rm = TRUE)
  pp <- (1 + sum(abs(replicate(N_PERM, spear(x, sample(y)))) >= abs(r))) / (N_PERM + 1)
  list(rho = r, lo = ci[[1]], hi = ci[[2]], p = pp)
}

message("\n=== PART B: six pairwise comparisons ===")
out <- list()
for (i in seq_along(cn)) for (j in seq_along(cn)) {
  if (j <= i) next
  A <- DAT[[i]]; B <- DAT[[j]]
  message("\n--- ", cn[i], " vs ", cn[j], " ---")
  g <- intersect(rownames(A$L), rownames(B$L))
  g <- g[rowSums(A$L[g, , drop = FALSE] > 0) >= 2 & rowSums(B$L[g, , drop = FALSE] > 0) >= 2]
  LA <- A$L[g, , drop = FALSE]; LB <- B$L[g, , drop = FALSE]
  ea <- rowMeans(LA[, A$ds, drop = FALSE]) - rowMeans(LA[, A$ct, drop = FALSE])
  eb <- rowMeans(LB[, B$ds, drop = FALSE]) - rowMeans(LB[, B$ct, drop = FALSE])
  ok <- is.finite(ea) & is.finite(eb) & (abs(ea) + abs(eb)) > 0
  ea <- ea[ok]; eb <- eb[ok]
  gg <- summarise_pair(ea, eb)
  message(sprintf("    genes %d | gene rho %+.3f [%+.3f, %+.3f]", length(ea), gg$rho, gg$lo, gg$hi))

  for (nm in names(COLLECTIONS)) {
    sa <- run_ssgsea(LA, COLLECTIONS[[nm]]); sb <- run_ssgsea(LB, COLLECTIONS[[nm]])
    pw <- intersect(rownames(sa), rownames(sb))
    da <- rowMeans(sa[pw, A$ds, drop = FALSE]) - rowMeans(sa[pw, A$ct, drop = FALSE])
    db <- rowMeans(sb[pw, B$ds, drop = FALSE]) - rowMeans(sb[pw, B$ct, drop = FALSE])
    pp <- summarise_pair(da, db)
    memb <- intersect(unique(unlist(COLLECTIONS[[nm]])), names(ea))
    gm <- summarise_pair(ea[memb], eb[memb])
    out[[length(out) + 1]] <- tibble(
      cohort_a = cn[i], cohort_b = cn[j],
      n_a = length(A$ct) + length(A$ds), n_b = length(B$ct) + length(B$ds),
      collection = nm, n_pathways = length(pw), n_genes = length(ea),
      rho_gene = gg$rho, gene_lo = gg$lo, gene_hi = gg$hi, gene_p = gg$p,
      rho_pathway = pp$rho, pw_lo = pp$lo, pw_hi = pp$hi, pw_p = pp$p,
      n_member = length(memb), rho_gene_member = gm$rho)
    message(sprintf("    %-12s %4d sets | pathway rho %+.3f [%+.3f, %+.3f] p=%.4g | member-gene %+.3f",
                    nm, length(pw), pp$rho, pp$lo, pp$hi, pp$p, gm$rho))
  }
}
res <- bind_rows(out)
write_csv(res, file.path(RES, "hfdlname_four_cohorts.csv"))

cat("\n\n================ SIX COMPARISONS OF ONE MODEL ================\n")
print(as.data.frame(res %>%
  select(cohort_a, cohort_b, n_a, n_b, collection, rho_gene, rho_pathway, rho_gene_member) %>%
  mutate(across(where(is.numeric), ~round(.x, 3)))), row.names = FALSE)

cat("\n================ PATHWAY rho SPREAD BY COLLECTION ================\n")
print(as.data.frame(res %>% group_by(collection) %>%
  summarise(min = min(rho_pathway), max = max(rho_pathway),
            spread = max(rho_pathway) - min(rho_pathway),
            cor_with_gene = cor(rho_gene, rho_pathway, method = "spearman"), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~round(.x, 3)))), row.names = FALSE)

message("\nWrote results/hfdlname_independence_audit.csv and results/hfdlname_four_cohorts.csv")
