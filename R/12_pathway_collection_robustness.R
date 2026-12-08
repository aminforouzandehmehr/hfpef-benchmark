# =========================================================
# 12. IS THE PATHWAY-LEVEL RESULT AN ARTIFACT OF EIGHT FEATURES?
#
# R/02, R/10 and R/11 all summarise each cross-laboratory comparison as a
# Spearman correlation over the SAME eight pathway scores. On eight points
# that statistic is badly behaved:
#
#   - it can take only 85 distinct values;
#   - its null standard deviation is 0.378;
#   - the smallest attainable value that is significant at one-sided 0.05
#     is 0.619, and the next attainable values above it are 0.690, 0.714,
#     0.738.
#
# So "pathway agreement never fell below 0.714 in five model pairs" may be
# a statement about the granularity of an eight-point rank correlation
# rather than about biology, and the exact tie between the doxorubicin and
# HFD+L-NAME pairs (both 0.714286) is what quantisation predicts.
#
# This script repeats the five-pair benchmark over larger pathway
# collections, where the same statistic is actually estimable:
#
#   Curated 8    the eight sets used throughout the manuscript
#   Hallmark 50  MSigDB Hallmark, mouse orthologs      (null SD 0.143)
#   GO BP        MSigDB C5 GO:BP, 15-500 genes per set (null SD << 0.1)
#
# and adds two controls the collection size cannot explain away:
#
#   - gene-level concordance restricted to genes that are members of the
#     collection, which separates the effect of AGGREGATING features from
#     the effect of COMPARING A DIFFERENT SET OF GENES;
#   - a rarefaction curve, subsampling k of the 50 Hallmark pathways, which
#     shows directly how the estimate and its spread depend on k.
#
# NOTE FOR THIS RELEASE. Other scripts reuse the top of this file: the loaders of the
# TAC and HFD+L-NAME cohorts (GSE322779, GSE283181, GSE284354, GSE180065), up to the line
# that reads the gene sets (`cur <- read_csv(...)`). The whole script is run for Figure 2B,
# which plots results/pathway_rarefaction.csv. The other two tables it writes belong to the
# earlier five-pair summary: their estimates equal those of R/18, but their intervals
# resample genes or pathways instead of animals. The paper's intervals come from R/18 and R/18b.
# The comments refer to the earlier scripts R/02 and R/10, which are not part of this release.
#
# Run from repo root:  Rscript R/12_pathway_collection_robustness.R
# =========================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(purrr); library(GSVA); library(msigdbr); library(readxl)
})

PROJ <- getwd()
stopifnot(dir.exists(file.path(PROJ, "R")))
RES  <- file.path(PROJ, "results"); dir.create(RES, showWarnings = FALSE)
N_BOOT <- 2000; N_PERM <- 5000; N_RAREFY <- 2000

# ---------------------------------------------------------
# Reuse R/11's helpers and its doxorubicin / isoproterenol / infarction
# loaders verbatim, stopping before R/11 starts its own analysis.
# ---------------------------------------------------------
src  <- readLines(file.path(PROJ, "R/11_generality_across_models.R"))
cut  <- grep("^sets <- read_csv", src)[1]
stopifnot(!is.na(cut))
eval(parse(text = paste(src[1:(cut - 1)], collapse = "\n")), envir = globalenv())
message("reused R/11 head: ", cut - 1, " lines, ", length(PAIRS), " model pairs")

# ---------------------------------------------------------
# The two pairs that live in the earlier scripts R/10 and R/02, in the same interface
# ---------------------------------------------------------
load_GSE322779 <- function() {
  d <- suppressMessages(read_tsv(fetch(
    paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE322nnn/GSE322779/suppl/",
           "GSE322779_raw_counts_cKOTFEB_final.txt.gz"),
    "GSE322779_raw_counts.txt.gz"), show_col_types = FALSE, progress = FALSE))
  ct <- paste0("CntrlSHAM", 1:4); ds <- paste0("CntrlTAC", 1:4)
  stopifnot(all(c(ct, ds) %in% colnames(d)))
  m <- as.matrix(d[, c(ct, ds)]); rownames(m) <- from_ens(as.character(d[[1]]))
  list(L = collapse_symbols(lcpm(m)), ct = ct, ds = ds)
}
load_GSE283181 <- function() {
  d <- suppressMessages(read_tsv(fetch(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283181/suppl/GSE283181_gene.expression.txt.gz",
    "GSE283181_gene.expression.txt.gz"), show_col_types = FALSE, progress = FALSE))
  ct <- paste0("WT", 1:4); ds <- paste0("WT_TAC", 1:5)
  stopifnot(all(c(ct, ds) %in% colnames(d)))
  m <- as.matrix(d[, c(ct, ds)]); rownames(m) <- toupper(trimws(as.character(d[[1]])))
  list(L = collapse_symbols(lplain(m)), ct = ct, ds = ds)
}

# the internal arm's symbol map is also the external deposit's id -> symbol key
.hfd_workbook <- function() as.data.frame(suppressMessages(
  read_excel(gse284354_workbook())))

load_GSE284354_HFD <- function() {
  e <- .hfd_workbook()
  ct <- c("1", "2", "3", "4"); ds <- c("5", "6", "7", "8")
  m <- as.matrix(e[, c(ct, ds)]); mode(m) <- "numeric"
  rownames(m) <- toupper(trimws(as.character(e$symbol)))
  list(L = collapse_symbols(lplain(m)), ct = ct, ds = ds)
}
load_GSE180065 <- function() {
  e <- .hfd_workbook()
  id2sym <- setNames(toupper(trimws(as.character(e$symbol))), as.character(e$GeneID))
  dir <- gse180065_folder()
  fs  <- list.files(dir, pattern = "^GSM.*\\.txt\\.gz$", full.names = TRUE)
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
       ct = meta$sample[meta$grp == "Control"],
       ds = meta$sample[meta$grp == "HFpEF"])
}

ALL_PAIRS <- c(
  list(list(model = "HFD+L-NAME", a = "GSE284354", b = "GSE180065",
            fa = load_GSE284354_HFD, fb = load_GSE180065),
       list(model = "TAC", a = "GSE322779", b = "GSE283181",
            fa = load_GSE322779, fb = load_GSE283181)),
  PAIRS)

# ---------------------------------------------------------
# Pathway collections
# ---------------------------------------------------------
cur <- read_csv(file.path(PROJ, "data/genesets/pathway_gene_sets.csv"),
                show_col_types = FALSE) %>% mutate(gene_symbol = toupper(gene_symbol))

msig <- function(coll, sub = NULL) {
  d <- if (is.null(sub)) msigdbr(species = "Mus musculus", collection = coll)
       else msigdbr(species = "Mus musculus", collection = coll, subcollection = sub)
  split(toupper(d$gene_symbol), d$gs_name)
}
size_filter <- function(gs, lo = 15, hi = 500) gs[lengths(gs) >= lo & lengths(gs) <= hi]

COLLECTIONS <- list(
  `Curated 8`   = split(cur$gene_symbol, cur$pathway_id),
  `Hallmark 50` = msig("H"),
  `GO BP`       = size_filter(msig("C5", "GO:BP")))
for (nm in names(COLLECTIONS))
  message(sprintf("collection %-12s %5d sets", nm, length(COLLECTIONS[[nm]])))

run_ssgsea <- function(mat, gs) {          # identical rule to R/02, R/10, R/11
  gs <- lapply(gs, function(g) intersect(g, rownames(mat)))
  gs <- gs[lengths(gs) >= 5]
  suppressWarnings(GSVA::gsva(GSVA::ssgseaParam(exprData = mat, geneSets = gs),
                              verbose = FALSE))
}

spear <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))

summarise_pair <- function(x, y) {
  r  <- spear(x, y)
  bs <- replicate(N_BOOT, { i <- sample.int(length(x), length(x), replace = TRUE)
                            spear(x[i], y[i]) })
  ci <- quantile(bs, c(0.025, 0.975), na.rm = TRUE)
  pp <- (1 + sum(abs(replicate(N_PERM, spear(x, sample(y)))) >= abs(r))) / (N_PERM + 1)
  list(rho = r, ci_lo = ci[[1]], ci_hi = ci[[2]], p_perm = pp,
       same_dir = mean(sign(x) == sign(y)))
}

# ---------------------------------------------------------
# Measure every pair under every collection
# ---------------------------------------------------------
out <- list(); rare <- list(); gsets_used <- list()

for (p in ALL_PAIRS) {
  message("\n=== ", p$model, ": ", p$a, " vs ", p$b, " ===")
  A <- p$fa(); B <- p$fb()
  common <- intersect(rownames(A$L), rownames(B$L))
  common <- common[rowSums(A$L[common, , drop = FALSE] > 0) >= 2 &
                   rowSums(B$L[common, , drop = FALSE] > 0) >= 2]
  LA <- A$L[common, , drop = FALSE]; LB <- B$L[common, , drop = FALSE]

  ea <- rowMeans(LA[, A$ds, drop = FALSE]) - rowMeans(LA[, A$ct, drop = FALSE])
  eb <- rowMeans(LB[, B$ds, drop = FALSE]) - rowMeans(LB[, B$ct, drop = FALSE])
  ok <- is.finite(ea) & is.finite(eb) & (abs(ea) + abs(eb)) > 0
  ea <- ea[ok]; eb <- eb[ok]
  g_all <- summarise_pair(ea, eb)
  message(sprintf("  genes %d | gene rho %+.3f", length(ea), g_all$rho))

  for (nm in names(COLLECTIONS)) {
    sa <- run_ssgsea(LA, COLLECTIONS[[nm]]); sb <- run_ssgsea(LB, COLLECTIONS[[nm]])
    pw <- intersect(rownames(sa), rownames(sb))
    da <- rowMeans(sa[pw, A$ds, drop = FALSE]) - rowMeans(sa[pw, A$ct, drop = FALSE])
    db <- rowMeans(sb[pw, B$ds, drop = FALSE]) - rowMeans(sb[pw, B$ct, drop = FALSE])
    pr <- summarise_pair(da, db)

    # gene-level agreement restricted to this collection's member genes:
    # same genes that feed the pathway scores, no aggregation
    memb <- intersect(unique(unlist(COLLECTIONS[[nm]])), names(ea))
    gm <- summarise_pair(ea[memb], eb[memb])

    out[[length(out) + 1]] <- tibble(
      model = p$model, cohort_a = p$a, cohort_b = p$b, collection = nm,
      n_pathways = length(pw),
      rho_pathway = pr$rho, pw_ci_lo = pr$ci_lo, pw_ci_hi = pr$ci_hi,
      pw_p_perm = pr$p_perm, pw_same_dir = pr$same_dir,
      n_genes_all = length(ea), rho_gene_all = g_all$rho,
      gene_all_ci_lo = g_all$ci_lo, gene_all_ci_hi = g_all$ci_hi,
      n_genes_member = length(memb), rho_gene_member = gm$rho,
      gene_mem_ci_lo = gm$ci_lo, gene_mem_ci_hi = gm$ci_hi)
    message(sprintf("  %-12s %4d sets | pathway rho %+.3f [%+.3f, %+.3f] p=%.4g | member-gene rho %+.3f (%d genes)",
                    nm, length(pw), pr$rho, pr$ci_lo, pr$ci_hi, pr$p_perm, gm$rho, length(memb)))

    if (nm == "Hallmark 50") {
      gsets_used[[p$model]] <- tibble(model = p$model, pathway = pw,
                                      delta_a = da[pw], delta_b = db[pw])
      # rarefaction: how does the estimate behave on k of these features?
      for (k in c(8, 10, 12, 15, 20, 25, 30, 40, length(pw))) {
        if (k > length(pw)) next
        rr <- replicate(N_RAREFY, { i <- sample.int(length(pw), k)
                                    spear(da[i], db[i]) })
        rare[[length(rare) + 1]] <- tibble(
          model = p$model, k = k, mean_rho = mean(rr, na.rm = TRUE),
          sd_rho = sd(rr, na.rm = TRUE),
          q025 = quantile(rr, 0.025, na.rm = TRUE)[[1]],
          q975 = quantile(rr, 0.975, na.rm = TRUE)[[1]],
          frac_ge_0.714 = mean(rr >= 0.714286, na.rm = TRUE))
      }
    }
  }
}

res  <- bind_rows(out)
rarf <- bind_rows(rare)
write_csv(res,  file.path(RES, "pathway_collection_robustness.csv"))
write_csv(rarf, file.path(RES, "pathway_rarefaction.csv"))
write_csv(bind_rows(gsets_used), file.path(RES, "hallmark_pathway_deltas.csv"))

cat("\n\n================ PATHWAY rho BY COLLECTION ================\n")
print(as.data.frame(res %>% select(model, collection, n_pathways, rho_pathway,
                                   pw_ci_lo, pw_ci_hi, pw_p_perm) %>%
                    mutate(across(where(is.numeric), ~round(.x, 4)))), row.names = FALSE)

cat("\n================ AGGREGATION vs FEATURE SET ================\n")
print(as.data.frame(res %>% select(model, collection, rho_gene_all,
                                   n_genes_member, rho_gene_member, rho_pathway) %>%
                    mutate(across(where(is.numeric), ~round(.x, 4)))), row.names = FALSE)

cat("\n================ RAREFACTION OVER HALLMARK ================\n")
print(as.data.frame(rarf %>% mutate(across(where(is.numeric), ~round(.x, 4)))),
      row.names = FALSE)

message("\nWrote results/pathway_collection_robustness.csv, pathway_rarefaction.csv, hallmark_pathway_deltas.csv")
