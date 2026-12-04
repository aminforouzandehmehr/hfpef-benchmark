# =========================================================
# 11. DOES THE RESOLUTION EFFECT GENERALIZE?
#
# The earlier scripts R/02 and R/10 give two anchors: HFD+L-NAME, which reproduces weakly at
# gene level (rho = 0.08) while returning a strong pathway estimate (0.71),
# and TAC, which reproduces at both (0.54 / 0.91). Two points cannot show
# whether that pattern is general. This repeats the measurement on three
# further mouse cardiac models, each with two independent deposits:
#
#   doxorubicin      GSE224157  Rochester      WT veh 3  / WT DOX 3
#                    GSE307421  NYCU Taiwan    Veh 3     / DOX 3   (72 h)
#   isoproterenol    GSE217755  NIH            WT veh 5  / WT ISO 5
#                    GSE255532  U Missouri     Control 6 / ISO 6
#   infarction       GSE275835  CAS Beijing    sham 4    / MI 4
#                    GSE304090  Rouen Normandy sham 5    / MI 5
#
# Every group label below is the depositor's own; none was inferred.
# Sample sizes are deliberately of the same order as the HFpEF comparison.
#
# NOTE FOR THIS RELEASE. Other scripts reuse only the top of this file: the helper
# functions and the data loaders, up to the line that reads the gene sets
# (`sets <- read_csv(...)`). The rest is the original five-pair analysis. It is not part
# of the run order, and it refers to the earlier scripts R/02 and R/10, which are not
# part of this release.
#
# Run from repo root:  Rscript R/11_generality_across_models.R
# =========================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(purrr); library(GSVA)
})

set.seed(1234)
PROJ <- getwd()
stopifnot(dir.exists(file.path(PROJ, "R")))
N_BOOT <- 2000
EXT <- file.path(PROJ, "data/external"); dir.create(EXT, recursive = TRUE, showWarnings = FALSE)

fetch <- function(url, dest) {
  f <- file.path(EXT, dest)
  if (!file.exists(f)) download.file(url, f, quiet = TRUE, mode = "wb")
  f
}
GEO <- function(gse, file) sprintf(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/suppl/%s", substr(gse, 1, 6), gse, file)
options(timeout = 1200)       # the default of 60 seconds is too short for some GEO files

# GSE284354: workbook of normalised counts (it also holds the gene id -> symbol map used for GSE180065)
gse284354_workbook <- function() {
  file <- "GSE284354_NC_batch_corrected.xlsx"
  fetch(GEO("GSE284354", file), file)
}

# GSE180065: the 15 count files, unpacked from GSE180065_RAW.tar
gse180065_folder <- function() {
  folder <- file.path(EXT, "GSE180065")
  if (!dir.exists(folder)) {
    tar_file <- fetch(GEO("GSE180065", "GSE180065_RAW.tar"), "GSE180065_RAW.tar")
    dir.create(folder)
    untar(tar_file, exdir = folder)
  }
  folder
}

# Human bulk RNA-seq of Hahn et al. 2021 (Zenodo record 4287234): the count tables and the sample table
ZENODO_HAHN <- "https://zenodo.org/api/records/4287234/files"
hahn2021_folder <- function() {
  folder <- file.path(EXT, "hfpef2020")
  if (!dir.exists(folder)) {
    zip_file <- fetch(paste0(ZENODO_HAHN, "/baderzone/HFpEF_2020-v1.0.1.zip/content"), "hfpef2020.zip")
    unzip(zip_file, exdir = folder)
  }
  file.path(folder, "baderzone-HFpEF_2020-71fc3a4", "Data")
}
hahn2021_clinical <- function() {
  fetch(paste0(ZENODO_HAHN, "/ClinicalCharacteristicsRNAseqSamples.csv/content"), "HFpEF2020_clinical.csv")
}

mgi <- suppressMessages(read_tsv(
  fetch("https://www.informatics.jax.org/downloads/reports/MGI_Gene_Model_Coord.rpt",
        "MGI_Gene_Model_Coord.rpt"), show_col_types = FALSE, progress = FALSE))
ens2sym <- setNames(toupper(mgi[[3]]), mgi[[11]])

collapse_symbols <- function(m) {
  keep <- !is.na(rownames(m)) & rownames(m) != "" & rownames(m) != "NA"
  m <- m[keep, , drop = FALSE]
  s <- rowsum(m, rownames(m)); s / as.vector(table(rownames(m))[rownames(s)])
}
lcpm  <- function(m) log2(sweep(m, 2, colSums(m), "/") * 1e6 + 1)
lplain <- function(m) log2(pmax(m, 0) + 1)
from_ens <- function(ids) unname(ens2sym[sub("\\..*$", "", ids)])

# ---------------------------------------------------------
# Loaders. Each returns list(L = log matrix in symbol space, ct = , ds = )
# ---------------------------------------------------------
load_GSE224157 <- function() {                       # per-sample counts in a tar
  tf <- fetch(GEO("GSE224157", "GSE224157_RAW.tar"), "GSE224157_RAW.tar")
  dir <- file.path(EXT, "GSE224157"); dir.create(dir, showWarnings = FALSE)
  if (!length(list.files(dir))) untar(tf, exdir = dir)
  fs <- list.files(dir, full.names = TRUE)
  ct_g <- c("GSM7016821", "GSM7016822", "GSM7016823")   # WT vehicle
  ds_g <- c("GSM7016820", "GSM7016824", "GSM7016825")   # WT doxorubicin
  pick <- function(g) fs[grepl(g, basename(fs))]
  rd <- function(f) { d <- suppressMessages(read_tsv(f, col_names = c("sym", "n"),
                                                     show_col_types = FALSE, progress = FALSE))
                      setNames(d$n, toupper(d$sym)) }
  cols <- c(ct_g, ds_g); vs <- lapply(cols, function(g) rd(pick(g)))
  genes <- Reduce(intersect, lapply(vs, names))
  m <- sapply(vs, function(v) v[genes]); rownames(m) <- genes; colnames(m) <- cols
  list(L = collapse_symbols(lcpm(m)), ct = ct_g, ds = ds_g)
}

load_GSE307421 <- function() {                       # gene_id = ENSMUSG..._SYMBOL
  d <- suppressMessages(read_tsv(fetch(GEO("GSE307421", "GSE307421_72_expected_count.txt.gz"),
                                       "GSE307421_72.txt.gz"), show_col_types = FALSE, progress = FALSE))
  ct <- c("Veh_1", "Veh_2", "Veh_3"); ds <- c("DOX_1", "DOX_2", "DOX_4")
  m <- as.matrix(d[, c(ct, ds)]); rownames(m) <- toupper(sub("^[^_]+_", "", as.character(d[[1]])))
  list(L = collapse_symbols(lcpm(m)), ct = ct, ds = ds)
}

load_GSE217755 <- function() {
  d <- suppressMessages(read_csv(fetch(GEO("GSE217755", "GSE217755_raw_counts_gene_based_featureCounts.csv.gz"),
                                       "GSE217755.csv.gz"), show_col_types = FALSE, progress = FALSE))
  # two column headers in this deposit carry an invalid multibyte character
  colnames(d) <- gsub("[^A-Za-z0-9_-]", "", iconv(colnames(d), to = "ASCII", sub = ""))
  cn <- colnames(d)
  grab <- function(ids) sapply(ids, function(i) cn[grepl(paste0("^LK4804-", i, "_"), cn)][1])
  ct <- unname(grab(c(1, 2, 4, 17, 20)))     # WT vehicle
  ds <- unname(grab(c(3, 15, 16, 18, 19)))   # WT isoproterenol
  stopifnot(!any(is.na(c(ct, ds))))
  m <- as.matrix(d[, c(ct, ds)]); rownames(m) <- from_ens(as.character(d[[1]]))
  list(L = collapse_symbols(lcpm(m)), ct = ct, ds = ds)
}

load_GSE255532 <- function() {                       # CLC export: "<id> (GE) - Total counts"
  d <- suppressMessages(read_tsv(fetch(GEO("GSE255532", "GSE255532_Read_Counts.txt.gz"),
                                       "GSE255532.txt.gz"), show_col_types = FALSE, progress = FALSE))
  # The deposit titles animals 839-858; the count columns are the same animals
  # numbered +100 (939-958). The mapping is bijective: titles skip 845 and 853,
  # and the columns skip exactly 945 and 953, so all 18 samples correspond.
  cnt <- function(i) sprintf("%d (GE) - Total counts", i + 100)
  ct <- cnt(c(840, 844, 847, 849, 850, 856))   # Control
  ds <- cnt(c(841, 843, 848, 851, 854, 858))   # Isoproterenol
  allc <- grep("\\(GE\\) - Total counts$", colnames(d), value = TRUE)
  stopifnot(all(c(ct, ds) %in% allc), length(allc) == 18)
  m <- as.matrix(d[, c(ct, ds)]); mode(m) <- "numeric"
  m[!is.finite(m)] <- 0
  rownames(m) <- from_ens(as.character(d$Identifier))
  list(L = collapse_symbols(lcpm(m)), ct = ct, ds = ds)
}

load_GSE275835 <- function() {
  d <- suppressMessages(read_tsv(fetch(GEO("GSE275835", "GSE275835_raw_count_gene.tsv.gz"),
                                       "GSE275835.tsv.gz"), show_col_types = FALSE, progress = FALSE))
  ct <- paste0("misham_rep", 1:4); ds <- paste0("mi_rep", 1:4)
  m <- as.matrix(d[, c(ct, ds)]); rownames(m) <- from_ens(as.character(d$gene_id))
  list(L = collapse_symbols(lcpm(m)), ct = ct, ds = ds)
}

load_GSE304090 <- function() {                       # FPKM
  d <- suppressMessages(read_tsv(fetch(GEO("GSE304090", "GSE304090_gene_fpkm.txt.gz"),
                                       "GSE304090.txt.gz"), show_col_types = FALSE, progress = FALSE))
  ct <- c("S10", "S_30", "S3_S6_mixed", "S5_S7_mixed", "S9")   # sham
  ds <- c("S_2", "S_4", "S_22", "S_32", "S_5")                 # MI
  stopifnot(all(c(ct, ds) %in% colnames(d)))
  m <- as.matrix(d[, c(ct, ds)]); mode(m) <- "numeric"
  rownames(m) <- from_ens(as.character(d$gene_id))
  list(L = collapse_symbols(lplain(m)), ct = ct, ds = ds)
}

PAIRS <- list(
  list(model = "Doxorubicin",   a = "GSE224157", b = "GSE307421",
       fa = load_GSE224157, fb = load_GSE307421),
  list(model = "Isoproterenol", a = "GSE217755", b = "GSE255532",
       fa = load_GSE217755, fb = load_GSE255532),
  list(model = "Infarction",    a = "GSE275835", b = "GSE304090",
       fa = load_GSE275835, fb = load_GSE304090))

# ---------------------------------------------------------
# Same two measurements as in the earlier scripts R/02 and R/10, on the same gene sets
# ---------------------------------------------------------
sets <- read_csv(file.path(PROJ, "data/genesets/pathway_gene_sets.csv"),
                 show_col_types = FALSE) %>% mutate(gene_symbol = toupper(gene_symbol))
set_list <- split(sets$gene_symbol, sets$pathway_id)

run_ssgsea <- function(mat, gs) {
  gs <- lapply(gs, function(g) intersect(g, rownames(mat)))
  gs <- gs[lengths(gs) >= 5]
  suppressWarnings(GSVA::gsva(GSVA::ssgseaParam(exprData = mat, geneSets = gs), verbose = FALSE))
}

measure <- function(p) {
  message("\n--- ", p$model, ": ", p$a, " vs ", p$b)
  A <- p$fa(); B <- p$fb()
  common <- intersect(rownames(A$L), rownames(B$L))
  common <- common[rowSums(A$L[common, , drop = FALSE] > 0) >= 2 &
                   rowSums(B$L[common, , drop = FALSE] > 0) >= 2]
  LA <- A$L[common, , drop = FALSE]; LB <- B$L[common, , drop = FALSE]

  ea <- rowMeans(LA[, A$ds, drop = FALSE]) - rowMeans(LA[, A$ct, drop = FALSE])
  eb <- rowMeans(LB[, B$ds, drop = FALSE]) - rowMeans(LB[, B$ct, drop = FALSE])
  ok <- is.finite(ea) & is.finite(eb) & (abs(ea) + abs(eb)) > 0
  a <- ea[ok]; b <- eb[ok]
  rg <- cor(a, b, method = "spearman")
  bg <- replicate(N_BOOT, { i <- sample.int(length(a), length(a), replace = TRUE)
                            cor(a[i], b[i], method = "spearman") })
  cig <- quantile(bg, c(0.025, 0.975))

  sa <- run_ssgsea(LA, set_list); sb <- run_ssgsea(LB, set_list)
  pw <- intersect(rownames(sa), rownames(sb))
  da <- rowMeans(sa[pw, A$ds, drop = FALSE]) - rowMeans(sa[pw, A$ct, drop = FALSE])
  db <- rowMeans(sb[pw, B$ds, drop = FALSE]) - rowMeans(sb[pw, B$ct, drop = FALSE])
  rp <- cor(da, db, method = "spearman")

  message(sprintf("    %d shared genes | gene rho = %+.3f [%+.3f, %+.3f] | pathway rho = %+.3f (%d of %d agree)",
                  length(a), rg, cig[1], cig[2], rp, sum(sign(da) == sign(db)), length(pw)))
  tibble(model = p$model, cohort_a = p$a, cohort_b = p$b,
         n_a = length(A$ct) + length(A$ds), n_b = length(B$ct) + length(B$ds),
         n_genes = length(a), rho_gene = rg, ci_lo = cig[1], ci_hi = cig[2],
         same_dir_gene = mean(sign(a) == sign(b)),
         n_pathways = length(pw), rho_pathway = rp,
         pathways_agreeing = sum(sign(da) == sign(db)))
}

new <- map_dfr(PAIRS, measure)

# ---------------------------------------------------------
# Add the two anchors already computed in the earlier scripts R/02 and R/10
# ---------------------------------------------------------
hf <- read_csv(file.path(PROJ, "results/crosslab_summary.csv"), show_col_types = FALSE)
pc <- read_csv(file.path(PROJ, "results/positive_control_summary.csv"), show_col_types = FALSE)
pcp <- read_csv(file.path(PROJ, "results/positive_control_pathway_deltas.csv"), show_col_types = FALSE)
anch <- tibble(
  model = c("HFD+L-NAME", "TAC"),
  cohort_a = c("GSE284354", "GSE322779"), cohort_b = c("GSE180065", "GSE283181"),
  n_a = c(8, 8), n_b = c(15, 9),
  n_genes = c(hf$n[hf$level == "gene"], pc$n[pc$level == "gene" & grepl("^TAC", pc$comparison)]),
  rho_gene = c(hf$rho[hf$level == "gene"], pc$rho[pc$level == "gene" & grepl("^TAC", pc$comparison)]),
  ci_lo = c(hf$ci_lo[hf$level == "gene"], pc$ci_lo[pc$level == "gene" & grepl("^TAC", pc$comparison)]),
  ci_hi = c(hf$ci_hi[hf$level == "gene"], pc$ci_hi[pc$level == "gene" & grepl("^TAC", pc$comparison)]),
  same_dir_gene = c(hf$same_direction_frac[hf$level == "gene"],
                    pc$same_direction_frac[pc$level == "gene" & grepl("^TAC", pc$comparison)]),
  n_pathways = c(8, 8),
  rho_pathway = c(hf$rho[hf$level == "pathway"],
                  pc$rho[pc$level == "pathway" & grepl("^TAC", pc$comparison)]),
  pathways_agreeing = c(6, sum(pcp$same_direction)))

out <- bind_rows(anch, new) %>% arrange(rho_gene)

cat("\n\n=== RESOLUTION EFFECT ACROSS FIVE MOUSE CARDIAC MODELS ===\n")
out %>% transmute(model, pair = paste(cohort_a, "vs", cohort_b), n_genes,
                  `gene rho` = sprintf("%+.3f", rho_gene),
                  `95% CI` = sprintf("%+.2f..%+.2f", ci_lo, ci_hi),
                  `pathway rho` = sprintf("%+.3f", rho_pathway),
                  agree = sprintf("%d/%d", pathways_agreeing, n_pathways)) %>%
  as.data.frame() %>% print(row.names = FALSE)

cat(sprintf("\ngene-level rho    : range %+.3f to %+.3f  (%.1f-fold)\n",
            min(out$rho_gene), max(out$rho_gene), max(out$rho_gene) / min(out$rho_gene)))
cat(sprintf("pathway-level rho : range %+.3f to %+.3f\n",
            min(out$rho_pathway), max(out$rho_pathway)))
cat(sprintf("pathway rho >= 0.70 in %d of %d model pairs\n",
            sum(out$rho_pathway >= 0.70), nrow(out)))

write_csv(out, file.path(PROJ, "results/generality_across_models.csv"))
cat("\nWrote results/generality_across_models.csv\n")
