# =========================================================
# 18. PRIMARY CROSS-LABORATORY BENCHMARK (single source for the revised tables)
#
# Consolidates R/12, R/13 and R/16 into one analysis with one estimator and one
# resampling scheme, so every number in the revised tables and figures comes
# from here. (R/16 is an earlier script that is not part of this release.)
#
# PRIMARY SET. Three HFD+L-NAME cohorts whose group labels are unambiguous in
# their GEO records: GSE284354, GSE180065, GSE194151 -> three pairings.
#
# TISSUE IDENTITY. R/25 screens every sample for liver-specific RNA with gene
# lists defined outside this project. Twelve of the 16 male libraries of
# GSE194151 are flagged (liver-specific genes 12-18% of the library, albumin
# above Myh6, library size doubled); no sample of any other cohort is. The
# primary analysis uses the 18 unflagged GSE194151 samples (7F + 2M per arm).
# Both alternatives - all 30 samples as deposited, and females only - are run
# as a named sensitivity set, so the reader can see what depends on the choice.
#
# SENSITIVITY. GSE236584 is analysed but kept out of every primary statement.
# Its `title` and `characteristics` fields contradict its `description` field,
# its supplementary columns and its authors' own DEG table follow
# `description`, and its design text states five samples per group where six
# are deposited. The submitters were contacted and did not reply. Each of its
# three pairings is reported under BOTH label assignments and neither is
# preferred.
#
# OTHER MODELS. Four further mouse cardiac models with two independent,
# depositor-labelled cohorts each (TAC, doxorubicin, isoproterenol,
# infarction), the context in which eight-pathway summaries look high.
#
# ESTIMATOR. Sex-stratified mean difference: within each sex present in both
# arms, mean(disease) - mean(control) of log expression (or of per-sample
# pathway score), averaged over sexes with equal weight. For single-sex or
# sex-unannotated cohorts it reduces to the plain difference of means. The
# pooled (unstratified) estimate is kept as a sensitivity column.
#
# UNCERTAINTY. Two kinds, reported side by side because they answer different
# questions:
#   feature bootstrap - resample genes or pathways, conditional on the animals;
#   animal bootstrap  - resample animals within cohort x group x sex and
#                       recompute every effect and every pathway aggregate.
#                       Run twice: plain, and after inflating deviations within
#                       each group x sex stratum by sqrt(n / (n - 1)), because a
#                       bootstrap within n animals understates the variance of a
#                       mean by (n - 1) / n (by half at n = 2). R/24 measures
#                       which of the two has correct coverage.
# The same animal draws are used for gene level and all three collections, so
# the paired difference (pathway rho - gene rho) has a proper interval. This
# script only SAVES the draws; R/18b builds the intervals (see R/24 and R/24b for why).
#
# FIXED BY DESIGN, NOT RESAMPLED: the pairwise gene universe and its detection
# filter (non-zero in >=2 samples of both cohorts) are defined once on the full
# data. Per-sample ssGSEA scores are computed once per cohort per pair and their
# columns resampled; section 6 verifies that this equals re-scoring the
# resampled samples up to a single positive scalar, which Spearman ignores.
#
# Run from repo root:  Rscript R/18_primary_benchmark.R
# =========================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(purrr); library(GSVA); library(msigdbr); library(readxl); library(parallel)
})

PROJ <- getwd(); RES <- file.path(PROJ, "results")
stopifnot(dir.exists(file.path(PROJ, "R")))

# loaders: the four other models from R/12, the four HFD+L-NAME cohorts from R/13
for (f in c("R/12_pathway_collection_robustness.R", "R/13_hfdlname_four_cohorts.R")) {
  s <- readLines(file.path(PROJ, f))
  cut <- grep(if (grepl("^R/12", f)) "^cur <- read_csv" else "^COHORTS <- list", s)[1]
  stopifnot(!is.na(cut))
  eval(parse(text = paste(s[1:(cut - 1)], collapse = "\n")), envir = globalenv())
}
set.seed(20260919)
N_ANIMAL <- 2000; N_FEATURE <- 2000
# every finished pairing is checkpointed to disk and seeded from its own name,
# so results do not depend on scheduling and an interrupted run resumes
CORES <- 5
PARTS <- file.path(RES, "primary_benchmark_parts"); dir.create(PARTS, showWarnings = FALSE)

# ---------------------------------------------------------
# 1. Cohort objects: log matrix, arm columns, sex per column
# ---------------------------------------------------------
with_sex <- function(x, sex_ct, sex_ds) {
  stopifnot(length(sex_ct) == length(x$ct), length(sex_ds) == length(x$ds))
  x$sex_ct <- sex_ct; x$sex_ds <- sex_ds; x
}
unannotated <- function(x) with_sex(x, rep("U", length(x$ct)), rep("U", length(x$ds)))

message("loading cohorts ...")
H <- list(
  GSE284354 = with_sex(load_GSE284354(), c("M","M","F","F"), c("M","M","F","F")),
  GSE180065 = { x <- load_GSE180065(); with_sex(x, rep("M", length(x$ct)), rep("M", length(x$ds))) },
  GSE194151 = GSE194151_set("unflagged"),
  GSE236584 = { x <- load_GSE236584(); with_sex(x, rep("M", length(x$ct)), rep("M", length(x$ds))) })
rev236 <- H$GSE236584
rev236[c("ct", "ds", "sex_ct", "sex_ds")] <- H$GSE236584[c("ds", "ct", "sex_ds", "sex_ct")]
ALT194 <- list(`GSE194151 as deposited` = GSE194151_set("as deposited"),
               `GSE194151 females only` = GSE194151_set("females only"))
message(sprintf("GSE194151 primary sample set: %d v %d (%s)", length(H$GSE194151$ct), length(H$GSE194151$ds),
                paste(names(table(H$GSE194151$sex_ct)), table(H$GSE194151$sex_ct), collapse = " ")))

OTHER <- list()
for (p in ALL_PAIRS) if (p$model != "HFD+L-NAME") {
  OTHER[[p$a]] <- unannotated(p$fa()); OTHER[[p$b]] <- unannotated(p$fb())
}
# GSE255532 is the one other-model deposit that records sex: all male
OTHER$GSE255532$sex_ct[] <- "M"; OTHER$GSE255532$sex_ds[] <- "M"

# ---------------------------------------------------------
# 2. Estimator and resampling
# ---------------------------------------------------------
sex_effect <- function(M, x, ic = seq_along(x$ct), id = seq_along(x$ds)) {
  ct <- x$ct[ic]; ds <- x$ds[id]; sc <- x$sex_ct[ic]; sd <- x$sex_ds[id]
  strata <- intersect(unique(sc), unique(sd))
  e <- vapply(strata, function(k)
         rowMeans(M[, ds[sd == k], drop = FALSE]) - rowMeans(M[, ct[sc == k], drop = FALSE]),
         numeric(nrow(M)))
  if (is.null(dim(e))) e <- matrix(e, ncol = 1)
  setNames(rowMeans(e), rownames(M))
}
pooled_effect <- function(M, x)
  rowMeans(M[, x$ds, drop = FALSE]) - rowMeans(M[, x$ct, drop = FALSE])

# indices resampled with replacement inside each sex stratum
# (i[sample.int(...)] rather than sample(i, ...): the latter misbehaves for a stratum of one)
draw <- function(sex) unlist(lapply(split(seq_along(sex), sex),
                                    function(i) i[sample.int(length(i), length(i), replace = TRUE)]),
                             use.names = FALSE)
# small-sample correction: inflate each sample's deviation from its group x sex mean by
# sqrt(n / (n - 1)), so that resampling n animals reproduces the variance of a mean of n
adjust <- function(M, x) {
  for (arm in c("ct", "ds")) {
    cols <- x[[arm]]; sx <- x[[paste0("sex_", arm)]]
    for (k in unique(sx)) { cc <- cols[sx == k]; n <- length(cc)
      if (n >= 2) { m <- rowMeans(M[, cc, drop = FALSE])
        M[, cc] <- m + sqrt(n / (n - 1)) * (M[, cc, drop = FALSE] - m) } }
  }
  M
}

cur <- suppressMessages(read_csv(file.path(PROJ, "data/genesets/pathway_gene_sets.csv"),
                                 show_col_types = FALSE)) %>% mutate(gene_symbol = toupper(gene_symbol))
msig <- function(coll, sub = NULL) {
  d <- if (is.null(sub)) msigdbr(species = "Mus musculus", collection = coll)
       else msigdbr(species = "Mus musculus", collection = coll, subcollection = sub)
  split(toupper(d$gene_symbol), d$gs_name)
}
COLL <- list(`Curated 8`   = split(cur$gene_symbol, cur$pathway_id),
             `Hallmark 50` = msig("H"),
             `GO BP`       = { g <- msig("C5", "GO:BP"); g[lengths(g) >= 15 & lengths(g) <= 500] })
run_ssgsea <- function(mat, gs) {
  gs <- lapply(gs, function(g) intersect(g, rownames(mat)))
  gs <- gs[lengths(gs) >= 5]
  suppressWarnings(GSVA::gsva(GSVA::ssgseaParam(exprData = mat, geneSets = gs), verbose = FALSE))
}
sp <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))
q  <- function(v, p) unname(quantile(v, p, na.rm = TRUE))

# ---------------------------------------------------------
# 3. One cohort pair, every level, both kinds of interval
# ---------------------------------------------------------
run_pair <- function(job) {
  A <- job$A; B <- job$B
  g <- intersect(rownames(A$L), rownames(B$L))
  g <- g[rowSums(A$L[g, , drop = FALSE] > 0) >= 2 & rowSums(B$L[g, , drop = FALSE] > 0) >= 2]
  LA <- A$L[g, , drop = FALSE]; LB <- B$L[g, , drop = FALSE]
  ea <- sex_effect(LA, A); eb <- sex_effect(LB, B)
  keep <- names(ea)[is.finite(ea) & is.finite(eb) & (abs(ea) + abs(eb)) > 0]

  levels <- list(`Gene level` = list(SA = LA[keep, , drop = FALSE], SB = LB[keep, , drop = FALSE]))
  for (cn in names(COLL)) {
    sa <- run_ssgsea(LA, COLL[[cn]]); sb <- run_ssgsea(LB, COLL[[cn]])
    pw <- intersect(rownames(sa), rownames(sb))
    levels[[cn]] <- list(SA = sa[pw, , drop = FALSE], SB = sb[pw, , drop = FALSE])
  }

  point <- sapply(levels, function(l) sp(sex_effect(l$SA, A), sex_effect(l$SB, B)))
  pooled <- sapply(levels, function(l) sp(pooled_effect(l$SA, A), pooled_effect(l$SB, B)))
  feat <- sapply(levels, function(l) {
    a <- sex_effect(l$SA, A); b <- sex_effect(l$SB, B)
    replicate(N_FEATURE, { i <- sample.int(length(a), length(a), TRUE); sp(a[i], b[i]) })
  })
  adj <- lapply(levels, function(l) list(SA = adjust(l$SA, A), SB = adjust(l$SB, B)))
  # one set of animal draws serves the plain and the adjusted matrices, and every level
  both <- replicate(N_ANIMAL, {
    ac <- draw(A$sex_ct); ad <- draw(A$sex_ds); bc <- draw(B$sex_ct); bd <- draw(B$sex_ds)
    c(sapply(levels, function(l) sp(sex_effect(l$SA, A, ac, ad), sex_effect(l$SB, B, bc, bd))),
      sapply(adj,    function(l) sp(sex_effect(l$SA, A, ac, ad), sex_effect(l$SB, B, bc, bd))))
  })
  nl <- length(levels)
  anim <- t(both[seq_len(nl), , drop = FALSE]); anim_adj <- t(both[nl + seq_len(nl), , drop = FALSE])
  colnames(anim) <- colnames(anim_adj) <- names(levels)

  lv <- names(levels)
  tab <- tibble(
    set = job$set, model = job$model, pair = paste(job$a, job$b, sep = " vs "),
    cohort_a = job$a, cohort_b = job$b, labels = job$labels,
    n_a = sprintf("%dv%d", length(A$ct), length(A$ds)),
    n_b = sprintf("%dv%d", length(B$ct), length(B$ds)),
    level = lv, n_features = sapply(levels, function(l) nrow(l$SA)),
    rho = unname(point), rho_pooled = unname(pooled),
    diff_vs_gene = unname(point - point["Gene level"]))
  tab$diff_vs_gene[tab$level == "Gene level"] <- NA
  # intervals are NOT built here: resampling animals attenuates a correlation between
  # estimated effects, so the construction is chosen by the coverage simulation in R/24
  # (summarized in R/24b) and applied to these draws in R/18b
  list(tab = tab, anim = anim, anim_adj = anim_adj, feat = feat,
       key = paste(job$set, job$pair_id, job$labels))
}

# ---------------------------------------------------------
# 4. Jobs
# ---------------------------------------------------------
job <- function(set, model, a, b, A, B, labels = "as deposited")
  list(set = set, model = model, a = a, b = b, A = A, B = B, labels = labels,
       pair_id = paste(a, b, sep = "_"))
prim <- c("GSE284354", "GSE180065", "GSE194151")
JOBS <- list()
for (i in 1:2) for (j in (i + 1):3)
  JOBS[[length(JOBS) + 1]] <- job("primary", "HFD+L-NAME", prim[i], prim[j], H[[prim[i]]], H[[prim[j]]])
for (a in prim) {
  JOBS[[length(JOBS) + 1]] <- job("GSE236584 sensitivity", "HFD+L-NAME", a, "GSE236584",
                                  H[[a]], H$GSE236584, "GSE236584 as deposited")
  JOBS[[length(JOBS) + 1]] <- job("GSE236584 sensitivity", "HFD+L-NAME", a, "GSE236584",
                                  H[[a]], rev236, "GSE236584 reversed")
}
for (an in names(ALT194)) for (a in prim[1:2])
  JOBS[[length(JOBS) + 1]] <- job("GSE194151 sample-set sensitivity", "HFD+L-NAME", a, "GSE194151",
                                  H[[a]], ALT194[[an]], an)
for (p in ALL_PAIRS) if (p$model != "HFD+L-NAME")
  JOBS[[length(JOBS) + 1]] <- job("other models", p$model, p$a, p$b, OTHER[[p$a]], OTHER[[p$b]])
message(length(JOBS), " cohort pairings on ", CORES, " cores ...")

part_file <- function(jb) file.path(PARTS, paste0(gsub("[^A-Za-z0-9]+", "_",
                                        paste(jb$set, jb$pair_id, jb$labels)), ".rds"))
todo <- Filter(function(jb) !file.exists(part_file(jb)), JOBS)
message(length(JOBS) - length(todo), " pairings already checkpointed; running ", length(todo))
invisible(mclapply(todo, function(jb) {
  # One seed per pairing, taken from the file name. The constant 12766 is the sum of the characters of the
  # folder path in the submitted run; keeping it gives the same draws wherever the code is run from.
  set.seed(sum(utf8ToInt(basename(part_file(jb)))) + 12766)
  r <- tryCatch(run_pair(jb), error = function(e) e)
  if (!inherits(r, "error")) saveRDS(r, part_file(jb))
  r
}, mc.cores = CORES, mc.preschedule = FALSE))
missing <- Filter(function(jb) !file.exists(part_file(jb)), JOBS)
if (length(missing)) stop("pairings not completed: ",
                          paste(vapply(missing, function(j) paste(j$pair_id, j$labels), ""), collapse = "; "))
OUT <- lapply(JOBS, function(jb) readRDS(part_file(jb)))

bench <- bind_rows(lapply(OUT, `[[`, "tab")) %>%
  mutate(key = paste(set, paste(cohort_a, cohort_b, sep = "_"), labels))
write_csv(bench, file.path(RES, "primary_benchmark_points.csv"))
saveRDS(setNames(lapply(OUT, function(o) list(anim = o$anim, anim_adj = o$anim_adj, feat = o$feat)),
                 vapply(OUT, `[[`, "", "key")),
        file.path(RES, "primary_benchmark_draws.rds"))
cat(sprintf("\nsex-stratified vs pooled estimator: largest change in rho = %.3f\n",
            max(abs(bench$rho - bench$rho_pooled))))

# ---------------------------------------------------------
# 6. Audit: is column-resampling the per-sample ssGSEA matrix exact?
# ---------------------------------------------------------
x <- ALT194$`GSE194151 as deposited`; M <- x$L[rowSums(x$L > 0) >= 2, , drop = FALSE]
full <- run_ssgsea(M, COLL$`Hallmark 50`)
cols <- c(x$ct[draw(x$sex_ct)], x$ds[draw(x$sex_ds)])           # a bootstrap draw, with duplicates
Mb <- M[, cols, drop = FALSE]; colnames(Mb) <- make.unique(cols)
reb <- run_ssgsea(Mb, COLL$`Hallmark 50`)
fromfull <- full[rownames(reb), cols, drop = FALSE]
r <- reb / fromfull; k <- median(r[is.finite(r)])
dev <- max(abs(reb - k * fromfull)) / max(abs(reb))
cat(sprintf("\n=== ssGSEA audit: re-scoring a bootstrap draw vs resampling precomputed columns ===\n"))
cat(sprintf("  scalar k = %.6f | max relative deviation after scaling = %.2e | %s\n", k, dev,
            if (dev < 1e-8) "EXACT up to one positive scalar" else "NOT exact - revisit"))

message("\nWrote results/primary_benchmark_points.csv and results/primary_benchmark_draws.rds")
