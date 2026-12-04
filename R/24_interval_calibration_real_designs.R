# =========================================================
# 24. INTERVAL CALIBRATION ON THE REAL DESIGNS
#
# An earlier script, R/23 (not part of this release), was a first diagnostic:
# independent gene errors, block averages instead of pathways, no sex strata, and
# a target estimated from the same replicates it scored. Its best construction
# held 87-95% coverage. This script replaces it with a calibration that copies
# what the analysis actually does.
#
#   noise      per-gene variance plus a correlated component, estimated
#              separately from the residuals (group x sex means removed) of
#              three real cohorts: the 18 GSE194151 samples that pass the
#              tissue-identity screen (R/25), GSE180065 and GSE236584. Each
#              simulated laboratory draws from its own cohort's model, so the
#              correlated-noise axes of two laboratories are aligned only as far
#              as the real ones are. The correlated component keeps the factors
#              whose singular values exceed a null of independent genes passed
#              through the same group-mean projection, with the null variance
#              subtracted (parallel analysis), so small-sample SVD noise is not
#              mistaken for co-expression.
#   pathways   the real curated eight-set panel, the MSigDB Hallmark sets and a
#              random subset of overlapping GO BP sets, on the real expressed
#              gene universe, scored with the same ssGSEA call
#   effects    coordinated within active pathways plus gene-specific parts,
#              each split into a component shared by both laboratories and a
#              laboratory-specific one
#   designs    the three primary pairings with their real sizes AND sex
#              composition (2M+2F / 2M+2F; 5M / 10M; 2M+7F / 2M+7F), the same
#              sex-stratified estimator and the same within-stratum resampling;
#              plus one strong-effect pairing (5 v 5 against 6 v 6) so that the
#              eight-set statistic reaches +/-1 and boundary handling is tested
#   truths     no shared effect (each laboratory responds, independently), low
#              and high agreement, and a strong identical effect
#   target     theta_n, the expected observed correlation at these sample sizes,
#              from a SEPARATE reference run. The gene-level correlation of the
#              TRUE effects is reported beside it, to show how far finite
#              cohorts attenuate it. The reference run under "no shared effect"
#              also gives the null spread of every statistic, and the coverage
#              run under it gives the rate at which an interval excludes zero
#              when nothing is shared.
#
# Every replicate stores the pieces of each construction, so constructions are
# compared at summary time and can be re-derived without recomputation:
#   percentile   draw quantiles
#   basic        2 x estimate - draw quantiles (reverse percentile)
#   SE (z)       atanh(estimate) +/- 1.96 SD(atanh(draws)); undefined if the
#                estimate or any draw is at +/-1
#   SE (raw)     estimate +/- 1.96 SD(draws), truncated to [-1, 1]
# each on plain draws and on draws from matrices whose within-stratum deviations
# were inflated by sqrt(n / (n - 1)) ("adjusted": a bootstrap within n animals
# understates the variance of a mean by (n - 1) / n).
# Coverage is reported with its Monte Carlo standard error, with the miss rate
# on each side, and separately for replicates whose estimate sits at +/-1.
#
# Run from repo root:  Rscript R/24_interval_calibration_real_designs.R
#   PILOT=1 runs a handful of replicates to check timing and signal strength.
# =========================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(GSVA); library(msigdbr); library(parallel)
})
PROJ <- getwd(); RES <- file.path(PROJ, "results")
s <- readLines(file.path(PROJ, "R/13_hfdlname_four_cohorts.R"))
eval(parse(text = paste(s[1:(grep("^COHORTS <- list", s)[1] - 1)], collapse = "\n")), envir = globalenv())

PILOT  <- Sys.getenv("PILOT") == "1"
CORES  <- as.integer(Sys.getenv("CORES", "8"))
R_COV  <- if (PILOT) 6 else 800      # replicates with resampling, scored for coverage
R_REF  <- if (PILOT) 24 else 1500    # independent replicates that define theta_n (1,500 in Table S3)
B      <- if (PILOT) 100 else 400
for (v in c("R_COV", "R_REF", "B")) if (nzchar(Sys.getenv(v))) assign(v, as.integer(Sys.getenv(v)))   # timing runs
N_GO   <- 200
set.seed(20260920)

# ---------------------------------------------------------
# Noise models: one per real cohort, so laboratories differ as they really do
# ---------------------------------------------------------
# Residuals are invariant to which group is called disease, so GSE236584 can serve here even
# though its labels are unresolved. GSE284354 has two animals per group x sex stratum (4 residual
# df), too few to estimate a covariance, so its design borrows the GSE236584 noise model.
RAW <- list(GSE194151 = GSE194151_set("unflagged"),
            GSE180065 = { y <- load_GSE180065(); y$sex_ct <- rep("M", length(y$ct)); y$sex_ds <- rep("M", length(y$ds)); y },
            GSE236584 = { y <- load_GSE236584(); y$sex_ct <- rep("M", length(y$ct)); y$sex_ds <- rep("M", length(y$ds)); y })
expressed <- function(y) { L <- y$L[, c(y$ct, y$ds)]; rownames(L)[rowMeans(L) > 1 & apply(L, 1, sd) > 0] }
genes <- Reduce(intersect, lapply(RAW, expressed)); N_GENES <- length(genes)
noise_model <- function(y) {
  L <- y$L[genes, c(y$ct, y$ds)]; n <- ncol(L)
  grp <- paste(c(rep("C", length(y$ct)), rep("D", length(y$ds))), c(y$sex_ct, y$sex_ds))
  Mg <- sapply(split(seq_len(n), grp), function(i) rowMeans(L[, i, drop = FALSE]))
  Rz <- L - Mg[, grp]; df <- n - length(unique(grp))
  vt <- rowSums(Rz^2) / df; vt <- pmax(vt, quantile(vt[vt > 0], 0.01))
  # projection that removes group means, applied to a null of independent genes
  P <- diag(n) - sapply(seq_len(n), function(j) (grp == grp[j]) / sum(grp == grp[j]))
  sv <- svd(Rz, nu = 10, nv = 0)
  null_d <- replicate(20, svd((sqrt(vt) * matrix(rnorm(N_GENES * n), N_GENES)) %*% P, nu = 0, nv = 0)$d[1:10])
  keep <- which(cumprod(sv$d[1:10] > apply(null_d, 1, quantile, 0.95)) == 1); K <- length(keep)
  fvar <- pmax(sv$d[keep]^2 - rowMeans(null_d^2)[keep], 0) / df
  FL <- if (K) sweep(sv$u[, keep, drop = FALSE], 2, sqrt(fvar), "*") else matrix(0, N_GENES, 0)
  ctl <- grep("^C ", colnames(Mg), value = TRUE)
  list(MU = rowMeans(Mg[, ctl, drop = FALSE]), FLOAD = FL, K = K, V_TOT = vt,
       V_IDIO = pmax(vt - rowSums(FL^2), 0.2 * vt), df = df,
       share6 = (sv$d^2 / sum(sv$d^2))[1:6], factor_share = sum(FL^2) / sum(vt), Mg = Mg)
}
NM <- lapply(RAW, noise_model)
for (n in names(NM)) message(sprintf(
  "noise model %s: %d genes, %d residual df; variance share of components 1-6 %s; %d factors exceed the independent-gene null, %.0f%% of residual variance after null subtraction",
  n, N_GENES, NM[[n]]$df, paste(sprintf("%.2f", NM[[n]]$share6), collapse = " "), NM[[n]]$K, 100 * NM[[n]]$factor_share))
# how aligned are the laboratories' correlated-noise axes? (0 = unrelated, 1 = identical)
for (i in 1:2) for (j in (i + 1):3) if (NM[[i]]$K && NM[[j]]$K)
  message(sprintf("  factor-subspace alignment %s vs %s: largest canonical correlation %.2f", names(NM)[i], names(NM)[j],
                  max(svd(crossprod(qr.Q(qr(NM[[i]]$FLOAD)), qr.Q(qr(NM[[j]]$FLOAD))))$d)))
g194 <- NM$GSE194151$Mg
SEXOFF <- (g194[, "C F"] + g194[, "D F"] - g194[, "C M"] - g194[, "D M"]) / 2     # female minus male, GSE194151
SD_REF <- sqrt(NM$GSE194151$V_TOT)             # common unit in which true effects are expressed

# ---------------------------------------------------------
# Gene sets on the expressed universe
# ---------------------------------------------------------
msig <- function(coll, sub = NULL) {
  d <- if (is.null(sub)) msigdbr(species = "Mus musculus", collection = coll)
       else msigdbr(species = "Mus musculus", collection = coll, subcollection = sub)
  split(toupper(d$gene_symbol), d$gs_name)
}
cur <- suppressMessages(read_csv(file.path(PROJ, "data/genesets/pathway_gene_sets.csv"), show_col_types = FALSE))
P8 <- lapply(split(toupper(cur$gene_symbol), cur$pathway_id), intersect, genes)
H  <- lapply(msig("H"), intersect, genes); H <- H[lengths(H) >= 5]
GO <- msig("C5", "GO:BP"); GO <- GO[lengths(GO) >= 15 & lengths(GO) <= 500]
GO <- lapply(GO, intersect, genes); GO <- GO[lengths(GO) >= 5]
GO <- GO[sample(length(GO), min(N_GO, length(GO)))]
stopifnot(all(lengths(P8) >= 5))
COLL <- list(`Curated 8` = P8, `Hallmark 50` = H, `GO BP subset` = GO)
# one ssGSEA call per cohort scores all three collections; names carry the collection
ALLSETS <- unlist(lapply(names(COLL), function(cn) setNames(COLL[[cn]], paste(cn, names(COLL[[cn]]), sep = "::"))), recursive = FALSE)
SET_COLL <- sub("::.*$", "", names(ALLSETS))
message(sprintf("sets: curated %d (sizes %s), Hallmark %d, GO BP %d", length(P8),
                paste(lengths(P8), collapse = "/"), length(H), length(GO)))

# ---------------------------------------------------------
# Truth: coordinated pathway effects + gene-specific effects
# ---------------------------------------------------------
TS <- c(H, GO, P8[!names(P8) %in% names(H)])   # effects are coordinated within these sets
MEM <- vapply(TS, function(g) genes %in% g, numeric(N_GENES)); CNT <- pmax(rowSums(MEM), 1)
make_truth <- function(share, scale, spread_curated = FALSE) {
  k <- length(TS); active <- rbinom(k, 1, 0.2)
  pc <- rnorm(k); pa <- rnorm(k); pb <- rnorm(k)
  if (spread_curated) {        # all eight curated sets respond, with well-separated effects, so the
    i8 <- match(names(P8), names(TS)); stopifnot(!anyNA(i8))      # eight-set statistic can reach +/-1
    active[i8] <- 1; pc[i8] <- sample(seq(-2.5, 2.5, length.out = 8))
  }
  pA <- as.vector(MEM %*% ((sqrt(share) * pc + sqrt(1 - share) * pa) * active)) / CNT
  pB <- as.vector(MEM %*% ((sqrt(share) * pc + sqrt(1 - share) * pb) * active)) / CNT
  sp_ <- rbinom(N_GENES, 1, 0.25); gc <- rnorm(N_GENES)
  gA <- (sqrt(share) * gc + sqrt(1 - share) * rnorm(N_GENES)) * sp_
  gB <- (sqrt(share) * gc + sqrt(1 - share) * rnorm(N_GENES)) * sp_
  # the true log fold change is the same quantity in every laboratory, in units of SD_REF
  list(EA = scale * SD_REF * (0.9 * pA + 0.35 * gA), EB = scale * SD_REF * (0.9 * pB + 0.35 * gB))
}
# Effect size is set so that the simulated statistics fall where the real ones do: with scale 2,
# "high agreement" gives gene-level 0.09-0.18 and Hallmark 0.40-0.51 (observed: 0.08-0.22 and
# 0.32-0.60), bootstrap SDs of 0.01-0.03 and 0.10-0.14 (observed: 0.015-0.026 and 0.11-0.16)
EFFECT_SCALE <- as.numeric(Sys.getenv("EFFECT_SCALE", "2"))
STRONG_MULT  <- as.numeric(Sys.getenv("STRONG_MULT", "6"))
TRUTH <- list(`no shared effect` = make_truth(0,    EFFECT_SCALE),   # each laboratory responds, independently
              `low agreement`    = make_truth(0.15, EFFECT_SCALE),
              `high agreement`   = make_truth(0.75, EFFECT_SCALE),
              `strong, identical effect` = make_truth(1, STRONG_MULT * EFFECT_SCALE, spread_curated = TRUE))
TRUE_RHO <- vapply(TRUTH, function(tr) suppressWarnings(cor(tr$EA, tr$EB, method = "spearman")), numeric(1))
message("gene-level correlation of the TRUE effects: ", paste(sprintf("%s %.3f", names(TRUE_RHO), TRUE_RHO), collapse = " | "))

# ---------------------------------------------------------
# Designs: real sizes and sex composition
# ---------------------------------------------------------
SPEC <- list(GSE284354 = list(ct = c("M","M","F","F"), ds = c("M","M","F","F"), noise = "GSE236584"),
             GSE180065 = list(ct = rep("M", 5), ds = rep("M", 10), noise = "GSE180065"),
             GSE194151 = list(ct = c(rep("M", 2), rep("F", 7)), ds = c(rep("M", 2), rep("F", 7)), noise = "GSE194151"),
             five      = list(ct = rep("M", 5), ds = rep("M", 5), noise = "GSE180065"),
             six       = list(ct = rep("M", 6), ds = rep("M", 6), noise = "GSE236584"))
PAIRS3 <- list(c("GSE284354", "GSE180065"), c("GSE284354", "GSE194151"), c("GSE180065", "GSE194151"))
CELLS <- c(
  unlist(lapply(c("no shared effect", "low agreement", "high agreement"), function(tn) lapply(PAIRS3, function(p)
    list(truth = tn, design = sprintf("%s-like vs %s-like", p[1], p[2]), a = p[1], b = p[2]))), recursive = FALSE),
  list(list(truth = "strong, identical effect", design = "5 v 5 vs 6 v 6", a = "five", b = "six")))
if (nzchar(Sys.getenv("ONLY_TRUTH"))) CELLS <- Filter(function(cl) cl$truth == Sys.getenv("ONLY_TRUTH"), CELLS)

sim_cohort <- function(E, spec) {
  sx <- c(spec$ct, spec$ds); dis <- c(rep(0, length(spec$ct)), rep(1, length(spec$ds))); n <- length(sx)
  nm <- NM[[spec$noise]]
  M <- nm$MU + outer(SEXOFF, (sx == "F") - 0.5) + outer(E, dis) + sqrt(nm$V_IDIO) * matrix(rnorm(N_GENES * n), N_GENES)
  if (nm$K) M <- M + nm$FLOAD %*% matrix(rnorm(nm$K * n), nm$K)
  dimnames(M) <- list(genes, paste0("s", seq_len(n)))
  list(L = M, ct = colnames(M)[dis == 0], ds = colnames(M)[dis == 1], sex_ct = spec$ct, sex_ds = spec$ds)
}
sex_effect <- function(M, x, ic = seq_along(x$ct), id = seq_along(x$ds)) {
  ct <- x$ct[ic]; ds <- x$ds[id]; scx <- x$sex_ct[ic]; sdx <- x$sex_ds[id]
  st <- intersect(unique(scx), unique(sdx))
  e <- vapply(st, function(k) rowMeans(M[, ds[sdx == k], drop = FALSE]) -
                              rowMeans(M[, ct[scx == k], drop = FALSE]), numeric(nrow(M)))
  if (is.null(dim(e))) e <- matrix(e, ncol = 1)
  rowMeans(e)
}
draw <- function(sex) unlist(lapply(split(seq_along(sex), sex),
                                    function(i) i[sample.int(length(i), length(i), replace = TRUE)]), use.names = FALSE)
adjust <- function(M, x) {             # inflate within-stratum deviations by sqrt(n / (n - 1))
  for (arm in c("ct", "ds")) {
    cols <- x[[arm]]; sx <- x[[paste0("sex_", arm)]]
    for (k in unique(sx)) { cc <- cols[sx == k]; n <- length(cc)
      if (n >= 2) { m <- rowMeans(M[, cc, drop = FALSE]); M[, cc] <- m + sqrt(n / (n - 1)) * (M[, cc, drop = FALSE] - m) } }
  }
  M
}
score <- function(mat) suppressWarnings(GSVA::gsva(GSVA::ssgseaParam(exprData = mat, geneSets = ALLSETS, minSize = 5),
                                                    verbose = FALSE))
sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))
LEVELS <- c("Gene level", names(COLL))
levels_of <- function(A, Bc) {
  sa <- score(A$L); sb <- score(Bc$L); pw <- intersect(rownames(sa), rownames(sb))
  out <- list(`Gene level` = list(SA = A$L, SB = Bc$L))
  for (cn in names(COLL)) { r <- pw[sub("::.*$", "", pw) == cn]; out[[cn]] <- list(SA = sa[r, , drop = FALSE], SB = sb[r, , drop = FALSE]) }
  out
}

# Resampling as weights. The estimator is linear in the samples, so one draw is a weight vector w
# with effect = M %*% w; B draws are one matrix product per level instead of B passes over the data.
wmat <- function(x, B) {
  cols <- c(x$ct, x$ds); sx <- c(x$sex_ct, x$sex_ds); arm <- rep(c(-1, 1), c(length(x$ct), length(x$ds)))
  st <- intersect(unique(x$sex_ct), unique(x$sex_ds)); S <- length(st)
  W <- matrix(0, length(cols), B, dimnames = list(cols, NULL)); W0 <- setNames(numeric(length(cols)), cols)
  for (a in c(-1, 1)) for (k in st) {
    j <- which(arm == a & sx == k); n <- length(j)
    cnt <- matrix(tabulate(sample.int(n, n * B, TRUE) + n * (rep(seq_len(B), each = n) - 1L), n * B), n, B)
    W[j, ] <- a * cnt / (n * S); W0[j] <- a / (n * S)
  }
  list(W = W, w0 = W0)
}
colsp <- function(X, Y) {                # Spearman correlation of matching columns
  rx <- matrixStats::colRanks(X, ties.method = "average", preserveShape = TRUE)
  ry <- matrixStats::colRanks(Y, ties.method = "average", preserveShape = TRUE)
  rx <- sweep(rx, 2, colMeans(rx)); ry <- sweep(ry, 2, colMeans(ry))
  colSums(rx * ry) / sqrt(colSums(rx^2) * colSums(ry^2))
}
local({                                  # self-test: weights and column-wise Spearman reproduce the direct code
  set.seed(1); A <- sim_cohort(rep(0, N_GENES), SPEC$GSE194151); Bc <- sim_cohort(rep(0, N_GENES), SPEC$GSE180065)
  wa <- wmat(A, 3); wb <- wmat(Bc, 3); idx <- function(x, w) { cn <- round(abs(w) * length(intersect(x$sex_ct, x$sex_ds)) *
      table(c(paste("c", x$sex_ct), paste("d", x$sex_ds)))[c(paste("c", x$sex_ct), paste("d", x$sex_ds))])
    list(ic = rep(seq_along(x$ct), cn[seq_along(x$ct)]), id = rep(seq_along(x$ds), cn[length(x$ct) + seq_along(x$ds)])) }
  for (b in 1:3) { ia <- idx(A, wa$W[, b]); ib <- idx(Bc, wb$W[, b])
    ea <- sex_effect(A$L, A, ia$ic, ia$id); eb <- sex_effect(Bc$L, Bc, ib$ic, ib$id)
    stopifnot(max(abs(ea - A$L %*% wa$W[, b])) < 1e-9, max(abs(eb - Bc$L %*% wb$W[, b])) < 1e-9,
              abs(sp(ea, eb) - colsp(A$L %*% wa$W, Bc$L %*% wb$W)[b]) < 1e-12) }
  stopifnot(max(abs(sex_effect(A$L, A) - A$L %*% wa$w0)) < 1e-9)
  message("self-test passed: weight-matrix resampling equals the direct estimator")
})

one_rep <- function(truth, cell, boot) {
  A <- sim_cohort(truth$EA, SPEC[[cell$a]]); Bc <- sim_cohort(truth$EB, SPEC[[cell$b]])
  lev <- levels_of(A, Bc)
  est <- vapply(lev, function(l) sp(sex_effect(l$SA, A), sex_effect(l$SB, Bc)), numeric(1))
  if (!boot) return(est)
  adj <- lapply(lev, function(l) list(SA = adjust(l$SA, A), SB = adjust(l$SB, Bc)))
  wa <- wmat(A, B)$W; wb <- wmat(Bc, B)$W          # the same animal draws serve plain and adjusted matrices
  chunks <- split(seq_len(B), ceiling(seq_len(B) / 100))        # blocks of 100 draws keep memory flat
  dr <- function(L) vapply(L, function(l) unlist(lapply(chunks, function(k)
    colsp(l$SA[, rownames(wa), drop = FALSE] %*% wa[, k, drop = FALSE],
          l$SB[, rownames(wb), drop = FALSE] %*% wb[, k, drop = FALSE])), use.names = FALSE), numeric(B))
  nl <- length(lev); D <- list(plain = dr(lev), adjusted = dr(adj))
  pieces <- function(e, v, corr) {
    z <- if (corr) suppressWarnings(atanh(v)) else v
    tibble(est = e, q_lo = quantile(v, .025, names = FALSE, na.rm = TRUE), q_hi = quantile(v, .975, names = FALSE, na.rm = TRUE),
           sd_raw = sd(v, na.rm = TRUE), sd_z = if (corr && all(is.finite(z)) && abs(e) < 1) sd(z) else NA_real_,
           mean_draw = mean(v, na.rm = TRUE), frac_draws_at_boundary = if (corr) mean(abs(v) >= 1 - 1e-12, na.rm = TRUE) else 0)
  }
  bind_rows(lapply(names(D), function(vn) bind_rows(lapply(seq_len(nl), function(j) {
    r <- bind_cols(tibble(quantity = "rho", level = LEVELS[j], resample = vn), pieces(est[j], D[[vn]][, j], TRUE))
    if (j > 1) r <- bind_rows(r, bind_cols(tibble(quantity = "pathway minus gene", level = LEVELS[j], resample = vn),
                                           pieces(est[j] - est[1], D[[vn]][, j] - D[[vn]][, 1], FALSE)))
    r }))))
}

# ---------------------------------------------------------
# Runs
# ---------------------------------------------------------
t0 <- Sys.time(); tag <- if (PILOT) "_pilot" else ""
ref_rows <- list(); cov_rows <- list()
for (cell in CELLS) {
  message(sprintf("[%s] %s | %s", format(Sys.time(), "%H:%M"), cell$truth, cell$design))
  tr <- TRUTH[[cell$truth]]
  ref <- do.call(rbind, mclapply(seq_len(R_REF), function(i) { set.seed(7e5 + i); one_rep(tr, cell, FALSE) },
                                 mc.cores = CORES))
  dref <- ref[, -1, drop = FALSE] - ref[, 1]
  ref_rows[[length(ref_rows) + 1]] <- bind_rows(
    tibble(truth = cell$truth, design = cell$design, quantity = "rho", level = LEVELS, theta_n = colMeans(ref),
           theta_mcse = apply(ref, 2, sd) / sqrt(nrow(ref)), sd_est = apply(ref, 2, sd),
           true_effect_rho_gene = TRUE_RHO[[cell$truth]],
           q025 = apply(ref, 2, quantile, .025), q975 = apply(ref, 2, quantile, .975),
           frac_est_at_boundary = colMeans(abs(ref) >= 1 - 1e-12)),
    tibble(truth = cell$truth, design = cell$design, quantity = "pathway minus gene", level = LEVELS[-1],
           theta_n = colMeans(dref), theta_mcse = apply(dref, 2, sd) / sqrt(nrow(dref)), sd_est = apply(dref, 2, sd),
           true_effect_rho_gene = TRUE_RHO[[cell$truth]],
           q025 = apply(dref, 2, quantile, .025), q975 = apply(dref, 2, quantile, .975), frac_est_at_boundary = 0))
  reps <- mclapply(seq_len(R_COV), function(i) { set.seed(3e5 + i); one_rep(tr, cell, TRUE) }, mc.cores = CORES)
  ok <- vapply(reps, is.data.frame, logical(1))
  if (!all(ok)) message(sprintf("   %d replicates failed", sum(!ok)))
  cov_rows[[length(cov_rows) + 1]] <- bind_rows(reps[ok], .id = "rep") %>% mutate(truth = cell$truth, design = cell$design)
  message(sprintf("   done, %.1f min so far", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  write_csv(bind_rows(ref_rows), file.path(RES, paste0("interval_calibration_targets", tag, ".csv")))
  write_csv(bind_rows(cov_rows), file.path(RES, paste0("interval_calibration_replicates", tag, ".csv")))
}
message(sprintf("\ntotal %.1f min; summarize with R/24b_interval_calibration_summary.R",
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
