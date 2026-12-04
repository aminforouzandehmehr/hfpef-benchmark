# =========================================================
# 26. WHICH PROGRAMS REPRODUCE, AND AGAINST WHICH HUMAN REFERENCE?
#
# R/18 and R/19 summarize agreement with one number per comparison. This script
# asks the question a reader choosing a model needs answered: which biological
# programs change consistently across laboratories, and does a model's apparent
# agreement with human HFpEF survive a change of human reference?
#
# ONE EFFECT DEFINITION FOR EVERY DATASET. Some references exist only as
# gene-level summary tables (human protein; human single-nucleus results), so
# per-sample scores such as ssGSEA cannot be used throughout. Every dataset is
# therefore reduced to a gene-level effect vector (disease minus control, log2
# scale, sex-stratified where samples are available), and a program's effect is
# the rank-biserial correlation
#       r_rb = 2 x AUC - 1,
# where AUC is the probability that a program gene has a larger effect than a
# gene outside the program in that dataset. r_rb is unit-free, lies in [-1, 1],
# and is 0 when the program's genes are not shifted relative to the rest of the
# measured transcriptome or proteome. Programs are the 50 MSigDB Hallmark sets,
# fixed in advance; a program is scored only where >= MIN_PRESENT of its genes
# are measured, and that count is reported.
#
# DATASETS
#   mouse, HFD+L-NAME   GSE284354, GSE180065, GSE194151 (18 unflagged samples),
#                       and their consensus (mean effect over shared genes)
#   mouse, db/db+Aldo   GSE284354 (one cohort; a second model, not a replicate)
#   mouse, sensitivity  GSE194151 as deposited / females only; GSE236584 under
#                       both label assignments
#   human, resampled    bulk RNA, septal biopsies: HFpEF and HFrEF vs controls
#   human, fixed        myocardial protein, two HFpEF subgroups (summary log2FC);
#                       single-nucleus cell-type results when the published
#                       tables have been prepared by R/26a
#
# UNCERTAINTY. Mice are resampled within cohort x group x sex and participants
# within disease x sex; the same draws are run on plain and on small-sample
# adjusted matrices (R/18). References available only as summary tables are
# FIXED, so intervals against them reflect the mouse contribution alone.
# Draws are saved; intervals are built by R/18b with the calibrated construction.
#
# OUTPUT
#   program_effects_points.csv / program_effects_draws.rds
#       r_rb per dataset x program, with gene coverage
#   reference_dependence_points.csv / reference_dependence_draws.rds
#       Spearman correlation of each mouse dataset with each human reference at
#       gene level, across the Hallmark programs, and across matched oxidative
#       phosphorylation genes
#   program_loco.csv
#       leave-one-cohort-out agreement of program effects
#   oxphos_gene_effects.csv
#       per-gene effects on the matched oxidative phosphorylation set
#
# Run from repo root:  Rscript R/26_program_map.R
# =========================================================

PROJ <- getwd()
s19 <- readLines(file.path(PROJ, "R/19_crossspecies_resampled.R"))
# loaders, estimator, resampling helpers, human RNA (RVS/LVS, H_pef, H_ref) and protein (PROT)
eval(parse(text = paste(s19[1:(grep("^# 2\\. Mouse cohorts", s19)[1] - 2)], collapse = "\n")), envir = globalenv())
suppressPackageStartupMessages(library(msigdbr))
B <- as.integer(Sys.getenv("B", "2000")); CORES <- as.integer(Sys.getenv("CORES", "4")); MIN_PRESENT <- 10

# ---------------------------------------------------------
# 1. Datasets
# ---------------------------------------------------------
with_sex <- function(x, a, b) { x$sex_ct <- a; x$sex_ds <- b; x }
dbdb <- local({
  L <- readRDS(file.path(PROJ, "data/processed/expr_dbdbAldo_log.rds")); rownames(L) <- toupper(rownames(L))
  m <- read.csv(file.path(PROJ, "data/processed/samples_dbdbAldo.csv"), stringsAsFactors = FALSE)
  id <- sprintf("%03d", m$sample); id[!id %in% colnames(L)] <- as.character(m$sample)[!id %in% colnames(L)]
  stopifnot(all(id %in% colnames(L)), !anyDuplicated(rownames(L)))
  k <- m$treatment == "Control"
  list(L = L, ct = id[k], ds = id[!k], sex_ct = m$sex[k], sex_ds = m$sex[!k])
})
g236 <- { x <- load_GSE236584(); with_sex(x, rep("M", length(x$ct)), rep("M", length(x$ds))) }
r236 <- g236; r236[c("ct", "ds", "sex_ct", "sex_ds")] <- g236[c("ds", "ct", "sex_ds", "sex_ct")]
MOUSE <- list(
  `HFD+L-NAME | GSE284354` = with_sex(load_GSE284354(), c("M","M","F","F"), c("M","M","F","F")),
  `HFD+L-NAME | GSE180065` = { x <- load_GSE180065(); with_sex(x, rep("M", length(x$ct)), rep("M", length(x$ds))) },
  `HFD+L-NAME | GSE194151` = GSE194151_set("unflagged"),
  `db/db+Aldo | GSE284354` = dbdb,
  `sensitivity | GSE194151 as deposited` = GSE194151_set("as deposited"),
  `sensitivity | GSE194151 females only` = GSE194151_set("females only"),
  `sensitivity | GSE236584 as deposited` = g236,
  `sensitivity | GSE236584 reversed`     = r236)
PRIMARY <- names(MOUSE)[1:3]; CONS <- "HFD+L-NAME | consensus of 3"
prep <- function(x) {                       # detection filter, then the matrix used for adjusted draws
  L <- x$L[, c(x$ct, x$ds), drop = FALSE]; L <- L[rowSums(L > 0) >= 2 & is.finite(rowSums(L)), , drop = FALSE]
  x$L <- L; x$La <- adjust(L, x); x
}
MOUSE <- lapply(MOUSE, prep)
HUM <- list(`Human bulk RNA, HFpEF` = prep(H_pef), `Human bulk RNA, HFrEF` = prep(H_ref))
FIXED <- list(`Human protein, HFpEF subgroup 1` = PROT[[1]], `Human protein, HFpEF subgroup 2` = PROT[[2]])
f_sn <- file.path(PROJ, "data/external/hahn2026/celltype_effects.csv")
if (file.exists(f_sn)) {
  sn <- suppressMessages(read_csv(f_sn, show_col_types = FALSE))
  for (ct in unique(sn$reference)) { d <- sn[sn$reference == ct, ]; FIXED[[ct]] <- setNames(d$logFC, toupper(d$gene)) }
  message("single-nucleus references added: ", paste(unique(sn$reference), collapse = "; "))
} else message("single-nucleus references not prepared (", basename(f_sn), " absent); run R/26a first to include them")
FIXED <- lapply(FIXED, function(v) { v <- v[is.finite(v) & !is.na(names(v)) & names(v) != ""]; v[!duplicated(names(v))] })
for (n in names(MOUSE)) message(sprintf("%-40s %5d genes  %2d v %2d", n, nrow(MOUSE[[n]]$L), length(MOUSE[[n]]$ct), length(MOUSE[[n]]$ds)))
for (n in names(HUM))   message(sprintf("%-40s %5d genes  %2d v %2d", n, nrow(HUM[[n]]$L), length(HUM[[n]]$ct), length(HUM[[n]]$ds)))
for (n in names(FIXED)) message(sprintf("%-40s %5d genes  (summary table, fixed)", n, length(FIXED[[n]])))

# ---------------------------------------------------------
# 2. Programs and the rank-biserial statistic
# ---------------------------------------------------------
hall <- function(sp_) { d <- msigdbr(species = sp_, collection = "H"); split(toupper(d$gene_symbol), sub("^HALLMARK_", "", d$gs_name)) }
H_MM <- hall("Mus musculus"); H_HS <- hall("Homo sapiens"); PROG <- names(H_HS); stopifnot(identical(PROG, names(H_MM)))
CONS_GENES <- Reduce(intersect, lapply(MOUSE[PRIMARY], function(x) rownames(x$L)))
UNIV <- c(lapply(MOUSE, function(x) rownames(x$L)), setNames(list(CONS_GENES), CONS),
          lapply(HUM, function(x) rownames(x$L)), lapply(FIXED, names))
IS_MOUSE <- names(UNIV) %in% c(names(MOUSE), CONS)
IDX <- lapply(seq_along(UNIV), function(i) { sets <- if (IS_MOUSE[i]) H_MM else H_HS
  lapply(sets, function(g) which(UNIV[[i]] %in% g)) }); names(IDX) <- names(UNIV)
COVER <- bind_rows(lapply(names(UNIV), function(n) tibble(dataset = n, program = PROG,
  n_in_set = lengths(if (n %in% c(names(MOUSE), CONS)) H_MM else H_HS), n_present = lengths(IDX[[n]]), n_universe = length(UNIV[[n]]))))
# gene sets for the three comparison levels
MNAMES <- c(names(MOUSE), CONS); RNAMES <- c(names(HUM), names(FIXED))
COMMON <- lapply(MNAMES, function(m) lapply(RNAMES, function(r) intersect(UNIV[[m]], UNIV[[r]])))
# Matched oxidative phosphorylation genes: measured in every primary mouse dataset and every CORE
# reference (bulk RNA, protein, and nuclear RNA of all nuclei and of cardiomyocytes). Fibroblast and
# endothelial nuclei express too few of these genes to be required; they are compared on the subset
# they measure, and that count is reported.
OX_CORE <- setdiff(RNAMES, grep("fibroblast|endothelial", RNAMES, value = TRUE))
OX <- Reduce(intersect, c(list(H_HS$OXIDATIVE_PHOSPHORYLATION, H_MM$OXIDATIVE_PHOSPHORYLATION),
                          UNIV[c(PRIMARY, "db/db+Aldo | GSE284354", OX_CORE)]))
OXR <- lapply(setNames(RNAMES, RNAMES), function(r) intersect(OX, UNIV[[r]]))
message(sprintf("matched oxidative phosphorylation genes in every primary dataset and core reference: %d (%s)", length(OX),
                paste(sprintf("%s %d", sub("^Human ", "", RNAMES), lengths(OXR)), collapse = "; ")))
OX_OK <- vapply(MNAMES, function(m) all(OX %in% UNIV[[m]]), logical(1))

# Genes whose HFpEF and DCM responses differ in human nuclei (formal between-disease contrast,
# Hahn 2026 Supplemental Table 16), with the two component effects. Each dataset's effects are
# correlated with the contrast on exactly those genes. About half of them change in DCM only, so the
# list is not an HFpEF signature; R/26b repeats the correlation on subsets.
f_dc <- file.path(PROJ, "data/external/hahn2026/hfpef_vs_dcm_contrast.csv")
DCM <- list(); DSTAT <- c("HFpEF minus DCM contrast", "HFpEF vs control", "DCM vs control")
if (file.exists(f_dc)) {
  dcx <- suppressMessages(read_csv(f_dc, show_col_types = FALSE)) %>% filter(cell_type %in% c("Cardiomyocyte", "Pseudo-bulk")) %>%
    mutate(cell = ifelse(cell_type == "Pseudo-bulk", "all nuclei", "cardiomyocytes")) %>% filter(!duplicated(paste(cell, gene)))
  DCM <- lapply(split(dcx, dcx$cell), function(d) { m <- as.matrix(d[, c("contrast_logFC", "hfpef_logFC", "dcm_logFC")]); rownames(m) <- d$gene
    colnames(m) <- DSTAT; m })
}
DNAMES <- c(MNAMES, names(HUM))
DGENES <- lapply(DCM, function(m) lapply(setNames(DNAMES, DNAMES), function(n) intersect(UNIV[[n]], rownames(m))))

# ---------------------------------------------------------
# 3. Point estimates and resampling
# ---------------------------------------------------------
# The estimator is linear in the samples, so a draw is a weight vector w with effect = L %*% w.
# Draws are generated in blocks: one matrix product per dataset, column ranks, then rank sums.
wmat <- function(x, B) {
  cols <- c(x$ct, x$ds); sx <- c(x$sex_ct, x$sex_ds); arm <- rep(c(-1, 1), c(length(x$ct), length(x$ds)))
  st <- intersect(unique(x$sex_ct), unique(x$sex_ds)); S <- length(st)
  W <- matrix(0, length(cols), B, dimnames = list(cols, NULL)); w0 <- setNames(numeric(length(cols)), cols)
  for (a in c(-1, 1)) for (k in st) {
    j <- which(arm == a & sx == k); n <- length(j)
    cnt <- matrix(tabulate(sample.int(n, n * B, TRUE) + n * (rep(seq_len(B), each = n) - 1L), n * B), n, B)
    W[j, ] <- a * cnt / (n * S); w0[j] <- a / (n * S)
  }
  list(W = W, w0 = w0)
}
cranks <- function(X) matrixStats::colRanks(X, ties.method = "average", preserveShape = TRUE)
colsp <- function(X, Y) {                       # Spearman of matching columns; a one-column X or Y is recycled
  rx <- cranks(X); ry <- cranks(Y); rx <- sweep(rx, 2, colMeans(rx)); ry <- sweep(ry, 2, colMeans(ry))
  if (ncol(rx) == 1 && ncol(ry) > 1) rx <- rx[, rep(1, ncol(ry)), drop = FALSE]
  if (ncol(ry) == 1 && ncol(rx) > 1) ry <- ry[, rep(1, ncol(rx)), drop = FALSE]
  colSums(rx * ry) / sqrt(colSums(rx^2) * colSums(ry^2))
}
by_set <- function(idx, K, f) {                 # programs x K, also when K = 1
  o <- vapply(idx, function(i) if (length(i) < MIN_PRESENT) rep(NA_real_, K) else f(i), numeric(K))
  if (is.null(dim(o))) matrix(o, ncol = 1, dimnames = list(names(idx), NULL)) else t(o)
}
rb_cols <- function(E, idx) { R <- cranks(E); n <- nrow(E)
  by_set(idx, ncol(E), function(i) { m <- length(i); 2 * (colSums(R[i, , drop = FALSE]) - m * (m + 1) / 2) / (m * (n - m)) - 1 }) }
med_cols <- function(E, idx) by_set(idx, ncol(E), function(i) matrixStats::colMedians(E[i, , drop = FALSE]))
LEVELS3 <- c("Gene level", "Hallmark programs", "OxPhos genes")

# evaluate(): E is a named list of genes x K effect matrices (K = 1 for fixed references)
evaluate <- function(E) {
  K <- max(vapply(E, ncol, 1L))
  prog <- lapply(names(E), function(n) rb_cols(E[[n]], IDX[[n]])); names(prog) <- names(E)
  med  <- lapply(names(E), function(n) med_cols(E[[n]], IDX[[n]])); names(med) <- names(E)
  conc <- array(NA_real_, c(length(MNAMES), length(RNAMES), 3, K), list(MNAMES, RNAMES, LEVELS3, NULL))
  for (i in seq_along(MNAMES)) for (j in seq_along(RNAMES)) {
    m <- MNAMES[i]; r <- RNAMES[j]; g <- COMMON[[i]][[j]]
    conc[i, j, 1, ] <- colsp(E[[m]][g, , drop = FALSE], E[[r]][g, , drop = FALSE])
    ok <- is.finite(prog[[m]][, 1]) & is.finite(prog[[r]][, 1])
    conc[i, j, 2, ] <- colsp(prog[[m]][ok, , drop = FALSE], prog[[r]][ok, , drop = FALSE])
    go <- OXR[[r]]
    if (OX_OK[i] && length(go) >= 30) conc[i, j, 3, ] <- colsp(E[[m]][go, , drop = FALSE], E[[r]][go, , drop = FALSE])
  }
  wide <- function(L) { L <- lapply(L, function(a) if (ncol(a) == 1 && K > 1) a[, rep(1, K), drop = FALSE] else a)
    simplify2array(L) }                          # program x K x dataset
  dcm <- array(NA_real_, c(length(DNAMES), length(DCM), length(DSTAT), K), list(DNAMES, names(DCM), DSTAT, NULL))
  for (n in DNAMES) for (cl in names(DCM)) { g <- DGENES[[cl]][[n]]
    if (length(g) >= 50) for (st in DSTAT) dcm[n, cl, st, ] <- colsp(E[[n]][g, , drop = FALSE], DCM[[cl]][g, st, drop = FALSE]) }
  list(prog = wide(prog), med = wide(med), conc = conc, dcm = dcm)
}
# Effects are rounded to 1e-10 before ranking: a matrix product leaves rounding error of ~1e-16 on
# genes whose effects are exactly equal (thousands of low-count genes), which would otherwise break
# those ties at random.
effects_from <- function(WM, WH, which) {       # which = "L" (plain) or "La" (adjusted)
  me <- lapply(names(MOUSE), function(n) round(MOUSE[[n]][[which]][, rownames(WM[[n]]), drop = FALSE] %*% WM[[n]], 10)); names(me) <- names(MOUSE)
  me[[CONS]] <- round(Reduce(`+`, lapply(PRIMARY, function(p) me[[p]][CONS_GENES, , drop = FALSE])) / length(PRIMARY), 10)
  he <- lapply(names(HUM), function(n) round(HUM[[n]][[which]][, rownames(WH[[n]]), drop = FALSE] %*% WH[[n]], 10)); names(he) <- names(HUM)
  c(me, he, lapply(FIXED, function(v) matrix(v, ncol = 1, dimnames = list(names(v), NULL))))
}
point_w <- function(X) lapply(X, function(x) matrix(wmat(x, 1)$w0, ncol = 1, dimnames = list(c(x$ct, x$ds), NULL)))
PT <- evaluate(effects_from(point_w(MOUSE), point_w(HUM), "L"))
# self-test: the weight-matrix point estimate equals the direct estimator and the direct rank-biserial
local({ for (nm in names(MOUSE)) { x <- MOUSE[[nm]]; e <- round(sex_effect(x$L, x), 10); idx <- IDX[[nm]]; r <- rank(e); n <- length(e)
    direct <- vapply(idx, function(i) { m <- length(i); 2 * (sum(r[i]) - m * (m + 1) / 2) / (m * (n - m)) - 1 }, 1)
    stopifnot(max(abs(direct - PT$prog[, 1, nm])) < 1e-10) }
  message("tied gene effects per mouse dataset: ", paste(vapply(MOUSE, function(x) sum(duplicated(round(sex_effect(x$L, x), 10))), 1L), collapse = " "))
  x <- MOUSE[[3]]; e <- round(sex_effect(x$L, x), 10); h <- HUM[[1]]; g <- COMMON[[3]][[1]]
  stopifnot(abs(suppressWarnings(cor(e[g], round(sex_effect(h$L, h), 10)[g], method = "spearman")) -
                PT$conc[names(MOUSE)[3], names(HUM)[1], 1, 1]) < 1e-10)
  message("self-test passed: weight-matrix evaluation equals the direct estimator") })

BLOCK <- 100; t0 <- Sys.time()
blocks <- split(seq_len(B), ceiling(seq_len(B) / BLOCK))
DR <- mclapply(seq_along(blocks), function(bi) { set.seed(26e5 + bi); K <- length(blocks[[bi]])
  WM <- lapply(MOUSE, function(x) wmat(x, K)$W); WH <- lapply(HUM, function(x) wmat(x, K)$W)   # identical draws, two matrices
  list(plain = evaluate(effects_from(WM, WH, "L")), adjusted = evaluate(effects_from(WM, WH, "La")))
}, mc.cores = CORES)
stopifnot(all(vapply(DR, function(d) is.list(d) && !is.null(d$plain), logical(1))))
message(sprintf("%d draws in %.1f min", B, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
# stack blocks along the draw dimension; stored as prog/med = program x dataset x draw, conc = mouse x reference x level x draw
stack_pd <- function(v, what) { a <- do.call(abind3, lapply(DR, function(d) aperm(d[[v]][[what]], c(1, 3, 2)))); a }
abind3 <- function(...) { L <- list(...); d <- dim(L[[1]])
  out <- array(unlist(L), c(d[1], d[2], sum(vapply(L, function(a) dim(a)[3], 1L)))); dimnames(out) <- c(dimnames(L[[1]])[1:2], list(NULL)); out }
stack_conc <- function(v, what = "conc") { L <- lapply(DR, function(d) d[[v]][[what]]); d <- dim(L[[1]])
  out <- array(unlist(L), c(d[1:3], sum(vapply(L, function(a) dim(a)[4], 1L)))); dimnames(out) <- c(dimnames(L[[1]])[1:3], list(NULL)); out }
DRAWS <- list(prog = list(plain = stack_pd("plain", "prog"), adjusted = stack_pd("adjusted", "prog")),
              med  = list(plain = stack_pd("plain", "med"),  adjusted = stack_pd("adjusted", "med")),
              conc = list(plain = stack_conc("plain"), adjusted = stack_conc("adjusted")))
saveRDS(list(rank_biserial = DRAWS$prog, median_effect = DRAWS$med), file.path(RES, "program_effects_draws.rds"))
saveRDS(DRAWS$conc, file.path(RES, "reference_dependence_draws.rds"))
if (length(DCM)) saveRDS(list(plain = stack_conc("plain", "dcm"), adjusted = stack_conc("adjusted", "dcm")), file.path(RES, "hfpef_vs_dcm_draws.rds"))
PT <- list(prog = PT$prog[, 1, ], med = PT$med[, 1, ], conc = PT$conc[, , , 1],
           dcm = if (length(DCM)) array(PT$dcm[, , , 1], dim(PT$dcm)[1:3], dimnames(PT$dcm)[1:3]) else NULL)

# ---------------------------------------------------------
# 4. Tables
# ---------------------------------------------------------
kind <- function(n) case_when(n == CONS ~ "mouse consensus", grepl("^sensitivity", n) ~ "mouse sensitivity",
                              n %in% names(MOUSE) ~ "mouse cohort", n %in% names(HUM) ~ "human, resampled", TRUE ~ "human, fixed")
prog_tab <- as.data.frame(as.table(PT$prog), responseName = "r_rb", stringsAsFactors = FALSE) %>%
  rename(program = Var1, dataset = Var2) %>%
  left_join(as.data.frame(as.table(PT$med), responseName = "median_effect", stringsAsFactors = FALSE) %>%
              rename(program = Var1, dataset = Var2), by = c("program", "dataset")) %>%
  left_join(COVER, by = c("dataset", "program")) %>%
  mutate(kind = kind(dataset), resampled = !dataset %in% names(FIXED))
# global offset of each dataset: how many programs fall below the typical measured gene
offs <- bind_rows(lapply(dimnames(PT$prog)[[2]], function(n) tibble(dataset = n,
  programs_scored = sum(is.finite(PT$prog[, n])), programs_negative = sum(PT$prog[, n] < 0, na.rm = TRUE))))
write_csv(offs, file.path(RES, "program_effects_offsets.csv"))
write_csv(prog_tab, file.path(RES, "program_effects_points.csv"))

conc_tab <- as.data.frame(as.table(PT$conc), responseName = "rho", stringsAsFactors = FALSE) %>%
  rename(mouse = Var1, reference = Var2, level = Var3) %>% filter(!is.na(rho)) %>%
  mutate(mouse_kind = kind(mouse), reference_resampled = reference %in% names(HUM))
nfeat <- function(m, r, lv) switch(lv, `Gene level` = length(COMMON[[match(m, MNAMES)]][[match(r, RNAMES)]]),
  `Hallmark programs` = sum(is.finite(PT$prog[, m]) & is.finite(PT$prog[, r])), `OxPhos genes` = length(OXR[[r]]))
conc_tab$n_features <- mapply(nfeat, conc_tab$mouse, conc_tab$reference, conc_tab$level)
write_csv(conc_tab, file.path(RES, "reference_dependence_points.csv"))

typical <- function(e) median(e, na.rm = TRUE)       # the dataset's typical gene, for reading absolute effects
ox <- bind_rows(lapply(c(names(MOUSE)), function(n) { e <- sex_effect(MOUSE[[n]]$L, MOUSE[[n]])
                  if (all(OX %in% names(e))) tibble(dataset = n, gene = OX, effect = e[OX], dataset_median = typical(e)) }),
                lapply(names(HUM), function(n) { e <- sex_effect(HUM[[n]]$L, HUM[[n]])
                  tibble(dataset = n, gene = OX, effect = e[OX], dataset_median = typical(e)) }),
                lapply(names(FIXED), function(n) tibble(dataset = n, gene = OXR[[n]], effect = FIXED[[n]][OXR[[n]]], dataset_median = typical(FIXED[[n]]))))
write_csv(ox, file.path(RES, "oxphos_gene_effects.csv"))

if (length(DCM)) {
  dt <- as.data.frame(as.table(PT$dcm), responseName = "rho", stringsAsFactors = FALSE) %>%
    rename(dataset = Var1, nuclei = Var2, statistic = Var3) %>% filter(!is.na(rho)) %>%
    mutate(kind = kind(dataset), n_genes = mapply(function(n, cl) length(DGENES[[cl]][[n]]), dataset, nuclei))
  write_csv(dt, file.path(RES, "hfpef_vs_dcm_points.csv"))
  cat("\n================ correlation with the human HFpEF-minus-DCM contrast, on the genes where HFpEF and DCM differ ================\n")
  print(as.data.frame(dt %>% filter(kind != "mouse sensitivity") %>% transmute(dataset, nuclei, n_genes, statistic, rho = round(rho, 3)) %>%
    pivot_wider(names_from = statistic, values_from = rho)), row.names = FALSE)
}

# leave-one-cohort-out: mean program effect of two cohorts against the third
loco <- bind_rows(lapply(PRIMARY, function(h) { o <- setdiff(PRIMARY, h)
  f <- function(P) { a <- rowMeans(P[, o]); b <- P[, h]; ok <- is.finite(a) & is.finite(b)
    c(rho = sp(a[ok], b[ok]), sign_agree = mean(sign(a[ok]) == sign(b[ok])), n = sum(ok)) }
  pt <- f(PT$prog); dr <- apply(DRAWS$prog$adjusted, 3, function(P) { dimnames(P) <- dimnames(PT$prog); f(P)[1:2] })
  tibble(held_out = h, n_programs = pt[["n"]], rho = pt[["rho"]], sign_agreement = pt[["sign_agree"]],
         rho_draw_sd = sd(dr[1, ]), rho_draw_mean = mean(dr[1, ]), sign_draw_q025 = quantile(dr[2, ], .025), sign_draw_q975 = quantile(dr[2, ], .975)) }))
write_csv(loco, file.path(RES, "program_loco.csv"))

options(width = 220)
cat("\n================ gene coverage of the Hallmark programs (programs scored / median genes present) ================\n")
print(as.data.frame(COVER %>% group_by(dataset) %>% summarise(universe = first(n_universe), programs_scored = sum(n_present >= MIN_PRESENT),
  median_present = median(n_present), min_present = min(n_present), .groups = "drop")), row.names = FALSE)
cat("\n================ mouse vs human reference (point estimates) ================\n")
print(as.data.frame(conc_tab %>% filter(mouse_kind != "mouse sensitivity") %>% transmute(mouse, reference, level, rho = round(rho, 3)) %>%
  pivot_wider(names_from = level, values_from = rho)), row.names = FALSE)
cat("\n================ leave-one-cohort-out, Hallmark program effects ================\n")
print(as.data.frame(loco %>% mutate(across(where(is.numeric), ~round(.x, 3)))), row.names = FALSE)
message("\nWrote results/program_effects_*, reference_dependence_*, hfpef_vs_dcm_*, program_loco.csv, oxphos_gene_effects.csv")
