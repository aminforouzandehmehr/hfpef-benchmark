# =========================================================
# 19. CROSS-SPECIES CONCORDANCE, RESAMPLING PEOPLE AND ANIMALS
#
# Replaces the gene-bootstrap intervals of R/14 and R/15 (earlier scripts that are
# not part of this release). Every interval here
# resamples biological units: mice within cohort x group x sex, and human
# participants within disease x sex. Each reference comparison keeps the
# structure of its own design:
#
#   R0  one mouse cohort, male vs female response (GSE194151, unflagged
#       samples: 2 v 2 males against 7 v 7 females). Reported with all 8 v 8
#       males as a sensitivity row, because 12 of those libraries carry
#       liver-specific RNA (R/25)
#   R0b one mouse cohort, one sex, one library batch: the GSE194151 females
#       split into two disjoint halves (3 v 3 against 4 v 4), median over
#       splits. This is the agreement two same-laboratory experiments of that
#       size reach, i.e. an empirical ceiling for small cohorts
#   R1  the SAME human participants, two ventricular regions. All 50 LVS
#       samples match an RVS sample exactly on age, sex, race, BMI, disease and
#       LVEF, so these are paired tissues from the same hearts; participants
#       are resampled jointly across the two regions
#   R2  one region, HFpEF vs HFrEF. Both contrasts use the SAME 24 controls,
#       so the controls are drawn once per replicate and shared; R2b repeats
#       it with the controls split into two disjoint halves, which removes the
#       correlated control error at the cost of noisier controls
#
# SPLIT STATISTICS (R0b, R2b). The reported value is the median over N_SPLIT
# random splits. Each resampling replicate reproduces that same statistic:
# participants (or mice) are drawn once, then split BY IDENTITY, so every copy
# of a resampled individual falls in the same half and the halves never share
# an individual; the replicate is the median over N_SPLIT such splits. Drawing
# once per replicate, rather than afresh inside every split, keeps the sampling
# variability of the split group in the replicate distribution - a median over
# independent redraws would average it away.
#   R3  human HFpEF RNA vs human HFpEF protein (protein is available only as
#       summary log2 fold changes, so only the RNA side is resampled)
#   R4  mouse vs human HFrEF, left ventricular septum
#   R5  mouse vs human HFpEF, right ventricular septum (the cross-species
#       estimate itself)
#   R6  mouse vs human HFpEF protein
#
# Human effects are sex-stratified like the mouse effects: human HFpEF is
# female-enriched relative to its controls (24F/17M vs 10F/14M).
#
# Mouse consensus: PRIMARY = mean of the three label-resolved HFD+L-NAME
# cohorts, GSE194151 restricted to its 18 unflagged samples. SENSITIVITY =
# GSE194151 as deposited (all 30) or females only; and four cohorts with
# GSE236584 under each label assignment.
#
# These are reference comparisons, not thresholds: they differ from the
# cross-species contrast in disease, tissue and design, and some share
# participants or controls.
#
# RESAMPLING is run in two modes on identical draws (the seed is reset per mode):
# "plain", and "adjusted", where each sample's deviation from its group x sex
# mean is first inflated by sqrt(n / (n - 1)) (see R/18). The adjustment leaves
# every group mean, and therefore every point estimate, unchanged; this is
# asserted. R/24 measures which mode has correct coverage; R/18b applies it.
#
# Run from repo root:  Rscript R/19_crossspecies_resampled.R
# =========================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(readxl); library(parallel)
})
PROJ <- getwd(); RES <- file.path(PROJ, "results")
s <- readLines(file.path(PROJ, "R/13_hfdlname_four_cohorts.R"))
eval(parse(text = paste(s[1:(grep("^COHORTS <- list", s)[1] - 1)], collapse = "\n")), envir = globalenv())
set.seed(20260919); B <- 2000
N_SPLIT <- 100; B_SPLIT <- 1000; CORES <- 4      # split statistics: B_SPLIT replicates x N_SPLIT splits

sex_effect <- function(M, x, ic = seq_along(x$ct), id = seq_along(x$ds)) {
  ct <- x$ct[ic]; ds <- x$ds[id]; sc <- x$sex_ct[ic]; sd <- x$sex_ds[id]
  strata <- intersect(unique(sc), unique(sd))
  e <- vapply(strata, function(k)
         rowMeans(M[, ds[sd == k], drop = FALSE]) - rowMeans(M[, ct[sc == k], drop = FALSE]),
         numeric(nrow(M)))
  if (is.null(dim(e))) e <- matrix(e, ncol = 1)
  setNames(rowMeans(e), rownames(M))
}
draw <- function(sex) unlist(lapply(split(seq_along(sex), sex),
                                    function(i) i[sample.int(length(i), length(i), replace = TRUE)]),
                             use.names = FALSE)
sp <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))
q  <- function(v, p) unname(quantile(v, p, na.rm = TRUE))
adjust <- function(M, x) {             # inflate within-stratum deviations by sqrt(n / (n - 1))
  for (arm in c("ct", "ds")) {
    cols <- x[[arm]]; sx <- x[[paste0("sex_", arm)]]
    for (k in unique(sx)) { cc <- cols[sx == k]; n <- length(cc)
      if (n >= 2) { m <- rowMeans(M[, cc, drop = FALSE])
        M[, cc] <- m + sqrt(n / (n - 1)) * (M[, cc, drop = FALSE] - m) } }
  }
  M
}
# eff(): effect from the original matrix (point estimates) or from the matrix used for resampling
eff <- function(x, ic = NULL, id = NULL, g = NULL) {
  M <- if (is.null(ic)) x$L else x$Lb
  if (!is.null(g)) M <- M[g, , drop = FALSE]
  if (is.null(ic)) sex_effect(M, x) else sex_effect(M, x, ic, id)
}

# ---------------------------------------------------------
# 1. Human bulk RNA-seq, RVS and LVS, with sex and pairing
# ---------------------------------------------------------
HDIR <- hahn2021_folder()
deg  <- suppressMessages(read_csv(file.path(HDIR, "DEG_allresultsRVS.csv"), show_col_types = FALSE))
e2s  <- setNames(toupper(trimws(as.character(deg$external_gene_name))), as.character(deg$geneid))
hmat <- function(file) {
  hr <- suppressMessages(read_excel(file.path(HDIR, file)))
  m <- as.matrix(hr[, -1]); mode(m) <- "numeric"; rownames(m) <- unname(e2s[as.character(hr[[1]])])
  m <- m[!is.na(rownames(m)) & rownames(m) != "" & rownames(m) != "NA", , drop = FALSE]
  l <- log2(sweep(m, 2, colSums(m), "/") * 1e6 + 1)
  rowsum(l, rownames(l)) / as.vector(table(rownames(l))[rownames(rowsum(l, rownames(l)))])
}
RVS <- hmat("RawReads_RVS_Ensembl_geneName.xlsx")
LVS <- hmat("RawReads_LVS_Ensembl_geneName.xlsx")
g_h <- intersect(rownames(RVS), rownames(LVS)); RVS <- RVS[g_h, ]; LVS <- LVS[g_h, ]

clin <- read.csv(hahn2021_clinical(),
                 fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE) %>%
  transmute(id = as.character(SequenceRunId), tissue = `Tissue Abbr`, disease = `Disease Abbr`,
            sex = ifelse(tolower(Sex) == "female", "F", "M"),
            fp = paste(Age, Sex, Race, `BMI, kg/m2`, `Disease Abbr`, `LVEF, %`, sep = "|"))
rv <- clin %>% filter(tissue == "RVS", id %in% colnames(RVS))
lv <- clin %>% filter(tissue == "LVS", id %in% colnames(LVS)) %>%
  left_join(rv %>% select(fp, rvs_id = id), by = "fp")
stopifnot(!any(duplicated(lv$id)))       # each LVS sample must map to at most one RVS participant
message(sprintf("human RVS %d, LVS %d, LVS paired to an RVS participant %d",
                nrow(rv), nrow(lv), sum(!is.na(lv$rvs_id))))

hobj <- function(meta, M, dis) {
  c0 <- meta %>% filter(disease == "Normal"); d0 <- meta %>% filter(disease == dis)
  list(L = M[, c(c0$id, d0$id), drop = FALSE], ct = c0$id, ds = d0$id, sex_ct = c0$sex, sex_ds = d0$sex)
}
H_pef <- hobj(rv, RVS, "HFpEF"); H_ref <- hobj(rv, RVS, "HFrEF"); H_lvref <- hobj(lv, LVS, "HFrEF")
cat(sprintf("RVS sex, control %s | HFpEF %s | HFrEF %s\n",
    paste(table(H_pef$sex_ct), collapse = "F/M:"), paste(table(H_pef$sex_ds), collapse = "F/M:"),
    paste(table(H_ref$sex_ds), collapse = "F/M:")))

prot <- suppressMessages(read_csv(file.path(PROJ, "data/external/jani2025/human_hfpef_proteomics.csv"),   # made by R/19a
                                  show_col_types = FALSE)) %>%
  mutate(gene = toupper(trimws(gene_symbol))) %>% group_by(gene) %>%
  summarise(p1 = mean(hfpef1_log2FC, na.rm = TRUE), p2 = mean(hfpef2_log2FC, na.rm = TRUE), .groups = "drop")
PROT <- list(`protein subgroup 1` = setNames(prot$p1, prot$gene),
             `protein subgroup 2` = setNames(prot$p2, prot$gene))
PROT <- lapply(PROT, function(v) v[is.finite(v)])

# ---------------------------------------------------------
# 2. Mouse cohorts and consensus definitions
# ---------------------------------------------------------
with_sex <- function(x, a, b) { x$sex_ct <- a; x$sex_ds <- b; x }
MO <- list(
  GSE284354 = with_sex(load_GSE284354(), c("M","M","F","F"), c("M","M","F","F")),
  GSE180065 = { x <- load_GSE180065(); with_sex(x, rep("M", length(x$ct)), rep("M", length(x$ds))) },
  GSE194151 = GSE194151_set("unflagged"),
  GSE236584 = { x <- load_GSE236584(); with_sex(x, rep("M", length(x$ct)), rep("M", length(x$ds))) })
rev236 <- MO$GSE236584
rev236[c("ct", "ds", "sex_ct", "sex_ds")] <- MO$GSE236584[c("ds", "ct", "sex_ds", "sex_ct")]
ALL194 <- GSE194151_set("as deposited"); FEM194 <- GSE194151_set("females only")

CONS0 <- list(
  `primary: 3 label-resolved cohorts`   = MO[c("GSE284354", "GSE180065", "GSE194151")],
  `sensitivity: GSE194151 as deposited` = c(MO[c("GSE284354", "GSE180065")], list(GSE194151 = ALL194)),
  `sensitivity: GSE194151 females only` = c(MO[c("GSE284354", "GSE180065")], list(GSE194151 = FEM194)),
  `sensitivity: 4 cohorts, GSE236584 as deposited` = MO,
  `sensitivity: 4 cohorts, GSE236584 reversed`     = c(MO[1:3], list(GSE236584 = rev236)))
# restrict every cohort to the consensus gene set once, not on every draw
CONS0 <- lapply(CONS0, function(cl) {
  g <- Reduce(intersect, lapply(cl, function(x) rownames(x$L)))
  lapply(cl, function(x) { x$L <- x$L[g, c(x$ct, x$ds), drop = FALSE]; x })
})
cons_effect <- function(cl, boot = FALSE)
  rowMeans(sapply(cl, function(x) if (boot) eff(x, draw(x$sex_ct), draw(x$sex_ds)) else eff(x)))

# objects for the within-cohort and within-participant references
sexsub <- function(x, k) list(L = x$L, ct = x$ct[x$sex_ct == k], ds = x$ds[x$sex_ds == k],
                              sex_ct = rep(k, sum(x$sex_ct == k)), sex_ds = rep(k, sum(x$sex_ds == k)))
r0obj <- function(x) { gk <- rownames(x$L)[rowSums(x$L > 0) >= 2]; x$L <- x$L[gk, c(x$ct, x$ds)]
  list(m = sexsub(x, "M"), f = sexsub(x, "F"), n = length(gk)) }
R0_OBJ <- list(`unflagged samples` = r0obj(MO$GSE194151), `as deposited` = r0obj(ALL194))
XF0 <- r0obj(FEM194)$f                                  # GSE194151 females, detection-filtered

pr <- lv %>% filter(!is.na(rvs_id), disease %in% c("Normal", "HFrEF"))
P_R0 <- list(L = RVS[, pr$rvs_id], ct = pr$rvs_id[pr$disease == "Normal"], ds = pr$rvs_id[pr$disease == "HFrEF"],
             sex_ct = pr$sex[pr$disease == "Normal"], sex_ds = pr$sex[pr$disease == "HFrEF"])
P_L0 <- list(L = LVS[, pr$id], ct = pr$id[pr$disease == "Normal"], ds = pr$id[pr$disease == "HFrEF"],
             sex_ct = P_R0$sex_ct, sex_ds = P_R0$sex_ds)

sets <- suppressMessages(read_csv(file.path(PROJ, "data/genesets/pathway_gene_sets.csv"), show_col_types = FALSE))
OX <- toupper(sets$gene_symbol[sets$pathway_id == "HALLMARK_OXIDATIVE_PHOSPHORYLATION"])

# split statistic shared by R0b and R2b -------------------------------------------------
# split_ids(): assign the unique individuals behind a set of (possibly resampled) indices to two
# halves within each stratum, so that every copy of an individual lands in the same half
split_ids <- function(idx, strat) {
  a <- integer(0); b <- integer(0)
  for (k in unique(strat[idx])) {
    u <- unique(idx[strat[idx] == k]); u <- u[sample.int(length(u))]; h <- floor(length(u) / 2)
    a <- c(a, idx[idx %in% u[seq_len(h)]]); b <- c(b, idx[idx %in% u[-seq_len(h)]])
  }
  stopifnot(!length(intersect(a, b)))
  list(a = a, b = b)
}
med_splits <- function(f) median(replicate(N_SPLIT, f()), na.rm = TRUE)

# ---------------------------------------------------------
# 3. Rungs, once per resampling mode on identical draws
# ---------------------------------------------------------
run_mode <- function(MODE) {
  set.seed(20260919)
  prep <- function(x) { x$Lb <- if (MODE == "adjusted") adjust(x$L, x) else x$L; x }
  H_pef <- prep(H_pef); H_ref <- prep(H_ref); H_lvref <- prep(H_lvref)
  p_r <- prep(P_R0); p_l <- prep(P_L0); xf <- prep(XF0)
  CONS <- lapply(CONS0, function(cl) lapply(cl, prep))
  rows <- list(); DRAWS <- list()
  add <- function(rung, comparison, consensus, pt, bs, n, resampled) {
    key <- paste(rung, comparison, consensus, sep = " | ")
    DRAWS[[key]] <<- bs
    rows[[length(rows) + 1]] <<- tibble(key = key, rung = rung, comparison = comparison, consensus = consensus,
      n_genes = n, rho = pt, pct_lo = q(bs, .025), pct_hi = q(bs, .975), resampled = resampled)
  }

  # R0 mouse internal reference: male vs female response inside GSE194151
  for (tag in names(R0_OBJ)) {
    xm <- prep(R0_OBJ[[tag]]$m); xw <- prep(R0_OBJ[[tag]]$f)
    bs <- replicate(B, sp(eff(xm, draw(xm$sex_ct), draw(xm$sex_ds)), eff(xw, draw(xw$sex_ct), draw(xw$sex_ds))))
    add("R0", sprintf("mouse GSE194151: male vs female response (%s; %d v %d males)", tag,
                      length(xm$ct), length(xm$ds)), "-", sp(eff(xm), eff(xw)), bs, R0_OBJ[[tag]]$n,
        "animals within group x sex")
  }

  # R0b same laboratory, same sex, same batch: disjoint halves of the GSE194151 females
  half_stat <- function(ic, id, boot) {
    hc <- split_ids(ic, xf$sex_ct); hd <- split_ids(id, xf$sex_ds); M <- if (boot) xf$Lb else xf$L
    sp(sex_effect(M, xf, hc$a, hd$a), sex_effect(M, xf, hc$b, hd$b))
  }
  pt <- med_splits(function() half_stat(seq_along(xf$ct), seq_along(xf$ds), FALSE))
  bs <- unlist(mclapply(seq_len(B_SPLIT), function(i) { set.seed(4e5 + i)
    ic <- draw(xf$sex_ct); id <- draw(xf$sex_ds); med_splits(function() half_stat(ic, id, TRUE)) },
    mc.cores = CORES))
  add("R0b", "mouse GSE194151 females: disjoint halves (3 v 3 against 4 v 4)", "-", pt, bs, nrow(xf$L),
      "animals; split by identity, median over splits")

  # R1 same participants, two regions (HFrEF vs Normal), paired draw
  bs <- replicate(B, { ic <- draw(p_r$sex_ct); id <- draw(p_r$sex_ds)          # same people, both regions
    sp(eff(p_r, ic, id), eff(p_l, ic, id)) })
  add("R1", "human HFrEF, same participants: RVS vs LVS", "-", sp(eff(p_r), eff(p_l)), bs, nrow(RVS),
      "participants, paired across regions")

  # R2 one region, two diseases, shared controls drawn once per replicate
  bs <- replicate(B, { ic <- draw(H_pef$sex_ct)
    sp(eff(H_pef, ic, draw(H_pef$sex_ds)), eff(H_ref, ic, draw(H_ref$sex_ds))) })
  add("R2", "human RVS: HFpEF vs HFrEF (shared controls)", "-", sp(eff(H_pef), eff(H_ref)), bs, nrow(RVS),
      "participants; controls shared")

  # R2b same, controls split into two disjoint halves within sex.
  # The split is by participant identity AFTER the draw, so no participant can sit in both halves,
  # and point estimate and replicate are the same statistic (median over N_SPLIT splits).
  disj <- function(ic, i1, i2, boot) { h <- split_ids(ic, H_pef$sex_ct)
    Ma <- if (boot) H_pef$Lb else H_pef$L; Mb <- if (boot) H_ref$Lb else H_ref$L
    sp(sex_effect(Ma, H_pef, h$a, i1), sex_effect(Mb, H_ref, h$b, i2)) }
  pt <- med_splits(function() disj(seq_along(H_pef$ct), seq_along(H_pef$ds), seq_along(H_ref$ds), FALSE))
  bs <- unlist(mclapply(seq_len(B_SPLIT), function(i) { set.seed(5e5 + i)
    ic <- draw(H_pef$sex_ct); i1 <- draw(H_pef$sex_ds); i2 <- draw(H_ref$sex_ds)
    med_splits(function() disj(ic, i1, i2, TRUE)) }, mc.cores = CORES))
  add("R2b", "human RVS: HFpEF vs HFrEF (disjoint control halves)", "-", pt, bs, nrow(RVS),
      "participants; controls split by identity, median over splits")
  if (MODE == "plain") {
    # audit: the alternative order (split identities first, then resample within each half)
    alt <- unlist(mclapply(seq_len(400), function(i) { set.seed(6e5 + i)
      i1 <- draw(H_pef$sex_ds); i2 <- draw(H_ref$sex_ds); h <- split_ids(seq_along(H_pef$ct), H_pef$sex_ct)
      ra <- h$a[draw(H_pef$sex_ct[h$a])]; rb <- h$b[draw(H_pef$sex_ct[h$b])]
      sp(sex_effect(H_pef$L, H_pef, ra, i1), sex_effect(H_ref$L, H_ref, rb, i2)) }, mc.cores = CORES))
    cat(sprintf("\nR2b audit | point %.3f | SD of replicates: draw, split by identity, median of %d splits %.4f | split first, then draw within halves, single split %.4f\n",
                pt, N_SPLIT, sd(bs), sd(alt)))
  }

  set.seed(20260920)                 # both modes continue from the same state after the audit block

  # R3 human RNA vs human protein (RNA side resampled)
  e_pef <- eff(H_pef)
  for (pn in names(PROT)) {
    g <- intersect(names(e_pef), names(PROT[[pn]]))
    bs <- replicate(B, sp(eff(H_pef, draw(H_pef$sex_ct), draw(H_pef$sex_ds), g), PROT[[pn]][g]))
    add("R3", paste("human HFpEF: RNA vs", pn), "-", sp(e_pef[g], PROT[[pn]][g]), bs, length(g),
        "participants (RNA only; protein fixed)")
  }

  # R4-R6 mouse vs human, per consensus definition
  for (cn in names(CONS)) {
    cl <- CONS[[cn]]; m0 <- cons_effect(cl)
    g4 <- intersect(names(m0), rownames(LVS)); g5 <- intersect(names(m0), rownames(RVS))
    bs4 <- replicate(B, { m <- cons_effect(cl, TRUE)
      sp(m[g4], eff(H_lvref, draw(H_lvref$sex_ct), draw(H_lvref$sex_ds), g4)) })
    add("R4", "mouse vs human HFrEF (LVS)", cn, sp(m0[g4], eff(H_lvref)[g4]), bs4, length(g4), "mice and participants")
    bs5 <- replicate(B, { m <- cons_effect(cl, TRUE)
      sp(m[g5], eff(H_pef, draw(H_pef$sex_ct), draw(H_pef$sex_ds), g5)) })
    add("R5", "mouse vs human HFpEF (RVS)", cn, sp(m0[g5], e_pef[g5]), bs5, length(g5), "mice and participants")
    for (pn in names(PROT)) {
      g6 <- intersect(names(m0), names(PROT[[pn]]))
      bs6 <- replicate(B, sp(cons_effect(cl, TRUE)[g6], PROT[[pn]][g6]))
      add("R6", paste("mouse vs human HFpEF", pn), cn, sp(m0[g6], PROT[[pn]][g6]), bs6, length(g6),
          "mice (protein fixed)")
    }
  }

  # OxPhos on one matched gene set, primary consensus
  cl <- CONS[[1]]; m0 <- cons_effect(cl)
  go <- Reduce(intersect, list(OX, names(m0), rownames(RVS), names(PROT[[1]])))
  bsA <- replicate(B, sp(cons_effect(cl, TRUE)[go], eff(H_pef, draw(H_pef$sex_ct), draw(H_pef$sex_ds), go)))
  bsB <- replicate(B, sp(cons_effect(cl, TRUE)[go], PROT[[1]][go]))
  bsC <- replicate(B, sp(eff(H_pef, draw(H_pef$sex_ct), draw(H_pef$sex_ds), go), PROT[[1]][go]))
  add("OxPhos", "mouse vs human HFpEF RNA (matched OxPhos genes)", names(CONS)[1],
      sp(m0[go], e_pef[go]), bsA, length(go), "mice and participants")
  add("OxPhos", "mouse vs human HFpEF protein sg1 (matched OxPhos genes)", names(CONS)[1],
      sp(m0[go], PROT[[1]][go]), bsB, length(go), "mice (protein fixed)")
  add("OxPhos", "human HFpEF RNA vs protein sg1 (matched OxPhos genes)", "-",
      sp(e_pef[go], PROT[[1]][go]), bsC, length(go), "participants (RNA only)")

  list(points = bind_rows(rows), draws = DRAWS)
}

t0 <- Sys.time()
PL <- run_mode("plain");    message(sprintf("plain mode done, %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
AD <- run_mode("adjusted"); message(sprintf("adjusted mode done, %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
# the adjustment must not move any point estimate (split statistics are computed on the original
# matrices in both modes, with the same seed, so they must agree too)
stopifnot(identical(PL$points$key, AD$points$key), max(abs(PL$points$rho - AD$points$rho)) < 1e-6)
cat(sprintf("\nadjusted / plain SD of replicates, by rung (median): %s\n", paste(sprintf("%s %.2f",
    unique(PL$points$rung), tapply(sapply(AD$draws, sd) / sapply(PL$draws, sd), PL$points$rung, median)[unique(PL$points$rung)]),
    collapse = " | ")))

out <- PL$points
write_csv(out, file.path(RES, "crossspecies_points.csv"))
saveRDS(list(plain = PL$draws, adjusted = AD$draws), file.path(RES, "crossspecies_draws.rds"))
cat("\n================ CROSS-SPECIES, BIOLOGICAL RESAMPLING ================\n")
print(as.data.frame(out %>% transmute(rung, comparison = substr(comparison, 1, 62), consensus = substr(consensus, 1, 38),
  n = n_genes, rho = sprintf("%+.3f", rho))), row.names = FALSE)
message("\nWrote results/crossspecies_points.csv and results/crossspecies_draws.rds")
