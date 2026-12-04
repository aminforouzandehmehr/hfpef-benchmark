# =========================================================
# 26b. TWO SENSITIVITIES FOR THE HUMAN-REFERENCE COMPARISONS OF R/26
#
# A. COMMON GENE BACKGROUND. In R/26 a program's effect in a dataset is ranked
#    against the other genes measured in THAT dataset, so a comparison of human
#    bulk RNA with human nuclear RNA changes the reference and the gene
#    background together (13,265 genes in bulk RNA, 18,924 in pooled nuclei, with
#    different program coverage). Here both are held to one background: the genes
#    measured in every primary mouse cohort, the db/db+Aldo cohort, human bulk RNA
#    and the nuclear reference in question. Program membership is the same list of
#    genes in every dataset (members of the mouse AND the human version of the
#    Hallmark set that lie in the background). The difference between the two
#    correlations (nuclear minus bulk) is formed WITHIN each resampling draw, in
#    which mice and bulk RNA participants are resampled together; separate
#    intervals for the two correlations do not test whether they differ.
#    The nuclear reference is a published summary table and is fixed, so every
#    interval is conditional on its estimates.
#
# B. GENES WITH A SUPPORTED HFpEF EFFECT. The published between-disease table
#    lists every gene whose HFpEF and DCM responses differ; about half of them
#    change in DCM only. The correlation of R/26 is repeated on three subsets:
#    all listed genes, genes whose HFpEF effect is itself supported (adjusted
#    P < 0.05 under both published pipelines), and genes changed in DCM only.
#
# Draws use the seeds and the call order of R/26, so they are the same draws.
# The interval construction is that of R/_intervals.R. The simulation of R/24
# evaluated it for the cross-laboratory concordance statistics, not for the
# statistics of this script, where it is an approximation.
#
# OUTPUT  results/reference_common_background.csv
#         results/oxphos_common_background.csv
#         results/program_effects_common_background.csv
#         results/program_effects_by_background.csv, program_direction_by_background.csv
#         results/hfpef_vs_dcm_subsets.csv
#
# Run from repo root, after R/26 and R/19b:  Rscript R/26b_reference_sensitivities.R
# =========================================================

PROJ <- getwd()
s26 <- readLines(file.path(PROJ, "R/26_program_map.R"))
eval(parse(text = paste(s26[1:(grep("^BLOCK <- 100", s26)[1] - 1)], collapse = "\n")), envir = globalenv())
source(file.path(PROJ, "R/_intervals.R"))
dof <- suppressMessages(read_csv(file.path(RES, "degrees_of_freedom.csv"), show_col_types = FALSE))
dfc <- function(n) dof$df[dof$name == n][1]
ds_df <- function(d) case_when(
  d == "HFD+L-NAME | GSE284354" ~ dfc("GSE284354"), d == "HFD+L-NAME | GSE180065" ~ dfc("GSE180065"),
  d == "HFD+L-NAME | GSE194151" ~ dfc("GSE194151 unflagged"), d == "HFD+L-NAME | consensus of 3" ~ dfc("primary: 3 label-resolved cohorts"),
  d == "db/db+Aldo | GSE284354" ~ 15 - 4, d == "sensitivity | GSE194151 as deposited" ~ dfc("GSE194151 as deposited"),
  d == "sensitivity | GSE194151 females only" ~ dfc("GSE194151 females only"), grepl("GSE236584", d) ~ dfc("GSE236584"),
  d == "Human bulk RNA, HFpEF" ~ 24 + 41 - 4, d == "Human bulk RNA, HFrEF" ~ 24 + 30 - 4, TRUE ~ Inf)

# ---------------------------------------------------------
# A. common background
# ---------------------------------------------------------
BULK <- "Human bulk RNA, HFpEF"; NUC <- c("Human nuclear RNA, all nuclei", "Human nuclear RNA, cardiomyocyte")
MSET <- c(PRIMARY, "db/db+Aldo | GSE284354"); AROWS <- c(MSET, CONS, BULK)     # last row: bulk RNA against the nuclear reference
stopifnot(all(NUC %in% names(FIXED)))
BG <- lapply(setNames(NUC, NUC), function(r) Reduce(intersect, UNIV[c(MSET, BULK, r)]))
MEMB <- lapply(BG, function(g) lapply(setNames(PROG, PROG), function(p) which(g %in% intersect(H_MM[[p]], H_HS[[p]]))))
ALEV <- c("Gene level", "Hallmark programs"); ASTAT <- c("bulk RNA", "nuclear RNA", "nuclear minus bulk")
for (r in NUC) message(sprintf("common background with %-34s %5d genes; programs with >= %d members: %d (median members %g; oxidative phosphorylation %d)",
  r, length(BG[[r]]), MIN_PRESENT, sum(lengths(MEMB[[r]]) >= MIN_PRESENT), median(lengths(MEMB[[r]])), length(MEMB[[r]]$OXIDATIVE_PHOSPHORYLATION)))
# dataset-specific backgrounds for bulk RNA against each nuclear reference (R/26 has this for mouse rows only)
SPEC <- lapply(setNames(NUC, NUC), function(r) intersect(UNIV[[BULK]], UNIV[[r]]))

# the three primary cohorts on the genes measured in all three (the background of their consensus), mouse set versions
IDXC <- lapply(H_MM, function(g) which(CONS_GENES %in% g))
evalA <- function(E) {
  K <- max(vapply(E[c(MSET, BULK)], ncol, 1L)); rk <- function(v) rep_len(v, K)
  out <- array(NA_real_, c(length(AROWS), length(NUC), 2, 3, K), list(AROWS, NUC, ALEV, ASTAT, NULL))
  ox <- array(NA_real_, c(length(AROWS) + 1, length(NUC), K), list(c(AROWS, "nuclear reference"), NUC, NULL))
  spec <- array(NA_real_, c(length(NUC), 2, K), list(NUC, ALEV, NULL))
  pc <- array(NA_real_, c(length(PROG), length(AROWS) + 1, length(NUC), K), list(PROG, c(AROWS, "nuclear reference"), NUC, NULL))
  for (r in NUC) { g <- BG[[r]]; idx <- MEMB[[r]]; ok <- lengths(idx) >= MIN_PRESENT
    sub <- lapply(E[c(MSET, CONS, BULK, r)], function(a) a[g, , drop = FALSE]); pr <- lapply(sub, rb_cols, idx = idx)
    pk <- function(n) pr[[n]][ok, , drop = FALSE]
    for (m in c(MSET, CONS)) {
      out[m, r, 1, 1, ] <- rk(colsp(sub[[m]], sub[[BULK]])); out[m, r, 1, 2, ] <- rk(colsp(sub[[m]], sub[[r]]))
      out[m, r, 2, 1, ] <- rk(colsp(pk(m), pk(BULK)));       out[m, r, 2, 2, ] <- rk(colsp(pk(m), pk(r)))
    }
    out[BULK, r, 1, 2, ] <- rk(colsp(sub[[BULK]], sub[[r]])); out[BULK, r, 2, 2, ] <- rk(colsp(pk(BULK), pk(r)))
    for (n in AROWS) ox[n, r, ] <- rk(pr[[n]]["OXIDATIVE_PHOSPHORYLATION", ]); ox["nuclear reference", r, ] <- rk(pr[[r]]["OXIDATIVE_PHOSPHORYLATION", ])
    for (n in AROWS) pc[, n, r, ] <- if (ncol(pr[[n]]) == K) pr[[n]] else pr[[n]][, rep(1, K)]
    pc[, "nuclear reference", r, ] <- pr[[r]][, rep(1, K)]
    gs <- SPEC[[r]]; pb <- rb_cols(E[[BULK]], IDX[[BULK]]); pn <- rb_cols(E[[r]], IDX[[r]]); o2 <- is.finite(pb[, 1]) & is.finite(pn[, 1])
    spec[r, 1, ] <- rk(colsp(E[[BULK]][gs, , drop = FALSE], E[[r]][gs, , drop = FALSE])); spec[r, 2, ] <- rk(colsp(pb[o2, , drop = FALSE], pn[o2, , drop = FALSE]))
  }
  out[, , , 3, ] <- out[, , , 2, ] - out[, , , 1, ]
  pm <- array(NA_real_, c(length(PROG), length(PRIMARY), K), list(PROG, PRIMARY, NULL))
  for (m in PRIMARY) pm[, m, ] <- rb_cols(E[[m]][CONS_GENES, , drop = FALSE], IDXC)
  list(A = out, ox = ox, spec = spec, pc = pc, pm = pm)
}

# ---------------------------------------------------------
# B. subsets of the between-disease genes
# ---------------------------------------------------------
HF_SUP <- c("changed in HFpEF only", "changed in both, opposite directions", "changed in both, same direction, different size")
SUBSETS <- list(`all genes with a between-disease difference` = unique(dcx$class), `HFpEF effect supported` = HF_SUP,
                `changed in DCM only` = "changed in DCM only")
DSUB <- lapply(split(dcx, dcx$cell), function(d) lapply(SUBSETS, function(cl) d$gene[d$class %in% cl]))
BGEN <- lapply(setNames(names(DCM), names(DCM)), function(cl) lapply(setNames(DNAMES, DNAMES), function(n)
  lapply(DSUB[[cl]], function(s) intersect(DGENES[[cl]][[n]], s))))
evalB <- function(E) {
  K <- max(vapply(E[DNAMES], ncol, 1L))
  out <- array(NA_real_, c(length(DNAMES), length(DCM), length(SUBSETS), length(DSTAT), K), list(DNAMES, names(DCM), names(SUBSETS), DSTAT, NULL))
  for (n in DNAMES) for (cl in names(DCM)) for (s in names(SUBSETS)) { g <- BGEN[[cl]][[n]][[s]]
    if (length(g) >= 50) for (st in DSTAT) out[n, cl, s, st, ] <- rep_len(colsp(E[[n]][g, , drop = FALSE], DCM[[cl]][g, st, drop = FALSE]), K) }
  out
}

# ---------------------------------------------------------
# Point estimates and draws (the draws of R/26)
# ---------------------------------------------------------
run <- function(E) c(evalA(E), list(B = evalB(E)))
P0 <- run(effects_from(point_w(MOUSE), point_w(HUM), "L"))
# self-test: on the full list of between-disease genes, part B reproduces R/26
stopifnot(max(abs(P0$B[, , 1, , 1] - PT$dcm[, , , 1]), na.rm = TRUE) < 1e-12)
blocks <- split(seq_len(B), ceiling(seq_len(B) / 100)); t0 <- Sys.time()
DR <- mclapply(seq_along(blocks), function(bi) { set.seed(26e5 + bi); K <- length(blocks[[bi]])
  WM <- lapply(MOUSE, function(x) wmat(x, K)$W); WH <- lapply(HUM, function(x) wmat(x, K)$W)
  list(plain = run(effects_from(WM, WH, "L")), adjusted = run(effects_from(WM, WH, "La")))
}, mc.cores = CORES)
stopifnot(all(vapply(DR, function(d) is.list(d) && !is.null(d$plain), logical(1))))
message(sprintf("%d draws in %.1f min", B, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
stack <- function(v, what) { L <- lapply(DR, function(d) d[[v]][[what]]); d <- dim(L[[1]]); nd <- length(d)
  out <- array(unlist(L), c(d[-nd], sum(vapply(L, function(a) dim(a)[nd], 1L)))); dimnames(out) <- c(dimnames(L[[1]])[-nd], list(NULL)); out }
D <- lapply(c(plain = "plain", adjusted = "adjusted"), function(v) list(A = stack(v, "A"), ox = stack(v, "ox"), spec = stack(v, "spec"), pc = stack(v, "pc"), pm = stack(v, "pm"), B = stack(v, "B")))
# the draws are those of R/26: on the full gene list part B must reproduce its saved draws
local({ f <- file.path(RES, "hfpef_vs_dcm_draws.rds"); if (file.exists(f) && B == 2000) { old <- readRDS(f)$plain
  stopifnot(max(abs(old - D$plain$B[, , 1, , ]), na.rm = TRUE) < 1e-10); message("self-test passed: draws identical to those saved by R/26") } })

# ---------------------------------------------------------
# Tables
# ---------------------------------------------------------
kind <- function(n) case_when(n == CONS ~ "mouse consensus", grepl("^sensitivity", n) ~ "mouse sensitivity",
                              n %in% names(MOUSE) ~ "mouse cohort", n %in% names(HUM) ~ "human, resampled", TRUE ~ "human, fixed")
ivr <- function(est, p, a, df) { x <- interval_rho(est, p, a, df); c(x$lo, x$hi) }
ivd <- function(est, p, a, df) { x <- interval_diff(est, p, a, df); c(x$diff_lo, x$diff_hi) }
RD <- readRDS(file.path(RES, "reference_dependence_draws.rds"))
tabA <- bind_rows(lapply(NUC, function(r) bind_rows(lapply(ALEV, function(l) bind_rows(lapply(AROWS, function(m) {
  df <- min(ds_df(m), ds_df(BULK)); isref <- m == BULK
  one <- function(bg, n, eb, pb, ab, en, pn, an) { b <- if (isref) c(NA, NA) else ivr(eb, pb, ab, df); u <- ivr(en, pn, an, df)
    d <- if (isref) c(NA, NA) else ivd(en - eb, pn - pb, an - ab, df)
    tibble(dataset = m, nuclear_reference = r, level = l, background = bg, n_features = n,
           rho_bulk = if (isref) NA_real_ else eb, bulk_lo = b[1], bulk_hi = b[2], rho_nuclear = en, nuclear_lo = u[1], nuclear_hi = u[2],
           difference = if (isref) NA_real_ else en - eb, diff_lo = d[1], diff_hi = d[2], df = df) }
  nA <- if (l == "Gene level") length(BG[[r]]) else sum(lengths(MEMB[[r]]) >= MIN_PRESENT)
  common <- one("common", nA, P0$A[m, r, l, 1, 1], D$plain$A[m, r, l, 1, ], D$adjusted$A[m, r, l, 1, ],
                P0$A[m, r, l, 2, 1], D$plain$A[m, r, l, 2, ], D$adjusted$A[m, r, l, 2, ])
  specific <- if (isref) one("dataset-specific", if (l == "Gene level") length(SPEC[[r]]) else NA_integer_, NA, NA, NA,
                             P0$spec[r, l, 1], D$plain$spec[r, l, ], D$adjusted$spec[r, l, ])
    else one("dataset-specific", NA_integer_, PT$conc[m, BULK, l, 1], RD$plain[m, BULK, l, ], RD$adjusted[m, BULK, l, ],
             PT$conc[m, r, l, 1], RD$plain[m, r, l, ], RD$adjusted[m, r, l, ])
  bind_rows(specific, common) }))))))
write_csv(tabA, file.path(RES, "reference_common_background.csv"))

tabO <- bind_rows(lapply(NUC, function(r) bind_rows(lapply(dimnames(P0$ox)[[1]], function(n) { fixed <- n == "nuclear reference"
  i <- if (fixed) c(NA, NA) else ivr(P0$ox[n, r, 1], D$plain$ox[n, r, ], D$adjusted$ox[n, r, ], ds_df(n))
  tibble(dataset = if (fixed) r else n, nuclear_reference = r, n_background = length(BG[[r]]), n_members = length(MEMB[[r]]$OXIDATIVE_PHOSPHORYLATION),
         r_rb_common = P0$ox[n, r, 1], lo = i[1], hi = i[2], r_rb_specific = PT$prog["OXIDATIVE_PHOSPHORYLATION", 1, if (fixed) r else n]) }))))
write_csv(tabO, file.path(RES, "oxphos_common_background.csv"))

# every program on the common background, and whether the direction shared by the three cohorts survives it
tabP <- bind_rows(lapply(NUC, function(r) bind_rows(lapply(dimnames(P0$pc)[[2]], function(n) { fixed <- n == "nuclear reference"; d <- if (fixed) r else n
  bind_rows(lapply(PROG, function(p) { e <- P0$pc[p, n, r, 1]
    i <- if (fixed || !is.finite(e)) c(NA, NA) else ivr(e, D$plain$pc[p, n, r, ], D$adjusted$pc[p, n, r, ], ds_df(n))
    tibble(program = p, dataset = d, nuclear_reference = r, n_background = length(BG[[r]]), n_members = length(MEMB[[r]][[p]]),
           r_rb_common = e, lo = i[1], hi = i[2], r_rb_specific = PT$prog[p, 1, d]) })) }))))
write_csv(tabP, file.path(RES, "program_effects_common_background.csv"))
# direction shared by the three cohorts, and supported in each, under every background
PE <- suppressMessages(read_csv(file.path(RES, "program_effects.csv"), show_col_types = FALSE)) %>% filter(dataset %in% PRIMARY)
bgt <- bind_rows(
  PE %>% transmute(program, dataset, background = "own", n_background = n_universe, r_rb, lo, hi, median_log2FC = median_effect, med_lo, med_hi),
  bind_rows(lapply(PRIMARY, function(m) bind_rows(lapply(PROG, function(p) { e <- P0$pm[p, m, 1]; i <- ivr(e, D$plain$pm[p, m, ], D$adjusted$pm[p, m, ], ds_df(m))
    tibble(program = p, dataset = m, background = "three mouse cohorts", n_background = length(CONS_GENES), r_rb = e, lo = i[1], hi = i[2]) })))),
  tabP %>% filter(dataset %in% PRIMARY) %>% transmute(program, dataset, background = paste("mouse and human,", sub("Human nuclear RNA, ", "", nuclear_reference)),
                                                      n_background, r_rb = r_rb_common, lo, hi))
write_csv(bgt, file.path(RES, "program_effects_by_background.csv"))
BGS <- unique(bgt$background)
core <- bgt %>% group_by(program, background) %>% summarise(n = sum(is.finite(r_rb)), shared = n == 3 && abs(sum(sign(r_rb))) == 3,
    direction = ifelse(shared, ifelse(r_rb[1] > 0, "up", "down"), ""), supported = shared && all((lo > 0 & hi > 0) | (lo < 0 & hi < 0)), .groups = "drop")
medsh <- PE %>% group_by(program) %>% summarise(median_shared = abs(sum(sign(median_effect))) == 3, median_supported = median_shared && all((med_lo > 0) | (med_hi < 0)),
                                                median_direction = ifelse(median_shared, ifelse(median_effect[1] > 0, "up", "down"), ""), .groups = "drop")
corew <- core %>% select(program, background, direction, supported) %>% mutate(v = ifelse(direction == "", "", paste0(direction, ifelse(supported, "*", "")))) %>%
  select(program, background, v) %>% pivot_wider(names_from = background, values_from = v) %>% left_join(medsh %>%
    transmute(program, `median log2FC` = ifelse(median_shared, paste0(median_direction, ifelse(median_supported, "*", "")), "")), by = "program")
corew$n_backgrounds_shared <- rowSums(corew[, BGS] != "" & !is.na(corew[, BGS])); corew$same_direction_all <- apply(corew[, BGS], 1, function(v) length(unique(sub("\\*", "", v))) == 1 && v[1] != "")
write_csv(corew, file.path(RES, "program_direction_by_background.csv"))

shared <- function(M) { M <- M[rowSums(is.finite(M)) == ncol(M), , drop = FALSE]; rownames(M)[abs(rowSums(sign(M))) == ncol(M)] }
SH <- lapply(setNames(NUC, NUC), function(r) list(specific = shared(PT$prog[, 1, PRIMARY]), common = shared(P0$pc[, PRIMARY, r, 1])))

tabB <- as.data.frame(as.table(P0$B[, , , , 1]), responseName = "rho", stringsAsFactors = FALSE) %>%
  rename(dataset = Var1, nuclei = Var2, subset = Var3, statistic = Var4) %>% filter(!is.na(rho)) %>% as_tibble()
tabB <- bind_cols(tabB, bind_rows(lapply(seq_len(nrow(tabB)), function(i) { x <- tabB[i, ]
  v <- ivr(x$rho, D$plain$B[x$dataset, x$nuclei, x$subset, x$statistic, ], D$adjusted$B[x$dataset, x$nuclei, x$subset, x$statistic, ], ds_df(x$dataset))
  tibble(lo = v[1], hi = v[2], n_genes = length(BGEN[[x$nuclei]][[x$dataset]][[x$subset]])) }))) %>% mutate(kind = kind(dataset))
write_csv(tabB, file.path(RES, "hfpef_vs_dcm_subsets.csv"))

# ---------------------------------------------------------
# Report
# ---------------------------------------------------------
options(width = 230); f3 <- function(x, lo, hi) ifelse(is.na(x), "", sprintf("%+.2f [%+.2f, %+.2f]", x, lo, hi))
cat("\n================ A. bulk against nuclear reference: dataset-specific and common background ================\n")
print(as.data.frame(tabA %>% transmute(dataset = sub("HFD\\+L-NAME \\| ", "", dataset), nuclei = sub("Human nuclear RNA, ", "", nuclear_reference), level, background,
  n = n_features, bulk = f3(rho_bulk, bulk_lo, bulk_hi), nuclear = f3(rho_nuclear, nuclear_lo, nuclear_hi), nuclear_minus_bulk = f3(difference, diff_lo, diff_hi))), row.names = FALSE)
cat("\n================ oxidative phosphorylation, rank-biserial effect on the common background ================\n")
print(as.data.frame(tabO %>% transmute(dataset, nuclei = sub("Human nuclear RNA, ", "", nuclear_reference), n_members, common = f3(r_rb_common, lo, hi), specific = round(r_rb_specific, 2))), row.names = FALSE)
cat("\n================ programs sharing direction in the three HFD+L-NAME cohorts: own backgrounds against the common one ================\n")
for (r in NUC) { a <- SH[[r]]$specific; b <- SH[[r]]$common
  cat(sprintf("%-34s own backgrounds %d; common background %d; in both %d; lost: %s; gained: %s\n", r, length(a), length(b), length(intersect(a, b)),
              paste(tolower(setdiff(a, b)), collapse = ", "), paste(tolower(setdiff(b, a)), collapse = ", "))) }
cat(sprintf("Spearman of program effects, own against common background (all nuclei): %s\n", paste(sprintf("%s %.2f", sub(".*\\| ", "", PRIMARY),
  vapply(PRIMARY, function(m) sp(PT$prog[, 1, m], P0$pc[, m, NUC[1], 1]), 1)), collapse = "; ")))
cat("\n================ direction shared by the three HFD+L-NAME cohorts under each background (* = supported in each cohort) ================\n")
print(as.data.frame(core %>% group_by(background) %>% summarise(shared = sum(shared), supported = sum(supported))), row.names = FALSE)
print(as.data.frame(corew %>% arrange(desc(same_direction_all), desc(n_backgrounds_shared), program) %>% mutate(program = tolower(program))), row.names = FALSE)
cat("\n================ B. between-disease genes by subset ================\n")
print(as.data.frame(tabB %>% filter(kind != "mouse sensitivity") %>% transmute(dataset = sub("HFD\\+L-NAME \\| ", "", dataset), nuclei, subset, n_genes, statistic, v = f3(rho, lo, hi)) %>%
  pivot_wider(names_from = statistic, values_from = v)), row.names = FALSE)
message("\nWrote results/reference_common_background.csv, oxphos_common_background.csv, hfpef_vs_dcm_subsets.csv")
