# =========================================================
# 18b. INTERVALS FROM THE SAVED RESAMPLING DRAWS
#
# R/18, R/19 and R/26 save point estimates and every resampling draw (plain and
# small-sample adjusted). This script builds the reported intervals, so the
# construction can be changed and audited without recomputing anything.
#
# The construction is chosen by the calibration on the real designs (R/24,
# R/24b) and implemented once, in R/_intervals.R. Every alternative construction
# is written beside the reported one, and the last section counts how many
# statements of the form "the interval excludes zero" change between them.
#
# Intervals describe the statistic AS OBSERVED AT THESE SAMPLE SIZES (the
# expected value of the observed correlation), not agreement between the
# underlying effects, which finite cohorts attenuate (R/24, "true effects").
#
# Run from repo root:  Rscript R/18b_intervals.R      (after R/19b)
# =========================================================

suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr); library(tibble); library(purrr) })
RES <- file.path(getwd(), "results")
source("R/_intervals.R")
DFT <- read_csv(file.path(RES, "degrees_of_freedom.csv"), show_col_types = FALSE)
dfc <- function(n) { v <- DFT$df[match(n, DFT$name)]; stopifnot(!anyNA(v)); v }
npair <- function(s) vapply(strsplit(s, "v"), function(p) sum(as.integer(p)), numeric(1))

# ---------------------------------------------------------
# 1. Cross-laboratory benchmark
# ---------------------------------------------------------
pts <- read_csv(file.path(RES, "primary_benchmark_points.csv"), show_col_types = FALSE)
D   <- readRDS(file.path(RES, "primary_benchmark_draws.rds"))
# degrees of freedom per cohort: animals minus group x sex strata (other models: one stratum per arm)
coh_df <- function(cohort, labels, n) case_when(
  cohort == "GSE194151" & labels == "GSE194151 as deposited" ~ dfc("GSE194151 as deposited"),
  cohort == "GSE194151" & labels == "GSE194151 females only" ~ dfc("GSE194151 females only"),
  cohort == "GSE194151" ~ dfc("GSE194151 unflagged"),
  cohort %in% c("GSE284354", "GSE180065", "GSE236584") ~ DFT$df[match(cohort, DFT$name)],
  TRUE ~ npair(n) - 2)
pts <- pts %>% mutate(df_a = ifelse(model == "HFD+L-NAME", coh_df(cohort_a, labels, n_a), npair(n_a) - 2),
                      df_b = ifelse(model == "HFD+L-NAME", coh_df(cohort_b, labels, n_b), npair(n_b) - 2),
                      df = pmin(df_a, df_b))
bench <- bind_cols(pts, map_dfr(seq_len(nrow(pts)), function(i) {
  r <- pts[i, ]; dr <- D[[r$key]]; lv <- r$level
  a <- interval_rho(r$rho, dr$anim[, lv], dr$anim_adj[, lv], r$df) %>% select(-df)
  f <- iv_sez(r$rho, dr$feat[, lv], qnorm(0.975))
  out <- a %>% rename(anim_lo = lo, anim_hi = hi) %>% mutate(feat_lo = f[1], feat_hi = f[2], feat_sd = sd(dr$feat[, lv], na.rm = TRUE))
  dd <- if (lv != "Gene level") interval_diff(r$diff_vs_gene, dr$anim[, lv] - dr$anim[, "Gene level"],
                                              dr$anim_adj[, lv] - dr$anim_adj[, "Gene level"], r$df)
        else tibble(diff_lo = NA_real_, diff_hi = NA_real_, diff_sd = NA_real_, diff_plain_t_lo = NA_real_, diff_plain_t_hi = NA_real_)
  bind_cols(out, dd)
})) %>% mutate(rule_requested = RULE)
# Reference range under NO shared effect, from the calibration's reference run on the matching
# design (central 95% of the observed statistic when each laboratory responds independently).
# GO BP is left out: the simulation scored 200 sets, not the full collection.
if (file.exists(file.path(RES, "interval_calibration_targets.csv"))) {
  nb <- read_csv(file.path(RES, "interval_calibration_targets.csv"), show_col_types = FALSE) %>%
    filter(truth == "no shared effect", quantity == "rho", level != "GO BP subset") %>%
    transmute(pair = gsub("-like", "", design), level, null_lo = q025, null_hi = q975, null_sd = sd_est)
  bench <- bench %>% left_join(nb, by = c("pair", "level")) %>%
    mutate(across(c(null_lo, null_hi, null_sd), ~ifelse(set == "primary", .x, NA_real_)))
}
write_csv(bench, file.path(RES, "primary_benchmark.csv"))

# ---------------------------------------------------------
# 2. Cross-species rungs
# ---------------------------------------------------------
cp <- read_csv(file.path(RES, "crossspecies_points.csv"), show_col_types = FALSE) %>% select(-pct_lo, -pct_hi)
CD <- readRDS(file.path(RES, "crossspecies_draws.rds"))
HUMAN_DF <- c(R1 = 50 - 4, R2 = 24 + 30 - 4, R2b = 12 + 30 - 4, R3 = 24 + 41 - 4, R4h = 21 + 29 - 4, R5h = 24 + 41 - 4)
cx_df <- function(rung, comparison, consensus) {
  m <- if (consensus == "-") Inf else dfc(consensus)
  switch(rung,
    R0 = if (grepl("unflagged", comparison)) 2 + 2 - 2 else min(8 + 8 - 2, 7 + 7 - 2),     # the male stratum limits it
    R0b = 3 + 3 - 2, R1 = HUMAN_DF[["R1"]], R2 = HUMAN_DF[["R2"]], R2b = HUMAN_DF[["R2b"]], R3 = HUMAN_DF[["R3"]],
    R4 = min(m, HUMAN_DF[["R4h"]]), R5 = min(m, HUMAN_DF[["R5h"]]), R6 = m,
    OxPhos = if (consensus == "-") HUMAN_DF[["R3"]] else min(m, HUMAN_DF[["R5h"]]))
}
cx <- bind_cols(cp, map_dfr(seq_len(nrow(cp)), function(i) {
  k <- cp$key[i]; interval_rho(cp$rho[i], CD$plain[[k]], CD$adjusted[[k]], cx_df(cp$rung[i], cp$comparison[i], cp$consensus[i]))
})) %>% mutate(rule_requested = RULE)
write_csv(cx, file.path(RES, "crossspecies_resampled.csv"))

# ---------------------------------------------------------
# 3. Program effects and human-reference dependence (R/26)
# ---------------------------------------------------------
prog <- NULL; refd <- NULL
if (file.exists(file.path(RES, "program_effects_points.csv"))) {
  pp <- read_csv(file.path(RES, "program_effects_points.csv"), show_col_types = FALSE)
  PD <- readRDS(file.path(RES, "program_effects_draws.rds"))
  ds_df <- function(d) case_when(
    d == "HFD+L-NAME | GSE284354" ~ dfc("GSE284354"), d == "HFD+L-NAME | GSE180065" ~ dfc("GSE180065"),
    d == "HFD+L-NAME | GSE194151" ~ dfc("GSE194151 unflagged"), d == "HFD+L-NAME | consensus of 3" ~ dfc("primary: 3 label-resolved cohorts"),
    d == "db/db+Aldo | GSE284354" ~ 15 - 4, d == "sensitivity | GSE194151 as deposited" ~ dfc("GSE194151 as deposited"),
    d == "sensitivity | GSE194151 females only" ~ dfc("GSE194151 females only"), grepl("GSE236584", d) ~ dfc("GSE236584"),
    d == "Human bulk RNA, HFpEF" ~ 24 + 41 - 4, d == "Human bulk RNA, HFrEF" ~ 24 + 30 - 4, TRUE ~ Inf)
  dsn <- dimnames(PD$rank_biserial$plain)[[2]]; pgn <- dimnames(PD$rank_biserial$plain)[[1]]
  prog <- bind_cols(pp, map_dfr(seq_len(nrow(pp)), function(i) {
    d <- pp$dataset[i]; p <- pp$program[i]
    if (!pp$resampled[i] || !is.finite(pp$r_rb[i])) return(tibble(lo = NA_real_, hi = NA_real_, interval_rule = NA_character_,
                                                                  med_lo = NA_real_, med_hi = NA_real_, sd_adj = NA_real_))
    a <- interval_rho(pp$r_rb[i], PD$rank_biserial$plain[p, d, ], PD$rank_biserial$adjusted[p, d, ], ds_df(d))
    m <- interval_diff(pp$median_effect[i], PD$median_effect$plain[p, d, ], PD$median_effect$adjusted[p, d, ], ds_df(d))
    tibble(lo = a$lo, hi = a$hi, interval_rule = a$interval_rule, med_lo = m$diff_lo, med_hi = m$diff_hi, sd_adj = a$sd_adj) }))
  write_csv(prog, file.path(RES, "program_effects.csv"))

  rp <- read_csv(file.path(RES, "reference_dependence_points.csv"), show_col_types = FALSE)
  RD <- readRDS(file.path(RES, "reference_dependence_draws.rds"))
  refd <- bind_cols(rp, map_dfr(seq_len(nrow(rp)), function(i) {
    m <- rp$mouse[i]; r <- rp$reference[i]; l <- rp$level[i]
    interval_rho(rp$rho[i], RD$plain[m, r, l, ], RD$adjusted[m, r, l, ], min(ds_df(m), ds_df(r))) })) %>%
    mutate(rule_requested = RULE)
  write_csv(refd, file.path(RES, "reference_dependence.csv"))

  # correlation of each dataset with the human HFpEF-minus-DCM contrast (R/26)
  if (file.exists(file.path(RES, "hfpef_vs_dcm_points.csv"))) {
    dp <- read_csv(file.path(RES, "hfpef_vs_dcm_points.csv"), show_col_types = FALSE); DD <- readRDS(file.path(RES, "hfpef_vs_dcm_draws.rds"))
    dcm <- bind_cols(dp, map_dfr(seq_len(nrow(dp)), function(i) interval_rho(dp$rho[i], DD$plain[dp$dataset[i], dp$nuclei[i], dp$statistic[i], ],
      DD$adjusted[dp$dataset[i], dp$nuclei[i], dp$statistic[i], ], ds_df(dp$dataset[i])))) %>% mutate(rule_requested = RULE)
    write_csv(dcm, file.path(RES, "hfpef_vs_dcm.csv"))
  }
}

# ---------------------------------------------------------
# 4. Report
# ---------------------------------------------------------
options(width = 230)
f <- function(x) sprintf("%+.3f", x); ci <- function(a, b) sprintf("[%+.3f, %+.3f]", a, b)
ex <- function(lo, hi) is.finite(lo) & is.finite(hi) & (lo > 0 | hi < 0)
cat(sprintf("\nInterval rule requested: %s\n", RULE))
show_bench <- function(d) print(as.data.frame(d %>% transmute(pair, labels = sub("as deposited", "", labels), level, df, rho = f(rho),
  reported = ci(anim_lo, anim_hi), excl0 = ifelse(ex(anim_lo, anim_hi), "yes", ""), rule = ifelse(grepl("hull", interval_rule), "hull", ""),
  percentile = ci(pct_lo, pct_hi), sez_plain = ci(sez_plain_lo, sez_plain_hi), sez_adj = ci(sez_adj_lo, sez_adj_hi),
  sez_adj_t = ci(sez_adj_t_lo, sez_adj_t_hi), feature = ci(feat_lo, feat_hi))), row.names = FALSE)
cat("\n================ PRIMARY ================\n"); show_bench(bench %>% filter(set == "primary"))
cat("\n--------- pathway minus gene, same animal draws ---------\n")
print(as.data.frame(bench %>% filter(set == "primary", level != "Gene level") %>%
  transmute(pair, level, diff = f(diff_vs_gene), reported = ci(diff_lo, diff_hi), excl0 = ifelse(ex(diff_lo, diff_hi), "yes", ""))), row.names = FALSE)
cat("\n================ GSE194151 SAMPLE-SET SENSITIVITY ================\n"); show_bench(bench %>% filter(grepl("sample-set", set)))
cat("\n================ GSE236584 SENSITIVITY ================\n"); show_bench(bench %>% filter(set == "GSE236584 sensitivity"))
cat("\n================ OTHER MODELS ================\n"); show_bench(bench %>% filter(set == "other models") %>% mutate(pair = paste(model, pair)))
cat("\n================ CROSS-SPECIES ================\n")
print(as.data.frame(cx %>% transmute(rung, comparison = substr(comparison, 1, 60), consensus = substr(consensus, 1, 36), df = round(df, 1),
  rho = f(rho), reported = ci(lo, hi), excl0 = ifelse(ex(lo, hi), "yes", ""), percentile = ci(pct_lo, pct_hi), sez_adj = ci(sez_adj_lo, sez_adj_hi))), row.names = FALSE)
if (exists("dcm")) { cat("\n================ HFpEF vs DCM AXIS ================\n")
  print(as.data.frame(dcm %>% filter(kind != "mouse sensitivity") %>% transmute(dataset, nuclei, n_genes, statistic, v = sprintf("%+.3f %s", rho, ci(lo, hi))) %>%
    pivot_wider(names_from = statistic, values_from = v)), row.names = FALSE) }
if (!is.null(refd)) { cat("\n================ MOUSE vs HUMAN REFERENCE ================\n")
  print(as.data.frame(refd %>% filter(mouse_kind != "mouse sensitivity") %>% transmute(mouse, reference, level, n = n_features, rho = f(rho),
    reported = ci(lo, hi), excl0 = ifelse(ex(lo, hi), "yes", ""))), row.names = FALSE) }

cat("\n================ do conclusions depend on the construction? (reported rule vs SE (z), plain, t) ================\n")
stab <- function(d, lab, key) { a <- ex(d$sez_adj_t_lo, d$sez_adj_t_hi); b <- ex(d$sez_plain_t_lo, d$sez_plain_t_hi)
  list(row = tibble(what = lab, statistics = nrow(d), exclude_zero_reported = sum(a), exclude_zero_plain_t = sum(b), same_under_both = sum(a == b)),
       diff = tibble(what = lab, statistic = key[a != b], reported = ci(d$sez_adj_t_lo, d$sez_adj_t_hi)[a != b],
                     plain_t = ci(d$sez_plain_t_lo, d$sez_plain_t_hi)[a != b])) }
S <- list(stab(bench %>% filter(set == "primary"), "primary benchmark", with(bench %>% filter(set == "primary"), paste(pair, level))),
          stab(bench %>% filter(set == "other models"), "other models", with(bench %>% filter(set == "other models"), paste(model, level))),
          stab(bench %>% filter(grepl("sensitivity", set)), "benchmark sensitivity sets", with(bench %>% filter(grepl("sensitivity", set)), paste(pair, labels, level))),
          stab(cx, "cross-species rungs", paste(cx$rung, substr(cx$comparison, 1, 40), substr(cx$consensus, 1, 30))))
if (!is.null(refd)) S[[length(S) + 1]] <- stab(refd, "mouse vs human reference", paste(refd$mouse, "|", refd$reference, "|", refd$level))
if (exists("dcm")) S[[length(S) + 1]] <- stab(dcm, "HFpEF vs DCM axis", paste(dcm$dataset, "|", dcm$nuclei, "|", dcm$statistic))
print(as.data.frame(bind_rows(lapply(S, `[[`, "row"))), row.names = FALSE)
dd <- bind_rows(lapply(S, `[[`, "diff"))
cat(sprintf("\nstatements that differ between the two constructions: %d\n", nrow(dd))); if (nrow(dd)) print(as.data.frame(dd), row.names = FALSE)
write_csv(bind_rows(lapply(S, `[[`, "row")), file.path(RES, "interval_stability_summary.csv")); write_csv(dd, file.path(RES, "interval_stability_differences.csv"))
if ("null_lo" %in% names(bench)) { cat("\n================ primary estimates against the no-shared-effect range (simulation, matching design) ================\n")
  print(as.data.frame(bench %>% filter(set == "primary", is.finite(null_lo)) %>% mutate(outside = ifelse(rho > null_hi | rho < null_lo, "yes", "no")) %>%
    transmute(pair, level, rho = f(rho), no_shared_effect_95 = ci(null_lo, null_hi), outside)), row.names = FALSE) }
message("\nWrote results/primary_benchmark.csv, crossspecies_resampled.csv, program_effects.csv, reference_dependence.csv")
