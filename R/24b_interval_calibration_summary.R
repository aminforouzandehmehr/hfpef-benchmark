# =========================================================
# 24b. SUMMARY OF THE INTERVAL CALIBRATION
#
# Reads the replicate-level pieces saved by R/24 and scores every interval
# construction against theta_n (the expected observed statistic at the real
# sample sizes, from the separate reference run).
#
# Constructions (each on plain and on small-sample-adjusted draws):
#   percentile       draw quantiles
#   basic            2 x estimate - draw quantiles, truncated to the range
#   SE (raw)         estimate +/- m x SD(draws), truncated to the range
#   SE (z)           tanh(atanh(estimate) +/- m x SD(atanh(draws)));
#                    undefined when the estimate or any draw is at +/-1
#   SE (z) | hull    SE (z) where defined, otherwise the percentile limits
#                    extended to contain the estimate
# with multiplier m = 1.96 ("normal") or the t quantile whose degrees of freedom
# are the smaller cohort's animals minus its group x sex strata ("t").
#
# Reported per truth x design x level: coverage with Monte Carlo SE, the miss
# rate on each side, mean width, the fraction of intervals excluding zero, and
# coverage among replicates whose estimate sits at +/-1.
#
# Run from repo root:  Rscript R/24b_interval_calibration_summary.R [pilot]
# =========================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr) })
RES <- file.path(getwd(), "results")
tag <- if ("pilot" %in% commandArgs(trailingOnly = TRUE)) "_pilot" else ""
tg <- read_csv(file.path(RES, paste0("interval_calibration_targets", tag, ".csv")), show_col_types = FALSE)
rp <- read_csv(file.path(RES, paste0("interval_calibration_replicates", tag, ".csv")), show_col_types = FALSE)

# degrees of freedom: animals minus group x sex strata, smaller cohort of the pair
DF1 <- c(GSE284354 = 8 - 4, GSE180065 = 15 - 2, GSE194151 = 18 - 4, `5 v 5` = 10 - 2, `6 v 6` = 12 - 2)
pair_df <- function(design) vapply(strsplit(gsub("-like", "", design), " vs "), function(p) min(DF1[p]), numeric(1))

d <- rp %>% left_join(tg %>% select(truth, design, quantity, level, theta_n), by = c("truth", "design", "quantity", "level")) %>%
  mutate(lim = ifelse(quantity == "rho", 1, 2), tm = qt(0.975, pair_df(design)), at_boundary = quantity == "rho" & abs(est) >= 1 - 1e-12)
clip <- function(x, lim) pmin(lim, pmax(-lim, x))
mk <- function(d, name, lo, hi) d %>% transmute(truth, design, quantity, level, resample, rep, est, theta_n, at_boundary,
                                                construction = name, lo = lo, hi = hi)
zint <- function(est, sdz, m, side) suppressWarnings(tanh(atanh(est) + side * m * sdz))
hull <- function(d, m) {
  zl <- zint(d$est, d$sd_z, m, -1); zh <- zint(d$est, d$sd_z, m, 1); bad <- !is.finite(zl) | !is.finite(zh)
  list(lo = ifelse(bad, pmin(d$q_lo, d$est), zl), hi = ifelse(bad, pmax(d$q_hi, d$est), zh))
}
h_n <- hull(d, 1.96); h_t <- hull(d, d$tm)
iv <- bind_rows(
  mk(d, "percentile", d$q_lo, d$q_hi),
  mk(d, "basic", clip(2 * d$est - d$q_hi, d$lim), clip(2 * d$est - d$q_lo, d$lim)),
  mk(d, "SE (raw), normal", clip(d$est - 1.96 * d$sd_raw, d$lim), clip(d$est + 1.96 * d$sd_raw, d$lim)),
  mk(d, "SE (raw), t", clip(d$est - d$tm * d$sd_raw, d$lim), clip(d$est + d$tm * d$sd_raw, d$lim)),
  mk(d %>% filter(quantity == "rho"), "SE (z), normal", zint(d$est, d$sd_z, 1.96, -1)[d$quantity == "rho"],
     zint(d$est, d$sd_z, 1.96, 1)[d$quantity == "rho"]),
  mk(d %>% filter(quantity == "rho"), "SE (z) | hull, normal", h_n$lo[d$quantity == "rho"], h_n$hi[d$quantity == "rho"]),
  mk(d %>% filter(quantity == "rho"), "SE (z) | hull, t", h_t$lo[d$quantity == "rho"], h_t$hi[d$quantity == "rho"]))

cov <- iv %>% group_by(truth, design, quantity, level, resample, construction) %>%
  summarise(n = n(), undefined = mean(!is.finite(lo) | !is.finite(hi)),
            coverage = mean(lo <= theta_n & theta_n <= hi, na.rm = TRUE),
            miss_interval_above = mean(lo > theta_n, na.rm = TRUE), miss_interval_below = mean(hi < theta_n, na.rm = TRUE),
            width = mean(hi - lo, na.rm = TRUE), excludes_zero = mean(lo > 0 | hi < 0, na.rm = TRUE),
            n_boundary = sum(at_boundary),
            coverage_at_boundary = if (any(at_boundary)) mean((lo <= theta_n & theta_n <= hi)[at_boundary], na.rm = TRUE) else NA_real_,
            theta_n = first(theta_n), .groups = "drop") %>%
  mutate(mcse = sqrt(coverage * (1 - coverage) / n))
write_csv(cov, file.path(RES, paste0("interval_calibration_coverage", tag, ".csv")))

rng <- cov %>% group_by(quantity, construction, resample) %>%
  summarise(cells = n(), min = min(coverage, na.rm = TRUE), q25 = quantile(coverage, .25, na.rm = TRUE),
            median = median(coverage, na.rm = TRUE), max = max(coverage, na.rm = TRUE),
            cells_below_90 = sum(coverage < 0.90, na.rm = TRUE),
            cells_92.5_to_97.5 = sum(coverage >= 0.925 & coverage <= 0.975, na.rm = TRUE),
            any_undefined = max(undefined), mean_width = mean(width), .groups = "drop") %>% arrange(quantity, desc(min))
write_csv(rng, file.path(RES, paste0("interval_calibration_ranking", tag, ".csv")))

options(width = 230)
r3 <- function(x) mutate(x, across(where(is.numeric), ~round(.x, 3)))
cat("\n=========== targets: expected observed statistic, its spread, and the null band ===========\n")
print(as.data.frame(tg %>% filter(quantity == "rho") %>% transmute(truth, design, level, true_gene_rho = true_effect_rho_gene,
  theta_n, sd_est, q025, q975, at_boundary = frac_est_at_boundary) %>% r3()), row.names = FALSE)
cat("\n=========== coverage of theta_n by construction, over all truth x design x level cells ===========\n")
print(as.data.frame(r3(rng)), row.names = FALSE)
cat("\n=========== by level (rho): min / median coverage ===========\n")
print(as.data.frame(cov %>% filter(quantity == "rho") %>% group_by(level, construction, resample) %>%
  summarise(min = min(coverage, na.rm = TRUE), median = median(coverage, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = level, values_from = c(min, median), names_glue = "{level} {.value}") %>% r3()), row.names = FALSE)
cat("\n=========== no shared effect: fraction of nominal 95% intervals that exclude zero ===========\n")
print(as.data.frame(cov %>% filter(truth == "no shared effect", quantity == "rho") %>%
  group_by(construction, resample, level) %>% summarise(excl0 = mean(excludes_zero), .groups = "drop") %>%
  pivot_wider(names_from = level, values_from = excl0) %>% r3()), row.names = FALSE)
cat("\n=========== eight-set statistic at +/-1: coverage among boundary replicates ===========\n")
print(as.data.frame(cov %>% filter(n_boundary > 0) %>%
  transmute(truth, design, level, resample, construction, n_boundary, coverage_at_boundary, coverage, undefined) %>% r3()), row.names = FALSE)
message("\nWrote results/interval_calibration_coverage", tag, ".csv and interval_calibration_ranking", tag, ".csv")
