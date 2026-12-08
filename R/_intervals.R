# =========================================================
# Interval constructions shared by R/18b (sourced, not run).
#
# Every statistic here is computed from ESTIMATED effects, so resampling animals
# attenuates it and the draws sit below the estimate; percentile limits are
# therefore not used as the reported interval. R/24 measures the coverage of
# each construction on the real designs and R/24b ranks them; RULE below is set
# from that ranking and can be overridden with the INTERVAL_RULE environment
# variable to see how any conclusion depends on it.
#
# CALIBRATION RESULT (R/24b, 800 simulated experiments in each of 10 truth x
# design scenarios, four levels each; nominal 95%; Monte Carlo SE about 0.8%):
#   SE (z), adjusted, t   coverage 92.2-100% in all 40 cells, median 97.9%
#                         (conservative where a cohort has two animals per
#                         stratum); under no shared effect 1-9% of intervals
#                         exclude zero; at +/-1 the hull covered 97-99%
#   SE (z), plain, t      89.9-100%, median 96.0%                 <- reported beside it
#   SE (z), normal        80-87% at worst (adjusted 87%, plain 80%): too narrow
#   percentile            at gene level 3-50% when agreement is high, and 0% when
#                         the true effects are identical and strong
#   basic                 0.6-83%
# Differences (pathway minus gene), SE (raw): adjusted, t 92.1-100%; plain, t
# 89.2-100%; normal multipliers 80-88% at worst.
# The reported rule is therefore "SE (z), adjusted, t"; "SE (z), plain, t" is the
# second defensible construction, and R/18b lists every statement that differs
# between the two.
#
#   plain / adj   draws from the original matrices, or from matrices whose
#                 within-stratum deviations were inflated by sqrt(n / (n - 1))
#   normal / t    multiplier 1.96, or the t quantile with df = animals minus
#                 group x sex strata of the smaller cohort
#   SE (z)        tanh(atanh(estimate) +/- m x SD(atanh(draws)))
#   hull          where the estimate or any draw is at +/-1 the Fisher
#                 transform is undefined; the interval is then the percentile
#                 limits extended to contain the estimate, and is labelled so
#   SE (raw)      estimate +/- m x SD(draws), used for differences
# =========================================================

RULE <- Sys.getenv("INTERVAL_RULE", "SE (z), adjusted, t")
.mult <- function(kind, df) if (kind == "t" && is.finite(df)) qt(0.975, df) else qnorm(0.975)

iv_sez <- function(est, d, m) {                       # c(lo, hi, used_hull)
  d <- d[is.finite(d)]
  if (!is.finite(est) || length(d) < 10) return(c(NA_real_, NA_real_, NA_real_))
  z <- suppressWarnings(atanh(d))
  if (abs(est) >= 1 - 1e-12 || any(!is.finite(z))) {
    q <- unname(quantile(d, c(.025, .975))); return(c(min(q[1], est), max(q[2], est), 1))
  }
  c(tanh(atanh(est) + c(-1, 1) * m * sd(z)), 0)
}
iv_raw <- function(est, d, m, lim) {
  d <- d[is.finite(d)]
  if (!is.finite(est) || length(d) < 10) return(c(NA_real_, NA_real_))
  pmin(lim, pmax(-lim, est + c(-1, 1) * m * sd(d)))
}

# correlation-type statistic in [-1, 1]
interval_rho <- function(est, plain, adj = plain, df = Inf, rule = RULE) {
  q <- if (sum(is.finite(plain)) >= 10) unname(quantile(plain, c(.025, .975), na.rm = TRUE)) else c(NA_real_, NA_real_)
  a <- list(`percentile` = c(q, 0),
            `SE (z), plain, normal`    = iv_sez(est, plain, .mult("normal", df)),
            `SE (z), plain, t`         = iv_sez(est, plain, .mult("t", df)),
            `SE (z), adjusted, normal` = iv_sez(est, adj, .mult("normal", df)),
            `SE (z), adjusted, t`      = iv_sez(est, adj, .mult("t", df)))
  stopifnot(rule %in% names(a)); ch <- a[[rule]]
  tibble::tibble(lo = ch[1], hi = ch[2],
    interval_rule = ifelse(is.na(ch[3]), NA_character_, ifelse(ch[3] == 1, "percentile hull (statistic at +/-1)", rule)),
    df = df, pct_lo = q[1], pct_hi = q[2],
    sez_plain_lo = a[[2]][1], sez_plain_hi = a[[2]][2], sez_adj_lo = a[[4]][1], sez_adj_hi = a[[4]][2],
    sez_adj_t_lo = a[[5]][1], sez_adj_t_hi = a[[5]][2], sez_plain_t_lo = a[[3]][1], sez_plain_t_hi = a[[3]][2],
    draw_bias = mean(plain, na.rm = TRUE) - est, draw_frac_below = mean(plain < est, na.rm = TRUE),
    sd_plain = sd(plain, na.rm = TRUE), sd_adj = sd(adj, na.rm = TRUE))
}
# difference of two correlation-type statistics, in [-2, 2]
interval_diff <- function(est, plain, adj = plain, df = Inf, rule = RULE) {
  kind <- if (grepl(", t$", rule)) "t" else "normal"; d <- if (grepl("adjusted", rule)) adj else plain
  r <- iv_raw(est, d, .mult(kind, df), 2); r2 <- iv_raw(est, plain, .mult("t", df), 2)
  tibble::tibble(diff_lo = r[1], diff_hi = r[2], diff_sd = sd(d, na.rm = TRUE), diff_plain_t_lo = r2[1], diff_plain_t_hi = r2[2])
}
