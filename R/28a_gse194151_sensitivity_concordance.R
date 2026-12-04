# =========================================================
# 28a. GSE194151: SAMPLE SELECTION AND SEX WEIGHTING, CROSS-LABORATORY CONCORDANCE
#
# Added in the revision (Physiological Genomics, reviewer 2, comment 3): all 12 libraries
# excluded from the primary analysis are male, and the primary estimate gives the two
# remaining males 50% of the weight of GSE194151. This script asks whether the
# concordance of GSE194151 with the other two primary cohorts depends on (i) which
# animals are used and (ii) how the two sexes are weighted.
#
# DESIGN, FIXED BEFORE ANY RESULT WAS LOOKED AT
#   sample sets   unflagged (18; 7 F + 2 M per arm; PRIMARY)      -> R/18
#                 all 30 as deposited (8 M + 7 F per arm)          -> R/18
#                 females only (14; 7 v 7)                         -> R/18
#                 males only as deposited (16; 8 v 8)              -> THIS SCRIPT (new)
#   weightings    equal weight to each sex (PRIMARY estimator)     -> R/18
#                 animal-weighted: every animal of an arm has the same weight, so a sex counts in
#                 proportion to its animals (identical to the pooled difference of means, and to the
#                 treatment coefficient of a model with a sex term, because the sex mix is the same in
#                 both arms) -> THIS SCRIPT for unflagged and all 30
#   partners      GSE284354 and GSE180065 (unchanged)
#   statistics    gene level and the three pathway collections, as in R/18; the same animal
#                 resampling, interval construction (R/_intervals.R) and degrees of freedom
# Variants that already exist in R/18 (primary, all 30 equal, females only) are not recomputed;
# they are read from results/primary_benchmark.csv.
#
# Run from the repository root, after R/25 and R/18:  Rscript R/28a_gse194151_sensitivity_concordance.R
# Output: results/gse194151_variants_concordance.csv, results/gse194151_sensitivity_parts/
# =========================================================
# How this script reuses R/18. R/18 holds the functions that estimate the effects and resample
# the animals, but the same file also runs the whole primary analysis. So this script reads R/18
# as text, keeps the part above the line "# 4. Jobs" (the functions and the data), adds one rule
# to the function sex_effect(), and runs that edited text. The rule: when a sample set has
# weighting = "animal", every animal of an arm counts the same, so a sex counts in proportion to
# its number of animals (R/18 gives each sex the same weight). The rest of R/18 is used unchanged.
s18 <- readLines("R/18_primary_benchmark.R")
head18 <- s18[1:(grep("^# 4\\. Jobs", s18)[1] - 2)]
# the first line of sex_effect() in R/18, which the new rule is placed after
old <- "sex_effect <- function(M, x, ic = seq_along(x$ct), id = seq_along(x$ds)) {"
i <- grep(old, head18, fixed = TRUE); stopifnot(length(i) == 1)
head18[i] <- paste0(old, "\n  if (identical(x$weighting, \"animal\"))",
                    "\n    return(setNames(rowMeans(M[, x$ds[id], drop = FALSE]) - rowMeans(M[, x$ct[ic], drop = FALSE]), rownames(M)))")
eval(parse(text = paste(head18, collapse = "\n")), envir = globalenv())
source("R/_intervals.R")
PARTS <- file.path(RES, "gse194151_sensitivity_parts"); dir.create(PARTS, showWarnings = FALSE)

male_set <- function() {
  x <- GSE194151_set("as deposited"); kc <- x$sex_ct == "M"; kd <- x$sex_ds == "M"
  x$ct <- x$ct[kc]; x$ds <- x$ds[kd]; x$sex_ct <- x$sex_ct[kc]; x$sex_ds <- x$sex_ds[kd]
  x$L <- x$L[, c(x$ct, x$ds), drop = FALSE]; x
}
VAR <- list(`GSE194151 unflagged, animal-weighted` = { x <- GSE194151_set("unflagged"); x$weighting <- "animal"; x },
            `GSE194151 as deposited, animal-weighted` = { x <- GSE194151_set("as deposited"); x$weighting <- "animal"; x },
            `GSE194151 males only (as deposited)` = male_set())
for (n in names(VAR)) message(sprintf("%-42s %d v %d  (%s)", n, length(VAR[[n]]$ct), length(VAR[[n]]$ds),
                                       paste(names(table(c(VAR[[n]]$sex_ct, VAR[[n]]$sex_ds))), table(c(VAR[[n]]$sex_ct, VAR[[n]]$sex_ds)), collapse = " ")))
JOBS <- list()
for (vn in names(VAR)) for (a in c("GSE284354", "GSE180065"))
  JOBS[[length(JOBS) + 1]] <- list(set = "GSE194151 sex weighting and sample selection", model = "HFD+L-NAME", a = a, b = "GSE194151",
                                   A = H[[a]], B = VAR[[vn]], labels = vn, pair_id = paste(a, "GSE194151", sep = "_"))
part_file <- function(jb) file.path(PARTS, paste0(gsub("[^A-Za-z0-9]+", "_", paste(jb$set, jb$pair_id, jb$labels)), ".rds"))
todo <- Filter(function(jb) !file.exists(part_file(jb)), JOBS)
message(length(JOBS) - length(todo), " jobs already checkpointed; running ", length(todo), " on ", CORES, " cores")
invisible(mclapply(todo, function(jb) {
  # One seed per pairing, taken from the file name. The constant 12910 is the sum of the characters of the
  # folder path in the submitted run; keeping it gives the same draws wherever the code is run from.
  set.seed(sum(utf8ToInt(basename(part_file(jb)))) + 12910)
  r <- tryCatch(run_pair(jb), error = function(e) e)
  if (!inherits(r, "error")) saveRDS(r, part_file(jb)) else message("FAILED ", jb$labels, ": ", conditionMessage(r))
  r }, mc.cores = CORES, mc.preschedule = FALSE))
OUT <- lapply(JOBS, function(jb) { f <- part_file(jb); stopifnot(file.exists(f)); readRDS(f) })

# ---- intervals: the construction of R/_intervals.R, degrees of freedom of the smaller cohort ----
DFT <- read_csv(file.path(RES, "degrees_of_freedom.csv"), show_col_types = FALSE)
dfc <- function(n) { v <- DFT$df[match(n, DFT$name)]; stopifnot(!is.na(v)); v }
df_var <- c(`GSE194151 unflagged, animal-weighted` = dfc("GSE194151 unflagged"),
            `GSE194151 as deposited, animal-weighted` = dfc("GSE194151 as deposited"),
            `GSE194151 males only (as deposited)` = 8 + 8 - 2)
df_partner <- c(GSE284354 = dfc("GSE284354"), GSE180065 = dfc("GSE180065"))
new <- bind_rows(lapply(OUT, function(o) {
  t <- o$tab; df <- min(df_var[[t$labels[1]]], df_partner[[t$cohort_a[1]]])
  bind_cols(t, bind_rows(lapply(seq_len(nrow(t)), function(i) {
    lv <- t$level[i]; a <- interval_rho(t$rho[i], o$anim[, lv], o$anim_adj[, lv], df) %>% select(lo, hi, interval_rule, df)
    d <- if (lv != "Gene level") interval_diff(t$diff_vs_gene[i], o$anim[, lv] - o$anim[, "Gene level"], o$anim_adj[, lv] - o$anim_adj[, "Gene level"], df)
         else tibble(diff_lo = NA_real_, diff_hi = NA_real_)
    bind_cols(a, d %>% select(diff_lo, diff_hi)) }))) }))
old_rows <- read_csv(file.path(RES, "primary_benchmark.csv"), show_col_types = FALSE) %>%
  filter((set == "primary" & grepl("GSE194151", pair)) | (set == "GSE194151 sample-set sensitivity")) %>%
  transmute(set, model, pair, cohort_a, cohort_b, labels = ifelse(set == "primary", "GSE194151 unflagged (primary)", labels), n_a, n_b, level, n_features, rho, rho_pooled,
            diff_vs_gene, lo = anim_lo, hi = anim_hi, interval_rule, df, diff_lo, diff_hi)
res <- bind_rows(old_rows %>% mutate(source = "R/18"), new %>% transmute(set, model, pair, cohort_a, cohort_b, labels, n_a, n_b, level, n_features, rho, rho_pooled,
            diff_vs_gene, lo, hi, interval_rule, df, diff_lo, diff_hi, source = "R/28a"))
write_csv(res, file.path(RES, "gse194151_variants_concordance.csv"))
options(width = 220)
cat("\n=============== cross-laboratory concordance of GSE194151 variants with the other primary cohorts ===============\n")
show <- res %>% filter(level %in% c("Gene level", "Hallmark 50", "GO BP", "Curated 8")) %>%
  mutate(partner = cohort_a, v = sprintf("%+.3f [%+.3f, %+.3f]", rho, lo, hi)) %>%
  select(labels, partner, level, v) %>% pivot_wider(names_from = c(partner, level), values_from = v, names_sep = " | ")
print(as.data.frame(show), row.names = FALSE)
message("\nWrote results/gse194151_variants_concordance.csv")
