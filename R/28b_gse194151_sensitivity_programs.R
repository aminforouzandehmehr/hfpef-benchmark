# =========================================================
# 28b. GSE194151: does the choice of animals or of sex weights change the program-level results?
#
# QUESTION (reviewer 2, comment 3, Physiological Genomics)
#   Twelve GSE194151 libraries were excluded and all are male, so the two males that remain
#   (2 per diet group) get 50% of the weight in the primary estimate. Do the nine stable
#   Hallmark programs, the oxidative phosphorylation result and the comparison with human
#   RNA change when we use other animals or other sex weights?
#
# DESIGN (written down before any result was looked at)
#   Six versions of GSE194151; the other two cohorts (GSE284354, GSE180065) never change.
#     1 unflagged animals, equal weight to each sex          <- PRIMARY analysis
#     2 unflagged animals, weight in proportion to animals   (males 2 of 9 = 22%, not 50%)
#     3 all 30 animals, equal weight to each sex             (includes the 12 liver-run libraries)
#     4 all 30 animals, weight in proportion to animals
#     5 females only (14 animals)
#     6 males only (16 animals; includes the 12 liver-run libraries)
#   Versions 1, 2 and 5 contain heart libraries only, so they are the fair alternatives.
#   Versions 3, 4 and 6 show what happens if the liver-run libraries are kept.
#   Four gene backgrounds, as in the submitted manuscript:
#     own genes of each dataset / genes measured in all three cohorts /
#     genes shared with human bulk RNA and pooled nuclei / genes shared with human bulk RNA and cardiomyocyte nuclei
#   STABLE program = the effect has the same sign in all three cohorts under all four backgrounds.
#   ROBUST program = stable in version 1 and also in versions 2 and 5.
#
# HOW THE UNCERTAINTY IS OBTAINED
#   The animal resampling of R/26 is repeated with the same random seeds, so the partner cohorts and
#   the human references are identical to the submitted results. Versions 2, 4 and 6 are made from the
#   SAME resampled animals as versions 1, 3 and 3 by changing the weights only, so differences
#   between versions are measured on identical draws. Intervals use R/_intervals.R.
#
# RUN (from the repository root, after R/26, R/26b and R/19b):
#   Rscript R/28b_gse194151_sensitivity_programs.R
#   (for a quick test: B=200 CORES=2 Rscript R/28b_gse194151_sensitivity_programs.R)
# WRITES  results/gse194151_variants_*.csv
# =========================================================


# ---------------------------------------------------------
# 0. Load the code and data of the submitted program analysis (R/26) and the interval rules
#    R/26 contains the data loading, the program statistic (rank-biserial correlation) and the
#    resampling helpers. We run it up to the point where it starts its own resampling loop.
# ---------------------------------------------------------
PROJ <- getwd()
code26 <- readLines(file.path(PROJ, "R/26_program_map.R"))
stop_line <- grep("^BLOCK <- 100", code26)[1]
eval(parse(text = paste(code26[1:(stop_line - 1)], collapse = "\n")), envir = globalenv())
source(file.path(PROJ, "R/_intervals.R"))
BLOCK <- 100                                   # draws per block (as in R/26)


# ---------------------------------------------------------
# 1. Names and gene sets that stay fixed
# ---------------------------------------------------------
BULK     <- "Human bulk RNA, HFpEF"
NUCLEI   <- c(nuc_all = "Human nuclear RNA, all nuclei", nuc_cm = "Human nuclear RNA, cardiomyocyte")
REFS     <- c(bulk = BULK, NUCLEI)                         # the three human RNA references
COHORT_A <- PRIMARY[1]                                      # GSE284354
COHORT_B <- PRIMARY[2]                                      # GSE180065
COHORT_C <- PRIMARY[3]                                      # GSE194151, primary version
ALL30    <- "sensitivity | GSE194151 as deposited"          # all 30 animals
FEMALES  <- "sensitivity | GSE194151 females only"
stopifnot(COHORT_C == "HFD+L-NAME | GSE194151", ALL30 %in% names(MOUSE), FEMALES %in% names(MOUSE))

BACKGROUNDS <- c("own", "three mouse cohorts", "mouse and human, all nuclei", "mouse and human, cardiomyocyte")

# Genes shared by the mouse cohorts, human bulk RNA and one nuclear reference (as in R/26b)
cohorts_for_background <- c(PRIMARY, "db/db+Aldo | GSE284354")
shared_genes <- lapply(setNames(NUCLEI, NUCLEI),                  # list named by the reference name
                       function(ref) Reduce(intersect, UNIV[c(cohorts_for_background, BULK, ref)]))
# Hallmark member genes that exist in both the mouse and the human version of a set
shared_members <- lapply(setNames(PROG, PROG), function(p) intersect(H_MM[[p]], H_HS[[p]]))


# ---------------------------------------------------------
# 2. The six versions of GSE194151
# ---------------------------------------------------------
# Males only: keep the male columns of the "all 30" set, then apply the same gene filter as R/26
all30_raw <- GSE194151_set("as deposited")
keep_ct <- all30_raw$sex_ct == "M"
keep_ds <- all30_raw$sex_ds == "M"
all30_raw$ct     <- all30_raw$ct[keep_ct]
all30_raw$ds     <- all30_raw$ds[keep_ds]
all30_raw$sex_ct <- all30_raw$sex_ct[keep_ct]
all30_raw$sex_ds <- all30_raw$sex_ds[keep_ds]
all30_raw$L      <- all30_raw$L[, c(all30_raw$ct, all30_raw$ds), drop = FALSE]
males_only <- prep(all30_raw)

# Data of the three sample sets that the versions are built from
SAMPLE_SETS <- list(unflagged = MOUSE[[COHORT_C]], all30 = MOUSE[[ALL30]], females = MOUSE[[FEMALES]], males = males_only)

VERSIONS <- tibble(
  variant = c("unflagged, equal weights (primary)", "unflagged, animal-weighted",
              "all 30, equal weights", "all 30, animal-weighted",
              "females only", "males only (as deposited)"),
  sample_set = c("unflagged", "unflagged", "all30", "all30", "females", "males"),
  weights    = c("equal", "animal", "equal", "animal", "equal", "equal"),
  heart_only = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE))
N_VERSIONS <- nrow(VERSIONS)

# Factor that turns "equal weight per sex" into "equal weight per animal".
# Example: 7 females + 2 males per arm, 2 sexes -> females 7*2/9 = 1.56, males 2*2/9 = 0.44,
# so the sexes carry 7/9 and 2/9 of the arm instead of 1/2 each.
animal_factor <- function(x) {
  samples <- c(x$ct, x$ds)
  sex     <- c(x$sex_ct, x$sex_ds)
  arm     <- rep(c("control", "disease"), c(length(x$ct), length(x$ds)))
  sexes   <- intersect(unique(x$sex_ct), unique(x$sex_ds))
  factor  <- setNames(rep(1, length(samples)), samples)
  for (a in c("control", "disease")) {
    animals_in_arm <- sum(arm == a & sex %in% sexes)
    for (s in sexes) {
      rows <- which(arm == a & sex == s)
      factor[rows] <- length(rows) * length(sexes) / animals_in_arm
    }
  }
  factor
}
ANIMAL_FACTOR <- list(unflagged = animal_factor(MOUSE[[COHORT_C]]), all30 = animal_factor(MOUSE[[ALL30]]))
N_SEXES_ALL30 <- length(intersect(unique(MOUSE[[ALL30]]$sex_ct), unique(MOUSE[[ALL30]]$sex_ds)))   # 2

# Resampling weights of each version, derived from the weights R/26 draws for the base set
make_version_weights <- function(draw_weights) {
  lapply(seq_len(N_VERSIONS), function(i) {
    set <- VERSIONS$sample_set[i]
    if (set == "males") {
      # same resampled males as in the all-30 draw; one sex only, so weights are multiplied by the number of sexes
      male_rows <- colnames(males_only$La)
      return(draw_weights[[ALL30]][male_rows, , drop = FALSE] * N_SEXES_ALL30)
    }
    base_name <- c(unflagged = COHORT_C, all30 = ALL30, females = FEMALES)[[set]]
    w <- draw_weights[[base_name]]
    if (VERSIONS$weights[i] == "animal") w <- w * ANIMAL_FACTOR[[set]][rownames(w)]
    w
  })
}


# ---------------------------------------------------------
# 3. Genes and Hallmark members used for each version and background (fixed, computed once)
# ---------------------------------------------------------
genes_of_version <- lapply(seq_len(N_VERSIONS), function(i) rownames(SAMPLE_SETS[[VERSIONS$sample_set[i]]]$L))

# For one gene list, the genes and the member positions of every program under the four backgrounds
backgrounds_for <- function(genes) {
  own   <- genes
  three <- intersect(CONS_GENES, genes)
  nuc_a <- intersect(shared_genes[[NUCLEI[1]]], genes)
  nuc_c <- intersect(shared_genes[[NUCLEI[2]]], genes)
  members_in <- function(g, sets) lapply(sets, function(m) which(g %in% m))
  list(own   = list(genes = own,   members = members_in(own,   H_MM)),
       three = list(genes = three, members = members_in(three, H_MM)),
       nuc_a = list(genes = nuc_a, members = members_in(nuc_a, shared_members)),
       nuc_c = list(genes = nuc_c, members = members_in(nuc_c, shared_members)))
}
BACKGROUND_OF_VERSION <- lapply(genes_of_version, backgrounds_for)

# The consensus of the three cohorts uses the genes present in all of them
consensus_genes   <- lapply(genes_of_version, function(g) intersect(CONS_GENES, g))
consensus_members <- lapply(consensus_genes, function(g) lapply(H_MM, function(m) which(g %in% m)))


# ---------------------------------------------------------
# 4. Correlations with the human references
# ---------------------------------------------------------
STAT_NAMES <- c(
  paste0(rep(names(REFS), each = 3), "|", c("gene", "program", "oxphos genes")),
  paste0("common ", rep(c("nuc_all", "nuc_cm"), each = 4), "|",
         rep(c("gene, bulk", "gene, nuclear", "program, bulk", "program, nuclear"), 2)))

# Spearman correlations of one effect matrix E (genes x draws) with the human references.
#   ref_effects : effect matrices of the three references
#   ref_programs: program effects of the references on their own genes
#   own_programs: program effects of E on its own genes
reference_correlations <- function(E, ref_effects, ref_programs, own_programs) {
  genes <- rownames(E)
  n_draws <- ncol(E)
  out <- matrix(NA_real_, length(STAT_NAMES), n_draws, dimnames = list(STAT_NAMES, NULL))

  # (a) each reference on its own genes: gene level, Hallmark programs, 126 matched OxPhos genes
  for (r in names(REFS)) {
    ref <- REFS[[r]]
    common <- intersect(genes, rownames(ref_effects[[ref]]))
    out[paste0(r, "|gene"), ] <- colsp(E[common, , drop = FALSE], ref_effects[[ref]][common, , drop = FALSE])

    scored <- is.finite(own_programs[, 1]) & is.finite(ref_programs[[ref]][, 1])
    out[paste0(r, "|program"), ] <- colsp(own_programs[scored, , drop = FALSE], ref_programs[[ref]][scored, , drop = FALSE])

    oxphos_genes <- OXR[[ref]]
    if (all(OX %in% genes) && length(oxphos_genes) >= 30)
      out[paste0(r, "|oxphos genes"), ] <- colsp(E[oxphos_genes, , drop = FALSE], ref_effects[[ref]][oxphos_genes, , drop = FALSE])
  }

  # (b) human bulk and one nuclear reference on ONE common set of genes and Hallmark members
  for (b in names(NUCLEI)) {
    ref <- NUCLEI[[b]]
    g <- intersect(shared_genes[[ref]], genes)
    members <- lapply(shared_members, function(m) which(g %in% m))
    prog_mouse   <- rb_cols(E[g, , drop = FALSE], members)
    prog_bulk    <- rb_cols(ref_effects[[BULK]][g, , drop = FALSE], members)
    prog_nuclear <- rb_cols(ref_effects[[ref]][g, , drop = FALSE], members)
    scored <- is.finite(prog_mouse[, 1]) & is.finite(prog_bulk[, 1]) & is.finite(prog_nuclear[, 1])
    out[paste0("common ", b, "|gene, bulk"), ]       <- colsp(E[g, , drop = FALSE], ref_effects[[BULK]][g, , drop = FALSE])
    out[paste0("common ", b, "|gene, nuclear"), ]    <- colsp(E[g, , drop = FALSE], ref_effects[[ref]][g, , drop = FALSE])
    out[paste0("common ", b, "|program, bulk"), ]    <- colsp(prog_mouse[scored, , drop = FALSE], prog_bulk[scored, , drop = FALSE])
    out[paste0("common ", b, "|program, nuclear"), ] <- colsp(prog_mouse[scored, , drop = FALSE], prog_nuclear[scored, , drop = FALSE])
  }
  out
}


# ---------------------------------------------------------
# 5. The calculation for one set of weights (one point estimate or one block of draws)
#    weights_mouse / weights_human: resampling weights; which = "L" plain data, "La" small-sample adjusted data
# ---------------------------------------------------------
core <- function(weights_mouse, weights_human, which) {
  # effects of the unchanged cohorts and of the human references, exactly as in R/26
  effects <- effects_from(weights_mouse, weights_human, which)
  n_draws <- ncol(effects[[COHORT_A]])
  ref_effects  <- effects[REFS]
  ref_programs <- lapply(names(ref_effects), function(n) rb_cols(ref_effects[[n]], IDX[[n]]))
  names(ref_programs) <- names(ref_effects)

  version_weights <- make_version_weights(weights_mouse)
  n_prog <- length(PROG)
  program_effect <- array(NA_real_, c(n_prog, 4, N_VERSIONS, n_draws))      # program x background x version x draw
  median_effect  <- array(NA_real_, c(n_prog, N_VERSIONS, n_draws))         # median log2 fold change, own genes
  consensus_prog <- array(NA_real_, c(n_prog, N_VERSIONS, n_draws))         # consensus program effect, own genes
  stats          <- array(NA_real_, c(length(STAT_NAMES), 2 * N_VERSIONS, n_draws),
                          dimnames = list(STAT_NAMES, NULL, NULL))    # the point estimate keeps the statistic names
  consensus_check <- NA_real_

  for (i in seq_len(N_VERSIONS)) {
    data_i <- SAMPLE_SETS[[VERSIONS$sample_set[i]]]
    # effect of GSE194151 in this version: expression matrix times resampling weights
    E <- round(data_i[[which]][, rownames(version_weights[[i]]), drop = FALSE] %*% version_weights[[i]], 10)

    # program effects under the four backgrounds
    for (b in 1:4) {
      bg <- BACKGROUND_OF_VERSION[[i]][[b]]
      program_effect[, b, i, ] <- rb_cols(E[bg$genes, , drop = FALSE], bg$members)
    }
    median_effect[, i, ] <- med_cols(E, BACKGROUND_OF_VERSION[[i]]$own$members)

    # consensus = mean effect of the three cohorts over the genes all three have
    g <- consensus_genes[[i]]
    consensus <- round((effects[[COHORT_A]][g, , drop = FALSE] + effects[[COHORT_B]][g, , drop = FALSE] + E[g, , drop = FALSE]) / 3, 10)
    if (i == 1) consensus_check <- max(abs(consensus - effects[[CONS]][g, , drop = FALSE]))
    consensus_prog[, i, ] <- rb_cols(consensus, consensus_members[[i]])

    # correlations with human references (matrix() keeps one-draw results as matrices)
    own_prog_E <- matrix(program_effect[, 1, i, ], nrow = n_prog)
    own_prog_C <- matrix(consensus_prog[, i, ],    nrow = n_prog)
    stats[, i, ]              <- reference_correlations(E,         ref_effects, ref_programs, own_prog_E)
    stats[, N_VERSIONS + i, ] <- reference_correlations(consensus, ref_effects, ref_programs, own_prog_C)
  }
  list(program_effect = program_effect, median_effect = median_effect, consensus_prog = consensus_prog,
       stats = stats, consensus_check = consensus_check)
}


# ---------------------------------------------------------
# 6. Point estimates, with self-tests against the submitted results
# ---------------------------------------------------------
point <- core(point_w(MOUSE), point_w(HUM), "L")

submitted <- read_csv(file.path(RES, "program_effects_by_background.csv"), show_col_types = FALSE)
submitted_c <- submitted[submitted$dataset == COHORT_C, ]
for (b in 1:4) {
  rows <- submitted_c[submitted_c$background == BACKGROUNDS[b], ]
  position <- match(rows$program, PROG)                          # the arrays are indexed by position in PROG
  difference <- point$program_effect[position, b, 1, 1] - rows$r_rb
  stopifnot(sum(is.finite(difference)) > 40, max(abs(difference), na.rm = TRUE) < 1e-9)   # version 1 must equal the submitted primary results
}
stopifnot(point$consensus_check < 1e-12)                         # consensus of version 1 equals the submitted consensus
stopifnot(abs(point$stats["bulk|gene", N_VERSIONS + 1, 1] - PT$conc[CONS, BULK, "Gene level", 1]) < 1e-9)
stopifnot(abs(point$stats["bulk|program", N_VERSIONS + 1, 1] - PT$conc[CONS, BULK, "Hallmark programs", 1]) < 1e-9)
message("Self-tests passed: version 1 reproduces the submitted program effects and consensus correlations.")


# ---------------------------------------------------------
# 7. Resampling: the same draws as R/26 (same seeds), run in blocks of 100
# ---------------------------------------------------------
run_block <- function(block_number) {
  set.seed(26e5 + block_number)                                  # same seed as R/26
  n_draws <- min(BLOCK, B - (block_number - 1) * BLOCK)
  weights_mouse <- lapply(MOUSE, function(x) wmat(x, n_draws)$W)
  weights_human <- lapply(HUM,   function(x) wmat(x, n_draws)$W)
  list(plain    = core(weights_mouse, weights_human, "L"),
       adjusted = core(weights_mouse, weights_human, "La"))
}
blocks <- mclapply(seq_len(ceiling(B / BLOCK)), run_block, mc.cores = CORES)
stopifnot(all(vapply(blocks, function(b) is.list(b) && !is.null(b$plain), logical(1))))

# Join the blocks along the last (draw) dimension
stack_draws <- function(kind, name) {
  pieces <- lapply(blocks, function(b) b[[kind]][[name]])
  dims   <- dim(pieces[[1]])
  last   <- length(dims)
  total  <- sum(vapply(pieces, function(a) dim(a)[last], numeric(1)))
  array(unlist(pieces), c(dims[-last], total))
}
draws <- lapply(c(plain = "plain", adjusted = "adjusted"), function(kind)
  lapply(c(program_effect = "program_effect", stats = "stats"), function(name) stack_draws(kind, name)))


# ---------------------------------------------------------
# 8. Intervals (the construction of R/_intervals.R) and degrees of freedom (as in R/19b)
# ---------------------------------------------------------
dof <- read_csv(file.path(RES, "degrees_of_freedom.csv"), show_col_types = FALSE)
get_df <- function(name) dof$df[match(name, dof$name)]
df_version <- c(get_df("GSE194151 unflagged"), get_df("GSE194151 unflagged"),
                get_df("GSE194151 as deposited"), get_df("GSE194151 as deposited"),
                get_df("GSE194151 females only"), 8 + 8 - 2)

# Sampling variance of the sex-weighted effect, needed for the degrees of freedom of the consensus
effect_variance <- function(x, weights) {
  sexes <- intersect(unique(x$sex_ct), unique(x$sex_ds))
  L <- x$L[rowSums(x$L[, c(x$ct, x$ds)] > 0) >= 2, ]
  sum_sq <- 0; df_within <- 0
  for (s in sexes) for (arm in c("ct", "ds")) {
    animals <- x[[arm]][x[[paste0("sex_", arm)]] == s]
    resid <- L[, animals, drop = FALSE] - rowMeans(L[, animals, drop = FALSE])
    sum_sq <- sum_sq + rowSums(resid^2)
    df_within <- df_within + length(animals) - 1
  }
  n_per_sex <- sapply(sexes, function(s) (sum(x$sex_ct == s) + sum(x$sex_ds == s)) / 2)
  share <- if (weights == "equal") rep(1 / length(sexes), length(sexes)) else n_per_sex / sum(n_per_sex)
  per_sex_term <- sapply(sexes, function(s) 1 / sum(x$sex_ct == s) + 1 / sum(x$sex_ds == s))
  mean(sum_sq / df_within) * sum(share^2 * per_sex_term)
}
raw_sets <- list(unflagged = GSE194151_set("unflagged"), all30 = GSE194151_set("as deposited"),
                 females = GSE194151_set("females only"), males = all30_raw)
var_version <- sapply(seq_len(N_VERSIONS), function(i) effect_variance(raw_sets[[VERSIONS$sample_set[i]]], VERSIONS$weights[i]))
# the function must reproduce the values of R/19b for the versions that exist there
stopifnot(abs(var_version[1] - dof$effect_variance[match("GSE194151 unflagged", dof$name)]) < 1e-9)
stopifnot(abs(var_version[3] - dof$effect_variance[match("GSE194151 as deposited", dof$name)]) < 1e-9)

# Degrees of freedom of the consensus (Satterthwaite combination of the three cohorts)
satterthwaite <- function(variances, dfs) { v <- variances / 9; sum(v)^2 / sum(v^2 / dfs) }
df_consensus <- sapply(seq_len(N_VERSIONS), function(i)
  satterthwaite(c(dof$effect_variance[match(c("GSE284354", "GSE180065"), dof$name)], var_version[i]),
                c(get_df("GSE284354"), get_df("GSE180065"), df_version[i])))

# Interval of one estimate from its plain and adjusted draws; for differences use is_difference = TRUE
interval_of <- function(estimate, plain, adjusted, df, is_difference = FALSE) {
  if (is_difference) { r <- interval_diff(estimate, plain, adjusted, df); return(tibble(lo = r$diff_lo, hi = r$diff_hi)) }
  r <- interval_rho(estimate, plain, adjusted, df)
  tibble(lo = r$lo, hi = r$hi)
}


# ---------------------------------------------------------
# 9. Result tables
# ---------------------------------------------------------
# 9a. Program effects of every version, program and background, with intervals and the median log2 fold change
program_rows <- list()
for (i in seq_len(N_VERSIONS)) for (b in 1:4) for (p in seq_along(PROG)) {
  estimate <- point$program_effect[p, b, i, 1]
  ci <- interval_of(estimate, draws$plain$program_effect[p, b, i, ], draws$adjusted$program_effect[p, b, i, ], df_version[i])
  program_rows[[length(program_rows) + 1]] <- bind_cols(
    tibble(variant = VERSIONS$variant[i], heart_libraries_only = VERSIONS$heart_only[i], background = BACKGROUNDS[b],
           program = PROG[p], genes_in_background = length(BACKGROUND_OF_VERSION[[i]][[b]]$genes), r_rb = estimate,
           median_log2FC = if (b == 1) point$median_effect[p, i, 1] else NA_real_), ci)
}
program_table <- bind_rows(program_rows)
write_csv(program_table, file.path(RES, "gse194151_variants_program_effects.csv"))

# 9b. Paired differences: animal weighting minus equal weighting (same draws)
difference_rows <- list()
for (pair in list(c(2, 1), c(4, 3))) for (b in 1:4) for (p in seq_along(PROG)) {
  estimate <- point$program_effect[p, b, pair[1], 1] - point$program_effect[p, b, pair[2], 1]
  plain    <- draws$plain$program_effect[p, b, pair[1], ]    - draws$plain$program_effect[p, b, pair[2], ]
  adjusted <- draws$adjusted$program_effect[p, b, pair[1], ] - draws$adjusted$program_effect[p, b, pair[2], ]
  ci <- interval_of(estimate, plain, adjusted, df_version[pair[1]], is_difference = TRUE)
  difference_rows[[length(difference_rows) + 1]] <- bind_cols(
    tibble(comparison = paste(VERSIONS$variant[pair[1]], "minus", VERSIONS$variant[pair[2]]),
           background = BACKGROUNDS[b], program = PROG[p], difference = estimate), ci)
}
write_csv(bind_rows(difference_rows), file.path(RES, "gse194151_variants_weighting_differences.csv"))

# 9c. Stable and robust programs. Partner cohorts come from the submitted results.
partners <- submitted[submitted$dataset %in% c(COHORT_A, COHORT_B), c("program", "dataset", "background", "r_rb")]
partners <- pivot_wider(partners, names_from = dataset, values_from = r_rb)
names(partners)[3:4] <- c("partner_a", "partner_b")
signs <- left_join(program_table[, c("variant", "heart_libraries_only", "background", "program", "r_rb")], partners, by = c("program", "background"))
signs$same_sign_in_all_three <- is.finite(signs$r_rb) & is.finite(signs$partner_a) & is.finite(signs$partner_b) &
  abs(sign(signs$r_rb) + sign(signs$partner_a) + sign(signs$partner_b)) == 3
signs$direction <- ifelse(signs$same_sign_in_all_three, ifelse(signs$r_rb > 0, "up", "down"), "")
stability <- signs %>% group_by(variant, heart_libraries_only, program) %>%
  summarise(stable = all(same_sign_in_all_three) && length(unique(direction)) == 1, direction = ifelse(stable, direction[1], ""), .groups = "drop")
primary_nine <- stability$program[stability$variant == VERSIONS$variant[1] & stability$stable]
fair <- stability[stability$variant %in% VERSIONS$variant[c(1, 2, 5)], ] %>% group_by(program) %>%
  summarise(robust = all(stable) && length(unique(direction)) == 1, .groups = "drop")
stability <- left_join(stability, fair, by = "program")
stability$in_primary_nine <- stability$program %in% primary_nine
write_csv(stability, file.path(RES, "gse194151_variants_program_stability.csv"))

# 9d. Oxidative phosphorylation
oxphos <- program_table[program_table$program == "OXIDATIVE_PHOSPHORYLATION",
                        c("variant", "background", "r_rb", "lo", "hi", "median_log2FC")]
write_csv(oxphos, file.path(RES, "gse194151_variants_oxphos.csv"))

# 9e. Correlations with human references: GSE194151 itself and the consensus of the three cohorts
reference_rows <- list()
for (u in seq_len(2 * N_VERSIONS)) {
  i <- (u - 1) %% N_VERSIONS + 1
  what <- if (u <= N_VERSIONS) "GSE194151 version" else "consensus of the three cohorts"
  df <- if (u <= N_VERSIONS) min(df_version[i], 61) else df_consensus[i]        # 61 = degrees of freedom of the human bulk data
  for (s in STAT_NAMES) {
    estimate <- point$stats[s, u, 1]
    ci <- interval_of(estimate, draws$plain$stats[match(s, STAT_NAMES), u, ], draws$adjusted$stats[match(s, STAT_NAMES), u, ], df)
    reference_rows[[length(reference_rows) + 1]] <- bind_cols(tibble(variant = VERSIONS$variant[i], dataset = what, statistic = s, rho = estimate), ci)
  }
  # nuclear minus bulk correlation, on the common background, within the same draws
  for (b in c("nuc_all", "nuc_cm")) for (level in c("gene", "program")) {
    nuclear <- paste0("common ", b, "|", level, ", nuclear"); bulk <- paste0("common ", b, "|", level, ", bulk")
    estimate <- point$stats[nuclear, u, 1] - point$stats[bulk, u, 1]
    ci <- interval_of(estimate, draws$plain$stats[match(nuclear, STAT_NAMES), u, ] - draws$plain$stats[match(bulk, STAT_NAMES), u, ],
                      draws$adjusted$stats[match(nuclear, STAT_NAMES), u, ] - draws$adjusted$stats[match(bulk, STAT_NAMES), u, ], df, is_difference = TRUE)
    reference_rows[[length(reference_rows) + 1]] <- bind_cols(
      tibble(variant = VERSIONS$variant[i], dataset = what, statistic = paste0("common ", b, "|", level, ", nuclear minus bulk"), rho = estimate), ci)
  }
}
reference_table <- bind_rows(reference_rows)
write_csv(reference_table, file.path(RES, "gse194151_variants_reference_dependence.csv"))


# ---------------------------------------------------------
# 10. Summary printed to the log
# ---------------------------------------------------------
options(width = 230)
cat("\n=== Programs stable in the three cohorts under all four backgrounds ===\n")
print(as.data.frame(stability %>% group_by(variant, heart_libraries_only) %>%
  summarise(n_stable_of_50 = sum(stable), of_the_primary_nine = sum(stable & in_primary_nine), .groups = "drop")), row.names = FALSE)
cat("\nThe nine of the primary analysis under each version (+ up, - down, . not stable)\n")
nine <- stability[stability$in_primary_nine, ]
nine$symbol <- ifelse(nine$stable, ifelse(nine$direction == "up", "+", "-"), ".")
print(as.data.frame(pivot_wider(nine[, c("program", "variant", "symbol")], names_from = variant, values_from = symbol)), row.names = FALSE)
cat("\nRobust (stable in versions 1, 2 and 5):", paste(tolower(fair$program[fair$robust]), collapse = ", "), "\n")
cat("\nOxidative phosphorylation, program effect [95% interval]\n")
oxphos$text <- sprintf("%+.2f [%+.2f, %+.2f]", oxphos$r_rb, oxphos$lo, oxphos$hi)
print(as.data.frame(pivot_wider(oxphos[, c("variant", "background", "text")], names_from = background, values_from = text)), row.names = FALSE)
cat("\nConsensus against human references\n")
show <- reference_table[reference_table$dataset == "consensus of the three cohorts" &
  reference_table$statistic %in% c("bulk|gene", "bulk|program", "nuc_all|gene", "nuc_all|program", "common nuc_all|program, nuclear minus bulk"), ]
show$text <- sprintf("%+.2f [%+.2f, %+.2f]", show$rho, show$lo, show$hi)
print(as.data.frame(pivot_wider(show[, c("variant", "statistic", "text")], names_from = statistic, values_from = text)), row.names = FALSE)
message("\nWrote results/gse194151_variants_*.csv")
