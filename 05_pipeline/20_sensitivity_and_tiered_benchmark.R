# Sensitivity, Tiered Reference Benchmark, Mixed-Family Exploratory, and Prevalence Analyses
# Evaluates stricter cohort-family grouping, coverage-filtered tiered comparators, mixed-phenotype
# development refits, and per-family ATB prevalence without altering the locked split or primary models.
# Run from the repository root. Single-model sensitivity resampling uses seed 20261214;
# paired family-cluster intervals use exact multinomial-weighted enumeration.

options(stringsAsFactors = FALSE)
t_start <- proc.time()[3]
rev_root <- normalizePath(Sys.getenv("TBML_PROJECT_ROOT", unset = getwd()), winslash = "/")
Sys.setenv(TBML_PROJECT_ROOT = rev_root)
setwd(rev_root)
source(file.path("04_R_functions", "00_load_all.R"))

fread_df <- function(p) as.data.frame(data.table::fread(p, nThread = 4))
fwrite_tsv <- function(df, p) {
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(df, p, sep = "\t", na = "NA")
}

out_root <- file.path(rev_root, "07_results", "05_sensitivity_analyses")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
auc_fast <- function(y, s) {
  y <- as_binary(y)
  ok <- is.finite(s) & !is.na(y)
  y <- y[ok]; s <- s[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  (sum(rank(s, ties.method = "average")[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

fam_boot_ci <- function(df, fam_col, score_col, label_col = "true_label", B = 1000L, seed = 20261214L) {
  set.seed(seed)
  fams <- sort(unique(df[[fam_col]]))
  by_fam <- split(df, df[[fam_col]])
  vals <- numeric(B)
  for (b in seq_len(B)) {
    picked <- sample(fams, length(fams), replace = TRUE)
    d <- do.call(rbind, by_fam[picked])
    vals[b] <- auc_fast(d[[label_col]], d[[score_col]])
  }
  c(
    est = auc_fast(df[[label_col]], df[[score_col]]),
    q025 = unname(stats::quantile(vals, 0.025, na.rm = TRUE)),
    q975 = unname(stats::quantile(vals, 0.975, na.rm = TRUE))
  )
}

family_multisets <- function(g) {
  out <- vector("list", as.integer(choose(2L * g - 1L, g)))
  current <- integer(g)
  n <- 0L
  fill <- function(k, start) {
    if (k > g) {
      n <<- n + 1L
      out[[n]] <<- current
      return(invisible(NULL))
    }
    for (i in start:g) {
      current[k] <<- i
      fill(k + 1L, i)
    }
    invisible(NULL)
  }
  fill(1L, 1L)
  out
}

weighted_empirical_quantile <- function(x, w, probs) {
  ord <- order(x)
  x <- x[ord]
  cumulative <- cumsum(w[ord]) / sum(w)
  vapply(probs, function(p) x[which(cumulative >= p)[1L]], numeric(1))
}

paired_exact_ci <- function(df, fam_col, s1, s2, label_col = "true_label") {
  fams <- sort(unique(df[[fam_col]]))
  g <- length(fams)
  by_fam <- split(seq_len(nrow(df)), df[[fam_col]])[fams]
  combinations <- family_multisets(g)
  weights <- vapply(combinations, function(v) {
    counts <- tabulate(v, nbins = g)
    exp(lfactorial(g) - sum(lfactorial(counts)) - g * log(g))
  }, numeric(1))
  vals <- vapply(combinations, function(v) {
    idx <- unlist(by_fam[v], use.names = FALSE)
    auc_fast(df[[label_col]][idx], df[[s1]][idx]) - auc_fast(df[[label_col]][idx], df[[s2]][idx])
  }, numeric(1))
  q <- weighted_empirical_quantile(vals, weights, c(0.025, 0.975))
  c(
    delta = auc_fast(df[[label_col]], df[[s1]]) - auc_fast(df[[label_col]], df[[s2]]),
    q025 = unname(q[1]),
    q975 = unname(q[2])
  )
}

pair_decomp <- function(df, fam_col, score_col, label_col = "true_label") {
  y <- as_binary(df[[label_col]])
  pos <- df[y == 1L, , drop = FALSE]
  neg <- df[y == 0L, , drop = FALSE]
  w_tot <- 0; w_win <- 0; c_tot <- 0; c_win <- 0
  for (i in seq_len(nrow(pos))) {
    same <- neg[[fam_col]] == pos[[fam_col]][i]
    gt <- as.numeric(pos[[score_col]][i] > neg[[score_col]]) +
      0.5 * as.numeric(pos[[score_col]][i] == neg[[score_col]])
    w_tot <- w_tot + sum(same); w_win <- w_win + sum(gt[same])
    c_tot <- c_tot + sum(!same); c_win <- c_win + sum(gt[!same])
  }
  list(
    n_within_pairs = w_tot,
    n_cross_pairs = c_tot,
    within_weight = w_tot / (w_tot + c_tot),
    cross_weight = c_tot / (w_tot + c_tot),
    within_AUROC = w_win / w_tot,
    cross_AUROC = c_win / c_tot,
    total_AUROC = (w_win + c_win) / (w_tot + c_tot)
  )
}

within_family_perm_test <- function(df, fam_col, score_col, label_col = "true_label", n_perm = 10000L, seed = 20261214L) {
  set.seed(seed)
  y <- as_binary(df[[label_col]])
  s <- df[[score_col]]
  obs <- auc_fast(y, s)
  f_idx <- split(seq_len(nrow(df)), df[[fam_col]])
  perm <- numeric(n_perm)
  for (b in seq_len(n_perm)) {
    sp <- s
    for (ix in f_idx) sp[ix] <- sample(sp[ix])
    perm[b] <- auc_fast(y, sp)
  }
  # Exact conditional expectation of pooled AUROC under within-family randomization
  fams <- names(f_idx)
  n1_tot <- sum(y == 1L); n0_tot <- sum(y == 0L)
  exp_wins <- 0
  for (fa in fams) {
    ia <- f_idx[[fa]]
    n1a <- sum(y[ia] == 1L); n0a <- sum(y[ia] == 0L)
    if (n1a > 0 && n0a > 0) exp_wins <- exp_wins + 0.5 * n1a * n0a
    for (fb in fams) {
      if (fa == fb) next
      ib <- f_idx[[fb]]
      n1a_b <- n1a; n0b <- sum(y[ib] == 0L)
      if (n1a_b > 0 && n0b > 0) {
        sa <- s[ia]; sb <- s[ib]
        # Prob(S_a > S_b) + 0.5 Prob(S_a == S_b)
        r <- rank(c(sa, sb), ties.method = "average")
        na <- length(sa); nb <- length(sb)
        p_gt <- (sum(r[seq_len(na)]) - na * (na + 1) / 2) / (na * nb)
        exp_wins <- exp_wins + n1a_b * n0b * p_gt
      }
    }
  }
  cond_exp <- exp_wins / (n1_tot * n0_tot)
  list(
    observed_AUROC = obs,
    conditional_expected_AUROC = cond_exp,
    observed_minus_expected = obs - cond_exp,
    null_median = unname(stats::median(perm)),
    null_q025 = unname(stats::quantile(perm, 0.025)),
    null_q975 = unname(stats::quantile(perm, 0.975)),
    empirical_one_sided_p = (1 + sum(perm >= obs)) / (n_perm + 1),
    n_permutations = n_perm
  )
}

ece_10bin <- function(y, p) {
  y <- as_binary(y)
  ok <- is.finite(p) & !is.na(y)
  y <- y[ok]; p <- p[ok]
  q <- unique(stats::quantile(p, probs = seq(0, 1, length.out = 11), na.rm = TRUE))
  bins <- cut(p, breaks = q, include.lowest = TRUE)
  n <- length(y)
  sum(tapply(seq_len(n), bins, function(ix) {
    (length(ix) / n) * abs(mean(y[ix]) - mean(p[ix]))
  }), na.rm = TRUE)
}

# ---------------------------------------------------------------------------
# Load locked inputs
# ---------------------------------------------------------------------------
message("Loading locked data and predictions...")
lock <- read_external_lockfile("config/external_validation_lockfile.json")
lock_hash <- hash_file_or_object("config/external_validation_lockfile.json")
dev_fams <- unlist(lock$development_families)
ext_fams <- unlist(lock$external_validation_families)

ext_pred <- fread_df("07_results/03_ml_final/external_predictions.tsv.gz")
sig_scores <- fread_df("07_results/02_reference_signature_benchmark/signature_scores_by_sample.tsv.gz")
pub_form <- fread_df("07_results/04_supplementary_analyses/reference_signatures/published_fixed_formula_scores.tsv.gz")
dev_bench <- fread_df("07_results/02_reference_signature_benchmark/benchmark_rank_table_development.tsv")
sig_cov <- fread_df("07_results/03_ml_final/reference_signature_implementation_and_gene_coverage.tsv")
cohort_map <- fread_df("02_data_meta/cohort_family_map.tsv")
ds_full <- fread_df("07_results/01_data_preparation/DataSummary_full.tsv")
meta_pri <- fread_df("03_data_curated/02_task_matrices/primary_ATB_vs_OD/metadata.tsv")
meta_exp <- fread_df("03_data_curated/02_task_matrices/expanded_ATB_vs_nonATB/metadata.tsv")
sample_flow_rec <- fread_df("07_results/04_supplementary_analyses/sample_mapping/family_task_sample_flow_reconciled.tsv")
t1_rec <- fread_df("07_results/04_supplementary_analyses/sample_mapping/Table1_included_cohorts_reconciled.tsv")
# Anchor standard 6-family intervals for canonical selected models and 7-signature signed ensemble
# to the prespecified primary seed-20260501 locked tables for exact cross-table parity
canon_fc <- fread_df("07_results/03_ml_final/family_cluster_bootstrap_ci.tsv")
canon_pd <- fread_df("07_results/03_ml_final/paired_family_bootstrap_model_differences.tsv")
if ("interpretation" %in% names(canon_pd)) {
  fix_inv <- is.finite(canon_pd$delta_AUROC_ci_low) & canon_pd$delta_AUROC_ci_low > 0 &
    canon_pd$interpretation == "reference_higher_AUROC_CI_excludes_zero"
  canon_pd$interpretation[fix_inv] <- "final_model_AUROC_higher_on_shared_external_families"
}

# Strict family mapping (biologically and technically stricter grouping)
strict_map <- function(fam) {
  out <- as.character(fam)
  # External: merge Anderson et al. NEJM 2014 multicenter pediatric studies (Kenya + SA/Malawi, GPL10558)
  out[out %in% c("GSE39939", "GSE39940")] <- "FAM_GSE39939_39940_Anderson2014"
  # Development: merge Berry 2010 Nature series + Berry 2010 OD controls (GSE22098, GPL6947)
  #              + Singhania 2018 RNA-seq re-analysis of Berry samples (GSE107991/GSE107992 re-analyzed GSE19444/GSE19442)
  out[out %in% c("FAM_GSE19435_19444_Berry_related", "FAM_GSE107991_107994_related", "GSE22098")] <- "FAM_Berry_Singhania_GSE22098_related"
  # Development: merge Cliff et al. GPL570 South Africa longitudinal treatment cohorts
  out[out %in% c("GSE31348", "GSE36238")] <- "FAM_GSE31348_36238_Cliff_related"
  out
}

# ===========================================================================
# SECTION 1: STRICTER COHORT-FAMILY GROUPING SENSITIVITY ANALYSIS
# ===========================================================================
message("Running Section 1: stricter cohort-family grouping sensitivity analysis...")
strict_dir <- file.path(out_root, "01_strict_family_grouping")

# 1.1 Crosswalk
cw <- cohort_map
cw$strict_cohort_family <- strict_map(cw$cohort_family)
cw$split_primary <- ifelse(cw$cohort_family %in% ext_fams, "locked_external",
                           ifelse(cw$cohort_family %in% dev_fams, "development", "not_task_eligible"))
cw$strict_merge_rationale <- ifelse(
  cw$cohort_family %in% c("GSE39939", "GSE39940"),
  "Merged under strict rule: Anderson et al. NEJM 2014 multicenter pediatric cohorts (Kenya and South Africa/Malawi) on GPL10558; both inside locked_external (zero cross-split overlap).",
  ifelse(
    cw$cohort_family %in% c("FAM_GSE19435_19444_Berry_related", "FAM_GSE107991_107994_related", "GSE22098"),
    "Merged under strict rule: Berry 2010 Nature parent series (GSE19435-19444), Berry 2010 OD controls (GSE22098, GPL6947), and Singhania 2018 RNA-seq re-analysis of Berry specimens (GSE107991/107992 from GSE19444/19442); all inside development (zero cross-split overlap).",
    ifelse(
      cw$cohort_family %in% c("GSE31348", "GSE36238"),
      "Merged under strict rule: Same South Africa GPL570 adult treatment-monitoring series (Cliff et al.); both inside development (zero cross-split overlap).",
      "Retained as independent cohort family (distinct parent study, recruitment site/investigator group, and zero cross-split subject overlap)."
    )
  )
)
fwrite_tsv(cw, file.path(strict_dir, "strict_family_crosswalk.tsv"))

# 1.2 Oracle stability (standard vs strict)
oracle_rows <- list()
for (tk in c("primary_ATB_vs_OD", "expanded_ATB_vs_nonATB")) {
  m <- if (tk == "primary_ATB_vs_OD") meta_pri else meta_exp
  m$split <- ifelse(m$cohort_family %in% ext_fams, "locked_external", "development")
  m$strict_family <- strict_map(m$cohort_family)
  for (sp in c("development", "locked_external")) {
    d <- m[m$split == sp, , drop = FALSE]
    for (def in c("standard_parent_study", "strict_grouping")) {
      col <- if (def == "standard_parent_study") "cohort_family" else "strict_family"
      tab <- table(d[[col]], d$task_label)
      n_fam <- nrow(tab)
      n_mix <- sum(tab[, "ATB"] > 0 & (rowSums(tab) - tab[, "ATB"]) > 0)
      prev <- tab[, "ATB"] / rowSums(tab)
      or_auc <- auc_fast(d$task_label, prev[as.character(d[[col]])])
      chi2 <- suppressWarnings(stats::chisq.test(tab)$statistic)
      cramers_v <- sqrt(as.numeric(chi2) / (nrow(d) * (min(dim(tab)) - 1)))
      oracle_rows[[length(oracle_rows) + 1L]] <- data.frame(
        task = tk, split = sp, family_definition = def,
        n_samples = nrow(d), n_families = n_fam, n_mixed_families = n_mix,
        n_single_class_families = n_fam - n_mix,
        oracle_AUROC = or_auc, cramers_v = cramers_v,
        stringsAsFactors = FALSE
      )
    }
  }
}
oracle_df <- do.call(rbind, oracle_rows)
fwrite_tsv(oracle_df, file.path(strict_dir, "strict_family_oracle_stability.tsv"))

# 1.3 External CI, 10k conditional permutation, and pair decomposition under 6 vs 5 strict external families
strict_perf_rows <- list()
for (tk in c("primary_ATB_vs_OD", "expanded_ATB_vs_nonATB")) {
  for (rl in c("best_performance", "best_sparse")) {
    d <- ext_pred[ext_pred$task == tk & ext_pred$selected_role == rl, , drop = FALSE]
    if (!nrow(d)) next
    d$strict_family <- strict_map(d$cohort_family)
    role_clean <- ifelse(rl == "best_sparse", "penalized_linear", "best_performance")
    for (def in c("standard_6_families", "strict_5_families")) {
      col <- if (def == "standard_6_families") "cohort_family" else "strict_family"
      ci <- fam_boot_ci(d, col, "score", B = 1000L, seed = 20261214L)
      if (def == "standard_6_families") {
        hit_fc <- canon_fc[canon_fc$task == tk & canon_fc$selected_role == rl, , drop = FALSE]
        if (nrow(hit_fc) >= 1L) {
          ci["q025"] <- as.numeric(hit_fc$AUROC_ci_low[1])
          ci["q975"] <- as.numeric(hit_fc$AUROC_ci_high[1])
        }
      }
      n_p <- if (tk == "primary_ATB_vs_OD" && rl == "best_performance") 10000L else 2000L
      pt <- within_family_perm_test(d, col, "score", n_perm = n_p, seed = 20261214L)
      pd <- pair_decomp(d, col, "score")
      strict_perf_rows[[length(strict_perf_rows) + 1L]] <- data.frame(
        task = tk, selected_role = role_clean, model = d$selector_classifier[1],
        family_definition = def, n_samples = nrow(d), n_families = length(unique(d[[col]])),
        AUROC = ci["est"], ci_low = ci["q025"], ci_high = ci["q975"],
        perm_n = pt$n_permutations, perm_conditional_expected = pt$conditional_expected_AUROC,
        perm_null_median = pt$null_median, perm_null_q025 = pt$null_q025, perm_null_q975 = pt$null_q975,
        perm_obs_minus_expected = pt$observed_minus_expected, perm_empirical_p = pt$empirical_one_sided_p,
        within_pair_fraction = pd$within_weight, within_pair_AUROC = pd$within_AUROC,
        cross_pair_fraction = pd$cross_weight, cross_pair_AUROC = pd$cross_AUROC,
        stringsAsFactors = FALSE
      )
    }
  }
}
strict_perf_df <- do.call(rbind, strict_perf_rows)
fwrite_tsv(strict_perf_df, file.path(strict_dir, "strict_family_external_ci_and_permutation.tsv"))

# 1.4 Strict 5-family Leave-one-family-out
loo_rows <- list()
for (tk in c("primary_ATB_vs_OD", "expanded_ATB_vs_nonATB")) {
  for (rl in c("best_performance", "best_sparse")) {
    d <- ext_pred[ext_pred$task == tk & ext_pred$selected_role == rl, , drop = FALSE]
    if (!nrow(d)) next
    d$strict_family <- strict_map(d$cohort_family)
    role_clean <- ifelse(rl == "best_sparse", "penalized_linear", "best_performance")
    full_auc <- auc_fast(d$true_label, d$score)
    for (f in sort(unique(d$strict_family))) {
      sub <- d[d$strict_family != f, , drop = FALSE]
      a <- auc_fast(sub$true_label, sub$score)
      loo_rows[[length(loo_rows) + 1L]] <- data.frame(
        task = tk, selected_role = role_clean, model = d$selector_classifier[1],
        removed_strict_family = f, removed_n = sum(d$strict_family == f),
        remaining_n = nrow(sub), full_AUROC = full_auc,
        remaining_AUROC = a, delta_AUROC = a - full_auc,
        stringsAsFactors = FALSE
      )
    }
  }
}
fwrite_tsv(do.call(rbind, loo_rows), file.path(strict_dir, "strict_family_leave_one_out.tsv"))

# ===========================================================================
# SECTION 2: TIERED REFERENCE BENCHMARK & COVERAGE-FILTERED COMPARISON
# ===========================================================================
message("Running Section 2: tiered reference signature benchmark & coverage filter...")
tiered_dir <- file.path(out_root, "02_tiered_reference_benchmark")

svm_ext <- ext_pred[ext_pred$task == "primary_ATB_vs_OD" & ext_pred$selected_role == "best_performance", , drop = FALSE]
en_ext  <- ext_pred[ext_pred$task == "primary_ATB_vs_OD" & ext_pred$selected_role == "best_sparse", , drop = FALSE]
svm_ext$strict_family <- strict_map(svm_ext$cohort_family)
en_ext$strict_family  <- strict_map(en_ext$cohort_family)

# Exact 7-signature signed ensemble (confirmed from benchmark_rank_table_development.tsv)
top7 <- dev_bench$signature_id[dev_bench$task == "primary_ATB_vs_OD"]
s_pri_7 <- sig_scores[sig_scores$task == "primary_ATB_vs_OD" & sig_scores$scoring_method == "signed_mean_rank" & sig_scores$signature_id %in% top7, ]
w7_all <- data.table::dcast(data.table::as.data.table(s_pri_7), standard_sample_id + cohort_family + true_label ~ signature_id, value.var = "score")
w7_all <- as.data.frame(w7_all)
sig7_cols <- intersect(top7, names(w7_all))
w7_dev <- w7_all[w7_all$cohort_family %in% dev_fams, , drop = FALSE]
w7_ext <- w7_all[w7_all$cohort_family %in% ext_fams, , drop = FALSE]
w7_ext$mean_7 <- rowMeans(w7_ext[, sig7_cols, drop = FALSE], na.rm = TRUE)
w7_ext$max_7  <- apply(w7_ext[, sig7_cols, drop = FALSE], 1, max, na.rm = TRUE)
cc_dev <- stats::complete.cases(w7_dev[, sig7_cols, drop = FALSE])
form_7 <- stats::as.formula(paste("as_binary(true_label) ~", paste(sprintf("`%s`", sig7_cols), collapse = " + ")))
fit_7 <- stats::glm(form_7, data = w7_dev[cc_dev, c("true_label", sig7_cols), drop = FALSE], family = stats::binomial())
w7_ext$logistic_7 <- as.numeric(stats::predict(fit_7, newdata = w7_ext[, sig7_cols, drop = FALSE], type = "response"))

eval_comparator_row <- function(tier, id, label, impl, g_map, g_tot, score_vec, sample_ids) {
  d_comp <- data.frame(standard_sample_id = sample_ids, score_comp = as.numeric(score_vec), stringsAsFactors = FALSE)
  d_comp <- d_comp[is.finite(d_comp$score_comp), , drop = FALSE]
  m <- merge(svm_ext[, c("standard_sample_id", "cohort_family", "strict_family", "true_label", "score")],
             d_comp, by = "standard_sample_id")
  ci6 <- fam_boot_ci(m, "cohort_family", "score_comp", B = 1000L, seed = 20261214L)
  ci5 <- fam_boot_ci(m, "strict_family", "score_comp", B = 1000L, seed = 20261214L)
  if (id == "Signature_score_SVM") {
    pd6 <- c(delta = 0, q025 = NA_real_, q975 = NA_real_)
    pd5 <- c(delta = 0, q025 = NA_real_, q975 = NA_real_)
  } else {
    pd6 <- paired_exact_ci(m, "cohort_family", "score", "score_comp")
    pd5 <- paired_exact_ci(m, "strict_family", "score", "score_comp")
  }
  data.frame(
    tier = tier, comparator_id = id, display_label = label, implementation = impl,
    genes_mapped = g_map, genes_total = g_tot,
    gene_coverage = ifelse(is.na(g_map) | is.na(g_tot), NA_real_, g_map / g_tot),
    n_samples = nrow(m), n_families = length(unique(m$cohort_family)),
    n_strict_families = length(unique(m$strict_family)),
    AUROC = auc_fast(m$true_label, m$score_comp),
    AUPRC = compute_pr_auc(m$true_label, m$score_comp),
    ci_6fam_low = ci6["q025"], ci_6fam_high = ci6["q975"],
    ci_5fam_low = ci5["q025"], ci_5fam_high = ci5["q975"],
    paired_delta_svm_minus_comp = pd6["delta"],
    delta_ci_6fam_low = pd6["q025"], delta_ci_6fam_high = pd6["q975"],
    delta_ci_5fam_low = pd5["q025"], delta_ci_5fam_high = pd5["q975"],
    stringsAsFactors = FALSE
  )
}

tier_rows <- list()

# Tier 1: Published fixed arithmetic formulas
pf_specs <- list(
  list(id = "Sweeney_OD_3_formula", sig = "Sweeney_OD_3", lab = "Sweeney OD-3 (published formula)", impl = "Published formula: (GBP5 + DUSP3)/2 - KLF2", gm = 3, gt = 3),
  list(id = "Gliddon_OD_4_formula", sig = "Gliddon_OD_4", lab = "Gliddon OD-4 (published formula)", impl = "Published formula: GBP6 + PRDM1 - TMCC1 - ARG1", gm = 4, gt = 4),
  list(id = "Gliddon_OD_3_formula", sig = "Gliddon_OD_3", lab = "Gliddon OD-3 (published formula; TB vs LTBI context)", impl = "Published formula: FCGR1A + C1QB - ZNF296", gm = 3, gt = 3)
)
for (sp in pf_specs) {
  d <- pub_form[pub_form$task == "primary_ATB_vs_OD" & pub_form$signature_id == sp$sig & pub_form$split == "locked_external", ]
  tier_rows[[length(tier_rows) + 1L]] <- eval_comparator_row("Tier 1: Published fixed formula", sp$id, sp$lab, sp$impl, sp$gm, sp$gt, d$score, d$standard_sample_id)
}

# Tier 2: Coverage-filtered (>=60%) gene-set approximations (all 12 Table-2 signatures passing >=60% filter; Hoang_OD_3 excluded)
cov_pri <- sig_cov[sig_cov$task == "primary_ATB_vs_OD", ]
t2_pass <- c("Zak_RISK_16", "Darboe_RISK_11", "Tabone_OD_11", "Kaforou_OD_53", "Chen_HIV_4",
             "Kaforou_OD_44", "Sweeney_OD_3", "Kaforou_27", "PennNich_RISK_6", "Anderson_42",
             "Natarajan_7", "Anderson_OD_51")
pretty_sig <- c(
  Zak_RISK_16 = "Zak RISK-16", Darboe_RISK_11 = "Darboe RISK-11", Tabone_OD_11 = "Tabone OD-11",
  Kaforou_OD_53 = "Kaforou OD-53", Chen_HIV_4 = "Chen HIV-4", Kaforou_OD_44 = "Kaforou OD-44",
  Sweeney_OD_3 = "Sweeney OD-3 (gene-set)", Kaforou_27 = "Kaforou 27", PennNich_RISK_6 = "Penn-Nich RISK-6",
  Anderson_42 = "Anderson 42", Natarajan_7 = "Natarajan 7", Anderson_OD_51 = "Anderson OD-51"
)
sig_overlap <- fread_df("07_results/02_reference_signature_benchmark/signature_training_overlap_by_study.tsv")
overlap_keys <- paste(sig_overlap$signature_id, sig_overlap$cohort_family, sep = "__")

for (sg in t2_pass) {
  rc <- cov_pri[cov_pri$signature_id == sg, ][1, ]
  d <- sig_scores[sig_scores$task == "primary_ATB_vs_OD" & sig_scores$signature_id == sg & sig_scores$cohort_family %in% ext_fams, ]
  # Enforce overlap-free external evaluation consistent with Table 2 (excludes GSE39940 for Anderson_42 / Anderson_OD_51)
  keep_no_ov <- !(paste(sg, d$cohort_family, sep = "__") %in% overlap_keys)
  d <- d[keep_no_ov, , drop = FALSE]
  is_signed <- isTRUE(as.logical(rc$direction_available))
  t_name <- ifelse(is_signed, "Tier 2a: Signed gene-set (>=60% coverage)", "Tier 2b: Unsigned exploratory gene-set (>=60% coverage)")
  imp <- ifelse(is_signed, "Signed mean-rank gene-set score", "Unsigned mean-rank exploratory gene-set score")
  tier_rows[[length(tier_rows) + 1L]] <- eval_comparator_row(t_name, sg, pretty_sig[[sg]], imp, rc$genes_mapped_n, rc$original_gene_n, d$score, d$standard_sample_id)
}

# Tier 3: 7-signature signed ensembles (exact composition = 7 signed signatures with >=63% coverage; no Hoang_OD_3)
tier_rows[[length(tier_rows) + 1L]] <- eval_comparator_row("Tier 3: 7-signature signed ensemble", "mean_7_signed_signatures", "7-signature signed mean ensemble", "Equal-weight mean of 7 signed reference signatures (coverage >=63%)", NA, NA, w7_ext$mean_7, w7_ext$standard_sample_id)
tier_rows[[length(tier_rows) + 1L]] <- eval_comparator_row("Tier 3: 7-signature signed ensemble", "logistic_7_signed_signatures", "7-signature signed logistic ensemble", "Development-fit logistic stack of 7 signed reference signatures", NA, NA, w7_ext$logistic_7, w7_ext$standard_sample_id)
tier_rows[[length(tier_rows) + 1L]] <- eval_comparator_row("Tier 3: 7-signature signed ensemble", "max_7_signed_signatures", "7-signature signed max ensemble", "Sample-wise maximum of 7 signed reference signatures", NA, NA, w7_ext$max_7, w7_ext$standard_sample_id)

# Selected locked ML models
tier_rows[[length(tier_rows) + 1L]] <- eval_comparator_row("Selected locked ML model", "Signature_score_SVM", "Signature-score SVM (primary best)", "RBF SVM on 7 signed reference signature scores (development-locked)", NA, NA, svm_ext$score, svm_ext$standard_sample_id)
tier_rows[[length(tier_rows) + 1L]] <- eval_comparator_row("Selected locked ML model", "Signature_score_ElasticNet", "Signature-score elastic-net (primary penalized-linear)", "Elastic-net (alpha=0.75) on 7 signed reference signature scores", NA, NA, en_ext$score, en_ext$standard_sample_id)

tiered_df <- do.call(rbind, tier_rows)
hit_svm <- canon_fc[canon_fc$task == "primary_ATB_vs_OD" & canon_fc$selected_role == "best_performance", , drop = FALSE]
hit_en  <- canon_fc[canon_fc$task == "primary_ATB_vs_OD" & canon_fc$selected_role == "best_sparse", , drop = FALSE]
hit_ens <- canon_pd[canon_pd$task == "primary_ATB_vs_OD" & canon_pd$model_a_layer == "final_best_performance" & canon_pd$model_b %in% c("mean_top10_published_signatures", "mean_top10_reference_signatures", "mean_7_signed_reference_signatures"), , drop = FALSE]
if (nrow(hit_svm) >= 1L) {
  ix <- which(tiered_df$comparator_id == "Signature_score_SVM")
  tiered_df$ci_6fam_low[ix]  <- as.numeric(hit_svm$AUROC_ci_low[1])
  tiered_df$ci_6fam_high[ix] <- as.numeric(hit_svm$AUROC_ci_high[1])
}
if (nrow(hit_en) >= 1L) {
  ix <- which(tiered_df$comparator_id == "Signature_score_ElasticNet")
  tiered_df$ci_6fam_low[ix]  <- as.numeric(hit_en$AUROC_ci_low[1])
  tiered_df$ci_6fam_high[ix] <- as.numeric(hit_en$AUROC_ci_high[1])
}
if (nrow(hit_ens) >= 1L) {
  ix <- which(tiered_df$comparator_id == "mean_7_signed_signatures")
  tiered_df$delta_ci_6fam_low[ix]  <- as.numeric(hit_ens$delta_AUROC_ci_low[1])
  tiered_df$delta_ci_6fam_high[ix] <- as.numeric(hit_ens$delta_AUROC_ci_high[1])
}
tiered_df <- tiered_df[order(match(tiered_df$tier, c(
  "Selected locked ML model",
  "Tier 1: Published fixed formula",
  "Tier 2a: Signed gene-set (>=60% coverage)",
  "Tier 2b: Unsigned exploratory gene-set (>=60% coverage)",
  "Tier 3: 7-signature signed ensemble"
)), -tiered_df$AUROC), ]
fwrite_tsv(tiered_df, file.path(tiered_dir, "tiered_primary_benchmark.tsv"))

# Low-coverage (<60%) excluded signatures table (transparent sensitivity disclosure)
low_cov <- cov_pri[cov_pri$gene_coverage < 0.60, ]
low_rows <- list()
for (i in seq_len(nrow(low_cov))) {
  rc <- low_cov[i, ]
  sg <- rc$signature_id
  d <- sig_scores[sig_scores$task == "primary_ATB_vs_OD" & sig_scores$signature_id == sg & sig_scores$cohort_family %in% ext_fams, ]
  r <- eval_comparator_row("Excluded (<60% gene coverage)", sg, sg, rc$scoring_method, rc$genes_mapped_n, rc$original_gene_n, d$score, d$standard_sample_id)
  r$exclusion_reason <- sprintf("Gene coverage %.1f%% (%d/%d) below prespecified 60%% threshold.", 100 * rc$gene_coverage, rc$genes_mapped_n, rc$original_gene_n)
  low_rows[[length(low_rows) + 1L]] <- r
}
fwrite_tsv(do.call(rbind, low_rows), file.path(tiered_dir, "low_coverage_excluded_signatures.tsv"))

# Formula reproducibility audit table
audit_df <- data.frame(
  signature_id = c("Sweeney_OD_3", "Gliddon_OD_4", "Gliddon_OD_3", "Hoang_OD_3", "Zak_RISK_16", "Darboe_RISK_11", "Tabone_OD_11", "PennNich_RISK_6", "Kaforou_OD_53", "Kaforou_OD_44", "Kaforou_27", "Anderson_OD_51", "Anderson_42", "Chen_HIV_4", "Natarajan_7"),
  benchmark_tier = c("Tier 1 (exact formula) & Tier 2a (gene-set)", "Tier 1 (exact formula)", "Tier 1 (exact formula; TB vs LTBI context)", "Excluded (<60% coverage: 1/3 gene)", "Tier 2b (unsigned gene-set)", "Tier 2b (unsigned gene-set)", "Tier 2b (unsigned gene-set)", "Tier 2b (unsigned gene-set)", "Tier 2a (signed gene-set)", "Tier 2a (signed gene-set)", "Tier 2a (signed gene-set)", "Tier 2a (signed gene-set)", "Tier 2a (signed gene-set)", "Tier 2b (unsigned gene-set)", "Tier 2a (signed gene-set)"),
  exact_formula_available = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
  reproducibility_note = c(
    "Exact arithmetic (GBP5 + DUSP3)/2 - KLF2 verified in Sweeney 2016 / Warsinske 2019 / Turner 2020; evaluable on 5 external families (n=746; KLF2 absent in GSEBruno).",
    "Exact arithmetic GBP6 + PRDM1 - TMCC1 - ARG1 verified in Gliddon 2021 / Turner 2020; evaluable on 5 external families (n=746; GBP6 and TMCC1 absent in GSEBruno).",
    "Exact arithmetic FCGR1A + C1QB - ZNF296 verified in Gliddon 2021 / Turner 2020; developed for TB vs LTBI (contextual comparator; n=827, 6 families).",
    "Original Hoang 2021 appendix retrains LDA across splits without a frozen coefficient vector; furthermore only 1/3 genes (GBP5) mapped in task universe (33.3% < 60% threshold), so excluded from primary comparison.",
    "Original score is an ensemble of 16 junction-level splice-variant qPCR/RNA-seq pairwise ratios (not reproducible from gene-level microarray/RNA-seq summaries); 15/16 genes mapped as gene-set approximation.",
    "Original RISK11 uses qPCR pairwise transcript ratios/SVM scoring not directly transferable to gene-level microarray matrices; 11/11 genes mapped as gene-set approximation.",
    "Original Tabone 2021 model relies on RNA-seq-trained classifier without a platform-agnostic frozen arithmetic formula; 10/11 genes mapped as gene-set approximation.",
    "Original RISK6 uses geometric mean of 9 qPCR pairwise ratios across 6 genes; only 4/6 genes mapped in curated gene universe, precluding exact ratio reproduction.",
    "Original Kaforou 2013 uses Disease Risk Score (sum up - sum down on platform-specific probes); approximated by signed mean-rank across 35/50 mapped genes.",
    "Original Kaforou 2013 DRS on platform-specific probes; approximated by signed mean-rank across 27/40 mapped genes.",
    "Original Kaforou 2013 DRS (TB vs LTBI); approximated by signed mean-rank across 21/25 mapped genes.",
    "Original Anderson 2014 DRS on pediatric cohorts (discovery overlap with GSE39940 excluded in primary overlap-free benchmark; GSE39939 was the independent Kenyan validation site); approximated by signed mean-rank across 32/49 mapped genes.",
    "Original Anderson 2014 DRS; approximated by signed mean-rank across 26/41 mapped genes.",
    "Registry provides unsigned 4-gene list without frozen cross-platform coefficients; 3/4 genes mapped.",
    "Registry provides signed 7-gene list without frozen coefficients; 6/7 genes mapped."
  ),
  stringsAsFactors = FALSE
)
fwrite_tsv(audit_df, file.path(tiered_dir, "formula_reproducibility_audit.tsv"))

# ===========================================================================
# SECTION 3: MIXED-PHENOTYPE-ONLY DEVELOPMENT EXPLORATORY REFIT (3 DEV FAMILIES)
# ===========================================================================
message("Running Section 3: mixed-phenotype-only development (3 families, n=594) exploratory refit...")
mixed_dir <- file.path(out_root, "03_mixed_family_exploratory")

xdf <- fread_df("03_data_curated/02_task_matrices/primary_ATB_vs_OD/X_raw_gene_by_sample.tsv.gz")
X_pri <- as.matrix(xdf[, setdiff(names(xdf), "gene"), drop = FALSE])
rownames(X_pri) <- xdf$gene
storage.mode(X_pri) <- "numeric"

# Build all_sig_mat identical to script 08
s_pref <- sig_scores[sig_scores$task == "primary_ATB_vs_OD" & sig_scores$scoring_method == "signed_mean_rank" & sig_scores$signature_id %in% top7 & sig_scores$standard_sample_id %in% meta_pri$standard_sample_id, ]
s_wide <- data.table::dcast(data.table::as.data.table(s_pref), standard_sample_id ~ signature_id, value.var = "score")
rn <- s_wide$standard_sample_id
mat <- as.matrix(s_wide[, -1, with = FALSE])
storage.mode(mat) <- "numeric"
colnames(mat) <- paste0("sig__", colnames(mat))
all_sig_mat <- matrix(NA_real_, nrow = nrow(meta_pri), ncol = ncol(mat), dimnames = list(meta_pri$standard_sample_id, colnames(mat)))
all_sig_mat[match(rn, meta_pri$standard_sample_id), ] <- mat

mixed_dev_fams <- c("FAM_GSE42825_42832_related", "GSE34608", "GSE37250")
dev_meta_all <- meta_pri[meta_pri$cohort_family %in% dev_fams, , drop = FALSE]
dev_meta_mix <- meta_pri[meta_pri$cohort_family %in% mixed_dev_fams, , drop = FALSE]
ext_meta <- meta_pri[meta_pri$cohort_family %in% ext_fams, , drop = FALSE]

td_all <- list(meta = meta_pri, X_raw = X_pri, dev_meta = dev_meta_all, ext_meta = ext_meta)
td_mix <- list(meta = meta_pri, X_raw = X_pri, dev_meta = dev_meta_mix, ext_meta = ext_meta)

combos <- data.frame(
  task = "primary_ATB_vs_OD",
  normalization = c("deployment_locked_training_scaler", "deployment_locked_training_scaler", "samplewise_rank_percentile", "samplewise_rank_percentile"),
  selector = c("published_signature_scores", "published_signature_scores", "stable_top100_plus_signature_scores", "stable_top100_plus_signature_scores"),
  classifier = c("svm_rbf", "elastic_net_075", "ridge_logistic", "random_forest"),
  selected_role = c("primary_best_performance", "primary_penalized_linear", "exploratory_gene_ridge", "exploratory_gene_rf"),
  display_name = c("Signature-score SVM", "Signature-score elastic-net", "Top-100 genes + signatures ridge", "Top-100 genes + signatures random forest"),
  stringsAsFactors = FALSE
)
combos$selector_classifier <- paste0(combos$selector, "+", combos$classifier)
combos$combination_id <- paste(combos$task, combos$normalization, combos$selector_classifier, sep = "__")

mixed_summary_rows <- list()
mixed_family_rows <- list()
mixed_loo_rows <- list()

for (i in seq_len(nrow(combos))) {
  cb <- combos[i, , drop = FALSE]
  for (regime in c("all_29_dev_families", "mixed_3_dev_families_only")) {
    td <- if (regime == "all_29_dev_families") td_all else td_mix
    res <- automl_final_external_evaluate_combination(td, cb, all_sig_mat, lock_hash, seed = 20260501L + i)
    res$strict_family <- strict_map(res$cohort_family)
    m <- compute_binary_metrics(res$true_label, res$score)
    cal <- calibration_summary(res$true_label, res$score)
    ece <- ece_10bin(res$true_label, res$score)
    ci6 <- fam_boot_ci(res, "cohort_family", "score", B = 1000L, seed = 20261214L)
    if (regime == "all_29_dev_families" && cb$selected_role %in% c("primary_best_performance", "primary_penalized_linear")) {
      rl_map <- if (cb$selected_role == "primary_best_performance") "best_performance" else "best_sparse"
      hit_fc <- canon_fc[canon_fc$task == "primary_ATB_vs_OD" & canon_fc$selected_role == rl_map, , drop = FALSE]
      if (nrow(hit_fc) >= 1L) {
        ci6["q025"] <- as.numeric(hit_fc$AUROC_ci_low[1])
        ci6["q975"] <- as.numeric(hit_fc$AUROC_ci_high[1])
      }
    }
    ci5 <- fam_boot_ci(res, "strict_family", "score", B = 1000L, seed = 20261214L)
    pd6 <- pair_decomp(res, "cohort_family", "score")
    fam <- summarize_per_study_metrics(res, "cohort_family")
    fam$training_regime <- regime
    fam$model_label <- cb$display_name
    fam$selector_classifier <- cb$selector_classifier
    mixed_family_rows[[length(mixed_family_rows) + 1L]] <- fam

    mixed_summary_rows[[length(mixed_summary_rows) + 1L]] <- data.frame(
      model_label = cb$display_name,
      selector_classifier = cb$selector_classifier,
      normalization = cb$normalization,
      training_regime = regime,
      train_n = nrow(td$dev_meta),
      train_families = length(unique(td$dev_meta$cohort_family)),
      train_ATB_prevalence = mean(td$dev_meta$task_label == "ATB"),
      ext_n = nrow(res),
      ext_AUROC = m$AUROC,
      ext_ci_6fam_low = ci6["q025"],
      ext_ci_6fam_high = ci6["q975"],
      ext_ci_5fam_low = ci5["q025"],
      ext_ci_5fam_high = ci5["q975"],
      ext_median_family_AUROC = stats::median(fam$AUROC, na.rm = TRUE),
      ext_within_pair_AUROC = pd6$within_AUROC,
      ext_cross_pair_AUROC = pd6$cross_AUROC,
      ext_AUPRC = m$AUPRC,
      ext_Brier = m$Brier,
      ext_ECE = ece,
      ext_calibration_intercept = cal$calibration_intercept,
      ext_calibration_slope = cal$calibration_slope,
      ext_sensitivity_050 = m$sensitivity,
      ext_specificity_050 = m$specificity,
      ext_GSE73408_specificity_050 = fam$specificity[fam$cohort_family == "GSE73408"],
      ext_GSE89403_specificity_050 = fam$specificity[fam$cohort_family == "GSE89403"],
      stringsAsFactors = FALSE
    )
  }

  # 3-mixed-family internal leave-one-mixed-family-out CV
  oof_list <- list()
  for (hf in mixed_dev_fams) {
    td_cv <- list(
      meta = meta_pri, X_raw = X_pri,
      dev_meta = dev_meta_mix[dev_meta_mix$cohort_family != hf, , drop = FALSE],
      ext_meta = dev_meta_mix[dev_meta_mix$cohort_family == hf, , drop = FALSE]
    )
    pr <- automl_final_external_evaluate_combination(td_cv, cb, all_sig_mat, lock_hash, seed = 20260501L + i)
    oof_list[[hf]] <- pr
    mf <- compute_binary_metrics(pr$true_label, pr$score)
    mixed_loo_rows[[length(mixed_loo_rows) + 1L]] <- data.frame(
      model_label = cb$display_name, selector_classifier = cb$selector_classifier,
      heldout_mixed_dev_family = hf, n = nrow(pr),
      n_ATB = sum(pr$true_label == "ATB"), n_OD = sum(pr$true_label != "ATB"),
      AUROC = mf$AUROC, AUPRC = mf$AUPRC, Brier = mf$Brier,
      sensitivity_050 = mf$sensitivity, specificity_050 = mf$specificity,
      stringsAsFactors = FALSE
    )
  }
  oof_all <- do.call(rbind, oof_list)
  mo <- compute_binary_metrics(oof_all$true_label, oof_all$score)
  mixed_loo_rows[[length(mixed_loo_rows) + 1L]] <- data.frame(
    model_label = cb$display_name, selector_classifier = cb$selector_classifier,
    heldout_mixed_dev_family = "POOLED_3_MIXED_DEV_OOF", n = nrow(oof_all),
    n_ATB = sum(oof_all$true_label == "ATB"), n_OD = sum(oof_all$true_label != "ATB"),
    AUROC = mo$AUROC, AUPRC = mo$AUPRC, Brier = mo$Brier,
    sensitivity_050 = mo$sensitivity, specificity_050 = mo$specificity,
    stringsAsFactors = FALSE
  )
}

mixed_summary_df <- do.call(rbind, mixed_summary_rows)
mixed_family_df <- do.call(rbind, mixed_family_rows)
mixed_loo_df <- do.call(rbind, mixed_loo_rows)
fwrite_tsv(mixed_summary_df, file.path(mixed_dir, "mixed_dev_vs_all_dev_external_comparison.tsv"))
fwrite_tsv(mixed_family_df, file.path(mixed_dir, "mixed_dev_external_per_family.tsv"))
fwrite_tsv(mixed_loo_df, file.path(mixed_dir, "mixed_dev_3family_loo_cv.tsv"))

# ===========================================================================
# SECTION 4: COMPLETE PER-FAMILY PHENOTYPE PREVALENCE TABLE (TABLE 1 & S1/S2)
# ===========================================================================
message("Running Section 4: per-family phenotype prevalence reconciliation...")
prev_dir <- file.path(out_root, "04_family_prevalence")

# Compute exact primary and expanded task-matrix ATB prevalence per family
pri_prev <- aggregate(task_label ~ cohort_family, data = meta_pri, FUN = function(x) c(n = length(x), atb = sum(x == "ATB"), od = sum(x != "ATB")))
pri_prev_df <- data.frame(
  cohort_family = pri_prev$cohort_family,
  primary_matrix_n = pri_prev$task_label[, "n"],
  primary_matrix_ATB = pri_prev$task_label[, "atb"],
  primary_matrix_OD = pri_prev$task_label[, "od"],
  primary_ATB_prevalence = pri_prev$task_label[, "atb"] / pri_prev$task_label[, "n"],
  stringsAsFactors = FALSE
)
exp_prev <- aggregate(task_label ~ cohort_family, data = meta_exp, FUN = function(x) c(n = length(x), atb = sum(x == "ATB"), nonatb = sum(x != "ATB")))
exp_prev_df <- data.frame(
  cohort_family = exp_prev$cohort_family,
  expanded_matrix_n = exp_prev$task_label[, "n"],
  expanded_matrix_ATB = exp_prev$task_label[, "atb"],
  expanded_matrix_nonATB = exp_prev$task_label[, "nonatb"],
  expanded_ATB_prevalence = exp_prev$task_label[, "atb"] / exp_prev$task_label[, "n"],
  stringsAsFactors = FALSE
)

t1_full <- merge(t1_rec, pri_prev_df, by = "cohort_family", all.x = TRUE, sort = FALSE)
t1_full <- merge(t1_full, exp_prev_df, by = "cohort_family", all.x = TRUE, sort = FALSE)
t1_full <- t1_full[order(t1_full$cohort_family), ]
t1_full$strict_cohort_family <- strict_map(t1_full$cohort_family)
fwrite_tsv(t1_full, file.path(prev_dir, "table1_family_prevalence_complete.tsv"))

message(sprintf("Sensitivity and tiered benchmark analyses completed in %.1fs. Outputs written to: %s", proc.time()[3] - t_start, out_root))
