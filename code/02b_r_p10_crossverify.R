#!/usr/bin/env Rscript
# ==============================================================================
# v3.2.1 Post-Arbitration Independent Statistical Cross-Verification (R 4.5.3)
# Article 56 (P10): Pan-Cancer FDA Companion Diagnostics & Liquid Biopsy ctDNA NGS
#
# Independently verifies from structured JSON/CSV inputs (zero dual hardcoding):
#   1. Matched same-cohort bridging anchor read from profound_p200016_table23_input.json:
#      exact Clopper-Pearson 95% CIs (111/139, 111/181, 111/245; CTA-negative NPA 178/194).
#   2. Exploratory cross-study binomial-logit GLMM (lme4::glmer with convergence &
#      singularity export and k < 3 exact binomial guard) across 43 verified strata
#      (corrected PMC6502955 plasma-only 43/80 & 18/18, PMC12163596 11/14, PMC12417970
#      74 unevaluable -> 286/402) + 6-cohort (and excl.-RET) QNS descriptive sensitivity.
#   3. All-64-eligible-PMA post-market oncology recall incidence & survival using
#      verified many-to-many US-PMA linkage (zero outcome-conditioned filtering!):
#      - PRIMARY: withdrawal-censored active exposure (580.86 PMA-years across all 64 PMAs,
#        censoring all 13 APWD PMAs at official FDA withdrawal dates)
#      - SENSITIVITY: administrative censoring (676.58 PMA-years), US-IVD-only records,
#        grouping P190014 (myChoice HRD NGS) with NGS, PMA-clustered robust Poisson CI,
#        and leave-one-PMA-out Andersen-Gill sensitivity (excl. P170019 / P160045).
#      - Exact supplement-date-split Andersen-Gill Cox (0 unmodeled mid-interval supps!)
#      - Fine-Gray competing risks (explicit convergence verification).
#   4. Exact Fisher software calibration (both FDA structured 5/18 and Rule Engine A 11/18)
#      and descriptive MAUDE density vs nationwide FDA IVD baseline (incl. 3-code PQP+OWD+PZM).
#   5. Algorithmic inter-rule concordance (Cohen's kappa between Engine A and Engine B).
# ==============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(lme4)
  library(survival)
  library(cmprsk)
})

args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else file.path("..", "03_results")
ver_dir <- if (length(args) >= 2) args[2] else file.path("..", "06_verification")

inv_logit <- function(x) 1 / (1 + exp(-x))

cohen_kappa <- function(a, b) {
  lvls <- union(unique(as.character(a)), unique(as.character(b)))
  tab <- table(factor(as.character(a), levels = lvls), factor(as.character(b), levels = lvls))
  n <- sum(tab)
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / (n^2)
  k <- if (abs(1 - pe) < 1e-12) 1.0 else (po - pe) / (1 - pe)
  se <- sqrt(max(1e-12, po * (1 - po) / (n * (1 - pe)^2)))
  list(
    n = n, n_agree = sum(diag(tab)), po = po, pe = pe, kappa = k,
    ci_low = max(-1.0, k - 1.96 * se), ci_high = min(1.0, k + 1.96 * se)
  )
}

garwood_ci <- function(k, denom = 1.0) {
  lo <- if (k == 0) 0.0 else 0.5 * qchisq(0.025, 2 * k) / denom
  hi <- 0.5 * qchisq(0.975, 2 * (k + 1)) / denom
  c(est = k / denom, ci_low = lo, ci_high = hi)
}

clopper_pearson_r <- function(k, n) {
  bt <- binom.test(as.integer(k), as.integer(n))
  list(
    k = as.integer(k), n = as.integer(n), pct = (k / n) * 100.0,
    ci_low_pct = as.numeric(bt$conf.int[1]) * 100.0,
    ci_high_pct = as.numeric(bt$conf.int[2]) * 100.0
  )
}

# PMA-clustered robust sandwich variance for Poisson log-rate model: count ~ grp + offset(log(py))
poisson_cluster_robust <- function(count_vec, py_vec, grp_vec) {
  df_p <- data.frame(y = as.numeric(count_vec), py = pmax(1e-6, as.numeric(py_vec)), g = as.numeric(grp_vec))
  fit <- glm(y ~ g + offset(log(py)), family = poisson(link = "log"), data = df_p)
  mu <- fitted(fit)
  X <- model.matrix(fit)
  resid_score <- X * (df_p$y - mu)
  # Each row is 1 PMA cluster
  bread <- solve(t(X) %*% (X * mu))
  meat <- t(resid_score) %*% resid_score
  n_c <- nrow(df_p)
  vcov_rob <- (n_c / (n_c - 2)) * bread %*% meat %*% bread
  b <- as.numeric(coef(fit)["g"])
  se_rob <- sqrt(as.numeric(vcov_rob["g", "g"]))
  z <- b / se_rob
  p_rob <- 2 * pnorm(-abs(z))
  list(
    irr = exp(b),
    ci_low_robust = exp(b - 1.96 * se_rob),
    ci_high_robust = exp(b + 1.96 * se_rob),
    p_robust = as.numeric(p_rob)
  )
}

fit_glmer_prop <- function(sub_df, succ_col, tot_col, grp_col = "pmcid") {
  sub_df <- sub_df[!is.na(sub_df[[succ_col]]) & !is.na(sub_df[[tot_col]]) & sub_df[[tot_col]] > 0, ]
  k <- nrow(sub_df)
  if (k == 0) return(list(k = 0))
  succ <- as.integer(sub_df[[succ_col]])
  fail <- as.integer(sub_df[[tot_col]] - sub_df[[succ_col]])
  raw_p <- sum(succ) / sum(sub_df[[tot_col]])
  n_grp <- length(unique(sub_df[[grp_col]]))
  if (k < 3 || n_grp < 2 || sum(fail) == 0 || sum(succ) == 0) {
    bt <- binom.test(sum(succ), sum(sub_df[[tot_col]]))
    return(list(
      k = k, n_succ = sum(succ), n_tot = sum(sub_df[[tot_col]]),
      raw_pct = raw_p * 100, pooled_pct = raw_p * 100,
      ci_low_pct = as.numeric(bt$conf.int[1]) * 100,
      ci_high_pct = as.numeric(bt$conf.int[2]) * 100,
      singular = FALSE, converged = TRUE,
      method = if (k < 3) "exact_binomial_k_lt_3" else "exact_binomial"
    ))
  }
  df_m <- data.frame(succ = succ, fail = fail, grp = factor(sub_df[[grp_col]]), row_id = factor(seq_len(k)))
  fit <- NULL
  used_method <- "lme4_glmer_logit_crossed"
  if (n_grp >= 3) {
    cand <- tryCatch(
      glmer(cbind(succ, fail) ~ 1 + (1 | grp) + (1 | row_id),
            data = df_m, family = binomial(link = "logit"),
            control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 50000))),
      error = function(e) NULL
    )
    if (!is.null(cand) && !isSingular(cand, tol = 1e-4) && is.null(cand@optinfo$conv$lme4$messages)) {
      fit <- cand
    }
  }
  if (is.null(fit)) {
    used_method <- "lme4_glmer_logit_single_re"
    cand1 <- tryCatch(
      glmer(cbind(succ, fail) ~ 1 + (1 | row_id),
            data = df_m, family = binomial(link = "logit"),
            control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 50000))),
      error = function(e) NULL
    )
    if (!is.null(cand1) && !isSingular(cand1, tol = 1e-4) && is.null(cand1@optinfo$conv$lme4$messages)) {
      fit <- cand1
    }
  }
  if (is.null(fit)) {
    bt <- binom.test(sum(succ), sum(sub_df[[tot_col]]))
    return(list(
      k = k, n_succ = sum(succ), n_tot = sum(sub_df[[tot_col]]),
      raw_pct = raw_p * 100, pooled_pct = raw_p * 100,
      ci_low_pct = as.numeric(bt$conf.int[1]) * 100,
      ci_high_pct = as.numeric(bt$conf.int[2]) * 100,
      singular = FALSE, converged = TRUE, method = "exact_binomial_fallback"
    ))
  }
  b <- as.numeric(fixef(fit)[1])
  se <- as.numeric(sqrt(vcov(fit)[1, 1]))
  list(
    k = k, n_succ = sum(succ), n_tot = sum(sub_df[[tot_col]]),
    raw_pct = raw_p * 100, logit_est = b, logit_se = se,
    pooled_pct = inv_logit(b) * 100,
    ci_low_pct = inv_logit(b - 1.96 * se) * 100,
    ci_high_pct = inv_logit(b + 1.96 * se) * 100,
    singular = isSingular(fit, tol = 1e-4),
    converged = is.null(fit@optinfo$conv$lme4$messages),
    method = used_method
  )
}

out <- list()

# ------------------------------------------------------------------------------
# 0. MATCHED BRIDGING ANCHOR: Read from profound_p200016_table23_input.json
# ------------------------------------------------------------------------------
pf_in <- fromJSON(file.path(res_dir, "profound_p200016_table23_input.json"))
out$profound_p200016_table23 <- list(
  evaluable_ppa = clopper_pearson_r(pf_in$cohort_a_f1lcdx_positive, pf_in$cohort_a_plasma_evaluable),
  tested_ppa = clopper_pearson_r(pf_in$cohort_a_f1lcdx_positive, pf_in$cohort_a_plasma_tested),
  itt_tissue_pos_ppa = clopper_pearson_r(pf_in$cohort_a_f1lcdx_positive, pf_in$cohort_a_tissue_positive_itt),
  evaluable_npa = clopper_pearson_r(pf_in$cta_negative_f1lcdx_negative, pf_in$cta_negative_plasma_evaluable),
  tested_of_itt = clopper_pearson_r(pf_in$cohort_a_plasma_tested, pf_in$cohort_a_tissue_positive_itt),
  evaluable_of_tested = clopper_pearson_r(pf_in$cohort_a_plasma_evaluable, pf_in$cohort_a_plasma_tested),
  test_failure_of_tested = clopper_pearson_r(pf_in$cohort_a_plasma_test_failed, pf_in$cohort_a_plasma_tested)
)

# ------------------------------------------------------------------------------
# 1. TIER 1: Exploratory Cross-Study Binomial Logit GLMM Concordance Synthesis
# ------------------------------------------------------------------------------
conc <- read.csv(file.path(res_dir, "p10_concordance_table.csv"), stringsAsFactors = FALSE)
conc$is_plasma <- ifelse(conc$specimen_type == "Plasma_ctDNA", 1L, 0L)
conc$row_id <- factor(seq_len(nrow(conc)))
conc$study_f <- factor(conc$pmcid)

conc_gen <- conc[conc$platform_class != "IHC_PDL1", ]
conc_gen$row_id <- factor(seq_len(nrow(conc_gen)))
conc_gen$study_f <- factor(conc_gen$pmcid)

m_ppa_spec <- glmer(
  cbind(tp, fn) ~ is_plasma + (1 | study_f) + (1 | row_id),
  data = conc_gen, family = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
)
s_ppa <- summary(m_ppa_spec)$coefficients
b_int <- s_ppa["(Intercept)", "Estimate"]
b_pl  <- s_ppa["is_plasma", "Estimate"]
se_pl <- s_ppa["is_plasma", "Std. Error"]
p_pl  <- s_ppa["is_plasma", "Pr(>|z|)"]

m_ppa_null <- glmer(
  cbind(tp, fn) ~ 1 + (1 | study_f) + (1 | row_id),
  data = conc_gen, family = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
)
lrt_p <- as.numeric(anova(m_ppa_null, m_ppa_spec)$`Pr(>Chisq)`[2])

conc_npa <- conc_gen[!is.na(conc_gen$tn) & !is.na(conc_gen$fp) & (conc_gen$tn + conc_gen$fp) > 0, ]
conc_npa$row_id <- factor(seq_len(nrow(conc_npa)))
conc_npa$study_f <- factor(conc_npa$pmcid)
m_npa_spec <- glmer(
  cbind(tn, fp) ~ is_plasma + (1 | study_f) + (1 | row_id),
  data = conc_npa, family = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
)
s_npa <- summary(m_npa_spec)$coefficients

conc_gen$vc_f <- relevel(factor(conc_gen$variant_class), ref = "SNV")
m_vc <- glmer(
  cbind(tp, fn) ~ vc_f + is_plasma + (1 | study_f) + (1 | row_id),
  data = conc_gen, family = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
)
s_vc <- summary(m_vc)$coefficients
vc_coefs <- list()
for (rn in rownames(s_vc)) {
  if (rn == "(Intercept)") next
  est <- s_vc[rn, "Estimate"]
  se  <- s_vc[rn, "Std. Error"]
  vc_coefs[[rn]] <- list(
    log_or = est, se = se, or = exp(est),
    ci_low = exp(est - 1.96 * se), ci_high = exp(est + 1.96 * se),
    p = s_vc[rn, "Pr(>|z|)"]
  )
}

conc_gen$n_pos <- conc_gen$tp + conc_gen$fn
conc_gen$n_neg <- conc_gen$tn + conc_gen$fp
conc$n_pos <- conc$tp + conc$fn
conc$n_neg <- conc$tn + conc$fp

by_specimen <- list()
for (sp in c("FFPE_Tissue", "Plasma_ctDNA")) {
  sub <- conc_gen[conc_gen$specimen_type == sp, ]
  by_specimen[[sp]] <- list(
    ppa = fit_glmer_prop(sub, "tp", "n_pos", "pmcid"),
    npa = fit_glmer_prop(sub, "tn", "n_neg", "pmcid")
  )
}

by_platform <- list()
for (pl in unique(conc$platform_class)) {
  sub <- conc[conc$platform_class == pl, ]
  by_platform[[pl]] <- list(
    ppa = fit_glmer_prop(sub, "tp", "n_pos", "pmcid"),
    npa = fit_glmer_prop(sub, "tn", "n_neg", "pmcid")
  )
}

by_variant <- list()
for (vc in unique(conc_gen$variant_class)) {
  sub <- conc_gen[conc_gen$variant_class == vc, ]
  by_variant[[vc]] <- list(
    ppa = fit_glmer_prop(sub, "tp", "n_pos", "pmcid"),
    npa = fit_glmer_prop(sub, "tn", "n_neg", "pmcid")
  )
}

# Descriptive QNS / Unevaluable Sensitivity (6 cohorts incl. BEACON + sensitivity excl. RET)
conc_itt <- read.csv(file.path(res_dir, "p10_qns_itt_pairs.csv"), stringsAsFactors = FALSE)
conc_itt_noret <- conc_itt[conc_itt$pmcid != "PMC13212050", ]
itt_summary <- list(
  k_strata = nrow(conc_itt),
  pp_pooled = fit_glmer_prop(conc_itt, "tp", "n_pos", "pmcid"),
  itt_pooled = fit_glmer_prop(conc_itt, "tp", "itt_pos_denom", "pmcid"),
  excl_ret_k = nrow(conc_itt_noret),
  excl_ret_pp = fit_glmer_prop(conc_itt_noret, "tp", "n_pos", "pmcid"),
  excl_ret_itt = fit_glmer_prop(conc_itt_noret, "tp", "itt_pos_denom", "pmcid")
)

# Study-level aggregated sensitivity (1 observation per study x specimen matrix across 17 genomic studies)
st_agg <- aggregate(cbind(tp, fn) ~ pmcid + is_plasma, data = conc_gen, FUN = sum)
st_agg$row_id <- factor(seq_len(nrow(st_agg)))
m_st_agg <- glmer(
  cbind(tp, fn) ~ is_plasma + (1 | row_id),
  data = st_agg, family = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
)
s_st <- summary(m_st_agg)$coefficients
b0_st <- s_st["(Intercept)", "Estimate"]
b1_st <- s_st["is_plasma", "Estimate"]
se1_st <- s_st["is_plasma", "Std. Error"]

out$tier1_glmm <- list(
  n_total_strata = nrow(conc),
  n_genomic_strata = nrow(conc_gen),
  n_strata_with_npa = sum(!is.na(conc$tn) & !is.na(conc$fp) & (conc$tn + conc$fp) > 0),
  exploratory_plasma_vs_tissue_ppa = list(
    log_or = b_pl, se = se_pl, or = exp(b_pl),
    ci_low = exp(b_pl - 1.96 * se_pl), ci_high = exp(b_pl + 1.96 * se_pl),
    wald_p = p_pl, lrt_p = lrt_p,
    tissue_pred_pct = inv_logit(b_int) * 100,
    plasma_pred_pct = inv_logit(b_int + b_pl) * 100,
    delta_ppa_pp = (inv_logit(b_int + b_pl) - inv_logit(b_int)) * 100,
    singular = isSingular(m_ppa_spec, tol = 1e-4),
    converged = is.null(m_ppa_spec@optinfo$conv$lme4$messages)
  ),
  study_level_aggregated_sensitivity = list(
    n_study_matrix_units = nrow(st_agg),
    n_unique_genomic_studies = length(unique(st_agg$pmcid)),
    tissue_pred_pct = inv_logit(b0_st) * 100,
    plasma_pred_pct = inv_logit(b0_st + b1_st) * 100,
    or = exp(b1_st),
    ci_low = exp(b1_st - 1.96 * se1_st),
    ci_high = exp(b1_st + 1.96 * se1_st),
    p = as.numeric(s_st["is_plasma", "Pr(>|z|)"]),
    singular = isSingular(m_st_agg, tol = 1e-4),
    converged = is.null(m_st_agg@optinfo$conv$lme4$messages)
  ),
  exploratory_plasma_vs_tissue_npa = list(
    log_or = s_npa["is_plasma", "Estimate"],
    or = exp(s_npa["is_plasma", "Estimate"]),
    p = s_npa["is_plasma", "Pr(>|z|)"],
    singular = isSingular(m_npa_spec, tol = 1e-4),
    converged = is.null(m_npa_spec@optinfo$conv$lme4$messages)
  ),
  variant_complexity_glmm = vc_coefs,
  by_specimen = by_specimen,
  by_platform = by_platform,
  by_variant = by_variant,
  itt_qns_attrition = itt_summary
)

# ------------------------------------------------------------------------------
# 2. TIER 2: ALL-64-ELIGIBLE-PMA Recall Incidence & Survival
#    Verified many-to-many US-PMA linkage + Withdrawal-censored PRIMARY (580.86 py)
#    + Administrative-censored (676.58 py) & leave-one-PMA-out sensitivities!
# ------------------------------------------------------------------------------
ag <- read.csv(file.path(res_dir, "p10_recall_survival_ag.csv"), stringsAsFactors = FALSE)
fe <- read.csv(file.path(res_dir, "p10_recall_first_event.csv"), stringsAsFactors = FALSE)

extract_cox <- function(fit) {
  cs <- summary(fit)$coefficients
  ci <- summary(fit)$conf.int
  res <- list()
  for (rn in rownames(cs)) {
    pcol <- if ("Pr(>|z|)" %in% colnames(cs)) "Pr(>|z|)" else ncol(cs)
    res[[rn]] <- list(
      hr = as.numeric(ci[rn, "exp(coef)"]),
      ci_low = as.numeric(ci[rn, "lower .95"]),
      ci_high = as.numeric(ci[rn, "upper .95"]),
      p = as.numeric(cs[rn, pcol])
    )
  }
  res
}

extract_crr <- function(fit) {
  if (is.null(fit)) return(list(ok = FALSE, converged = FALSE))
  s <- summary(fit)
  b <- as.numeric(fit$coef[1])
  se <- as.numeric(sqrt(fit$var[1, 1]))
  list(
    ok = isTRUE(fit$converged),
    converged = isTRUE(fit$converged),
    shr = exp(b),
    ci_low = exp(b - 1.96 * se),
    ci_high = exp(b + 1.96 * se),
    p = as.numeric(s$coef[1, "p-value"])
  )
}

# Primary Andersen-Gill on ALL 64 PMAs (withdrawal-censored, exact supplement-date splitting!)
ag_m1 <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp, data = ag, cluster = pma_number)
ag_m2 <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag, cluster = pma_number)

# Sensitivity: attained PMA age scale (delayed entry at Jan 1, 2003 for pre-2003 PMAs)
ag_age <- coxph(Surv(age_tstart, age_tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag, cluster = pma_number)

# Leave-one-PMA-out flagship sensitivities
ag_no_f1 <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag[ag$pma_number != "P170019", ], cluster = pma_number)
ag_no_odx <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag[ag$pma_number != "P160045", ], cluster = pma_number)

# First-recall KM / Cox / Fine-Gray across ALL 64 PMAs (withdrawal-censored)
lr_fit <- survdiff(Surv(time_years_active, event_any) ~ is_pqp, data = fe)
lr_p <- 1 - pchisq(lr_fit$chisq, df = 1)
cox_fe <- coxph(Surv(time_years_active, event_any) ~ is_pqp, data = fe)

ci_fg <- cuminc(ftime = fe$time_years_active, fstatus = fe$status_cr, group = fe$is_pqp)
cov_mat <- model.matrix(~ is_pqp, data = fe)[, -1, drop = FALSE]
fg_cause1 <- tryCatch(crr(ftime = fe$time_years_active, fstatus = fe$status_cr, cov1 = cov_mat, failcode = 1), error = function(e) NULL)
fg_cause2 <- tryCatch(crr(ftime = fe$time_years_active, fstatus = fe$status_cr, cov1 = cov_mat, failcode = 2), error = function(e) NULL)

# Exposure sums: PRIMARY withdrawal-censored active PY vs Administrative censoring PY
py_pqp_act <- sum(fe$active_py[fe$is_pqp == 1])
py_non_act <- sum(fe$active_py[fe$is_pqp == 0])
py_tot_act <- py_pqp_act + py_non_act

py_pqp_adm <- sum(fe$admin_py[fe$is_pqp == 1])
py_non_adm <- sum(fe$admin_py[fe$is_pqp == 0])
py_tot_adm <- py_pqp_adm + py_non_adm

# Exact verified US-PMA-linked counts (many-to-many PMA-event pairs & PMA-record links)
ev_pqp_uniq <- sum(fe$n_unique_recall_events[fe$is_pqp == 1])
ev_non_uniq <- sum(fe$n_unique_recall_events[fe$is_pqp == 0])
ev_pqp_rec <- sum(fe$n_recalls_linked[fe$is_pqp == 1])
ev_non_rec <- sum(fe$n_recalls_linked[fe$is_pqp == 0])
ev_pqp_usivd <- sum(fe$n_us_ivd_linked[fe$is_pqp == 1])
ev_non_usivd <- sum(fe$n_us_ivd_linked[fe$is_pqp == 0])

# Primary IRRs (withdrawal-censored active PMA-years across ALL 64 eligible PMAs)
pt_act_uniq <- poisson.test(c(ev_pqp_uniq, ev_non_uniq), T = c(py_pqp_act, py_non_act))
pt_act_rec <- poisson.test(c(ev_pqp_rec, ev_non_rec), T = c(py_pqp_act, py_non_act))
pt_act_usivd <- poisson.test(c(ev_pqp_usivd, ev_non_usivd), T = c(py_pqp_act, py_non_act))
# Administrative censoring sensitivity (676.58 py)
pt_adm_uniq <- poisson.test(c(ev_pqp_uniq, ev_non_uniq), T = c(py_pqp_adm, py_non_adm))
pt_adm_rec <- poisson.test(c(ev_pqp_rec, ev_non_rec), T = c(py_pqp_adm, py_non_adm))

# Sensitivity grouping P190014 (myChoice HRD NGS under PJG) with NGS
fe$is_any_ngs <- ifelse(fe$is_pqp == 1 | fe$pma_number == "P190014", 1L, 0L)
py_ngs_act <- sum(fe$active_py[fe$is_any_ngs == 1])
py_nonngs_act <- sum(fe$active_py[fe$is_any_ngs == 0])
ev_ngs_uniq <- sum(fe$n_unique_recall_events[fe$is_any_ngs == 1])
ev_nonngs_uniq <- sum(fe$n_unique_recall_events[fe$is_any_ngs == 0])
pt_anyngs_uniq <- poisson.test(c(ev_ngs_uniq, ev_nonngs_uniq), T = c(py_ngs_act, py_nonngs_act))

# PMA-clustered robust sandwich Poisson CI
rob_uniq <- poisson_cluster_robust(fe$n_unique_recall_events, fe$active_py, fe$is_pqp)
rob_rec <- poisson_cluster_robust(fe$n_recalls_linked, fe$active_py, fe$is_pqp)

fmt_pt <- function(pt, k1, t1, k2, t2) {
  list(
    pqp_events = k1, pqp_py = t1,
    nonpqp_events = k2, nonpqp_py = t2,
    pqp_rate_per_100py = k1 / t1 * 100.0,
    nonpqp_rate_per_100py = k2 / t2 * 100.0,
    irr = as.numeric(pt$estimate),
    ci_low = as.numeric(pt$conf.int[1]),
    ci_high = as.numeric(pt$conf.int[2]),
    p = as.numeric(pt$p.value)
  )
}

out$tier2_all_eligible_pma_survival <- list(
  n_pmas_all_eligible = nrow(fe),
  n_pmas_pqp = sum(fe$is_pqp == 1),
  n_pmas_nonpqp = sum(fe$is_pqp == 0),
  n_pmas_withdrawn_apwd = sum(fe$is_withdrawn_apwd == 1),
  active_pma_years_total = py_tot_act,
  active_pma_years_pqp = py_pqp_act,
  active_pma_years_nonpqp = py_non_act,
  admin_pma_years_total = py_tot_adm,
  admin_pma_years_pqp = py_pqp_adm,
  admin_pma_years_nonpqp = py_non_adm,
  post_withdrawal_years_excluded = py_tot_adm - py_tot_act,
  linked_unique_pma_events_total = ev_pqp_uniq + ev_non_uniq,
  linked_recall_pma_records_total = ev_pqp_rec + ev_non_rec,
  linked_us_ivd_records_total = ev_pqp_usivd + ev_non_usivd,
  overall_active_unique_rate_per_100py = as.list(garwood_ci(ev_pqp_uniq + ev_non_uniq, py_tot_act / 100.0)),
  overall_active_record_rate_per_100py = as.list(garwood_ci(ev_pqp_rec + ev_non_rec, py_tot_act / 100.0)),
  pqp_active_unique_rate_garwood = as.list(garwood_ci(ev_pqp_uniq, py_pqp_act / 100.0)),
  nonpqp_active_unique_rate_garwood = as.list(garwood_ci(ev_non_uniq, py_non_act / 100.0)),
  pqp_active_record_rate_garwood = as.list(garwood_ci(ev_pqp_rec, py_pqp_act / 100.0)),
  nonpqp_active_record_rate_garwood = as.list(garwood_ci(ev_non_rec, py_non_act / 100.0)),
  exact_poisson_irr_active_unique_events = fmt_pt(pt_act_uniq, ev_pqp_uniq, py_pqp_act, ev_non_uniq, py_non_act),
  exact_poisson_irr_active_linked_records = fmt_pt(pt_act_rec, ev_pqp_rec, py_pqp_act, ev_non_rec, py_non_act),
  exact_poisson_irr_active_us_ivd_only = fmt_pt(pt_act_usivd, ev_pqp_usivd, py_pqp_act, ev_non_usivd, py_non_act),
  exact_poisson_irr_admin_unique_events = fmt_pt(pt_adm_uniq, ev_pqp_uniq, py_pqp_adm, ev_non_uniq, py_non_adm),
  exact_poisson_irr_admin_linked_records = fmt_pt(pt_adm_rec, ev_pqp_rec, py_pqp_adm, ev_non_rec, py_non_adm),
  exact_poisson_irr_active_any_ngs_incl_p190014 = fmt_pt(pt_anyngs_uniq, ev_ngs_uniq, py_ngs_act, ev_nonngs_uniq, py_nonngs_act),
  pma_clustered_robust_irr_unique_events = rob_uniq,
  pma_clustered_robust_irr_linked_records = rob_rec,
  ag_all64_unadjusted = extract_cox(ag_m1),
  ag_all64_td_adjusted = extract_cox(ag_m2),
  ag_all64_attained_age = extract_cox(ag_age),
  ag_leave_out_f1cdx = extract_cox(ag_no_f1),
  ag_leave_out_oncomine = extract_cox(ag_no_odx),
  first_recall_all64_cox = extract_cox(cox_fe),
  first_recall_all64_logrank_p = lr_p,
  fine_gray_all64_gray_cause1_p = as.numeric(ci_fg$Tests[1, "pv"]),
  fine_gray_all64_gray_cause2_p = as.numeric(ci_fg$Tests[2, "pv"]),
  fine_gray_all64_cause1_bioinf_analytical = extract_crr(fg_cause1),
  fine_gray_all64_cause2_reagent_labeling = extract_crr(fg_cause2)
)

# ------------------------------------------------------------------------------
# 3. TIER 3: Exact Fisher Software Calibration & Descriptive MAUDE Density
# ------------------------------------------------------------------------------
rec_adj <- read.csv(file.path(res_dir, "p10_recall_adjudication.csv"), stringsAsFactors = FALSE)
maude_adj <- read.csv(file.path(res_dir, "p10_maude_adjudication.csv"), stringsAsFactors = FALSE)
ivd_cal <- fromJSON(file.path(res_dir, "p10_ivd_baseline_inputs.json"))

pqp_sw_fda <- sum(rec_adj$product_code == "PQP" & rec_adj$fda_official_software == 1)
non_sw_fda <- sum(rec_adj$product_code != "PQP" & rec_adj$fda_official_software == 1)
pqp_tot <- sum(rec_adj$product_code == "PQP")
non_tot <- sum(rec_adj$product_code != "PQP")
ivd_sw_fda <- as.integer(ivd_cal$ivd_software_recalls)
ivd_tot <- as.integer(ivd_cal$ivd_total_recalls)

ft_sw_ivd <- fisher.test(matrix(c(pqp_sw_fda, pqp_tot - pqp_sw_fda, ivd_sw_fda, ivd_tot - ivd_sw_fda), nrow = 2))
ft_sw_ivd_disj <- fisher.test(matrix(c(pqp_sw_fda, pqp_tot - pqp_sw_fda, ivd_sw_fda - pqp_sw_fda, (ivd_tot - pqp_tot) - (ivd_sw_fda - pqp_sw_fda)), nrow = 2))
ft_sw_nonngs <- fisher.test(matrix(c(pqp_sw_fda, pqp_tot - pqp_sw_fda, non_sw_fda, non_tot - non_sw_fda), nrow = 2))

pqp_bio <- sum(rec_adj$product_code == "PQP" & rec_adj$is_bioinf_software == 1)
non_bio <- sum(rec_adj$product_code != "PQP" & rec_adj$is_bioinf_software == 1)
ft_bio_cdx <- fisher.test(matrix(c(pqp_bio, pqp_tot - pqp_bio, non_bio, non_tot - non_bio), nrow = 2))

rec_uniq <- rec_adj[!duplicated(rec_adj$res_event_number), ]
pqp_u_fda <- sum(rec_uniq$product_code == "PQP" & rec_uniq$fda_official_software == 1)
non_u_fda <- sum(rec_uniq$product_code != "PQP" & rec_uniq$fda_official_software == 1)
pqp_u_bio <- sum(rec_uniq$product_code == "PQP" & rec_uniq$is_bioinf_software == 1)
pqp_u_tot <- sum(rec_uniq$product_code == "PQP")
non_u_bio <- sum(rec_uniq$product_code != "PQP" & rec_uniq$is_bioinf_software == 1)
non_u_tot <- sum(rec_uniq$product_code != "PQP")
ft_sw_uniq <- fisher.test(matrix(c(pqp_u_fda, pqp_u_tot - pqp_u_fda, non_u_fda, non_u_tot - non_u_fda), nrow = 2))
ft_bio_uniq <- fisher.test(matrix(c(pqp_u_bio, pqp_u_tot - pqp_u_bio, non_u_bio, non_u_tot - non_u_bio), nrow = 2))

# Unique-event posting lag sensitivity (n=23 dated unique FDA events)
rec_lag <- rec_adj[!is.na(rec_adj$official_post_lag_days) & rec_adj$official_post_lag_days != "", ]
rec_lag$lag_num <- as.numeric(rec_lag$official_post_lag_days)
ev_lag <- aggregate(lag_num ~ res_event_number + product_code, data = rec_lag, FUN = function(x) x[1])
ev_lag_pqp <- ev_lag$lag_num[ev_lag$product_code == "PQP"]
ev_lag_non <- ev_lag$lag_num[ev_lag$product_code != "PQP"]
wt_lag_ev <- suppressWarnings(wilcox.test(ev_lag_pqp, ev_lag_non))
out$tier2_all_eligible_pma_survival$posting_lag_unique_events <- list(
  n_events = nrow(ev_lag),
  median_days = median(ev_lag$lag_num),
  iqr_low = as.numeric(quantile(ev_lag$lag_num, 0.25)),
  iqr_high = as.numeric(quantile(ev_lag$lag_num, 0.75)),
  max_days = max(ev_lag$lag_num),
  pqp_n = length(ev_lag_pqp),
  pqp_median_days = median(ev_lag_pqp),
  pqp_iqr_low = as.numeric(quantile(ev_lag_pqp, 0.25)),
  pqp_iqr_high = as.numeric(quantile(ev_lag_pqp, 0.75)),
  nonpqp_n = length(ev_lag_non),
  nonpqp_median_days = median(ev_lag_non),
  nonpqp_iqr_low = as.numeric(quantile(ev_lag_non, 0.25)),
  nonpqp_iqr_high = as.numeric(quantile(ev_lag_non, 0.75)),
  wilcox_p = as.numeric(wt_lag_ev$p.value)
)

ivd_maude <- as.numeric(ivd_cal$ivd_total_maude)
pt_bs_all <- poisson.test(c(nrow(maude_adj), round(ivd_maude)), T = c(nrow(rec_adj), ivd_tot))
pqp_maude <- sum(maude_adj$product_code == "PQP")
pqp_maude_excl_noise <- sum(maude_adj$product_code == "PQP" & maude_adj$rule_engine_a != "Non_CDx_or_Query_Noise")
all14_maude_excl_noise <- sum(maude_adj$rule_engine_a != "Non_CDx_or_Query_Noise")
pt_bs_pqp <- poisson.test(c(pqp_maude, round(ivd_maude)), T = c(pqp_tot, ivd_tot))

ngs3_maude <- sum(maude_adj$product_code %in% c("PQP", "OWD", "PZM"))
ngs3_rec <- sum(rec_adj$product_code %in% c("PQP", "OWD", "PZM"))
pt_bs_ngs3 <- poisson.test(c(ngs3_maude, round(ivd_maude)), T = c(ngs3_rec, ivd_tot))

out$tier3_calibration <- list(
  fisher_pqp_fda_software_vs_ivd = list(
    pqp_sw = pqp_sw_fda, pqp_n = pqp_tot, ivd_sw = ivd_sw_fda, ivd_n = ivd_tot,
    or = as.numeric(ft_sw_ivd$estimate), ci_low = as.numeric(ft_sw_ivd$conf.int[1]),
    ci_high = as.numeric(ft_sw_ivd$conf.int[2]), p = as.numeric(ft_sw_ivd$p.value)
  ),
  fisher_pqp_fda_software_vs_ivd_disjoint = list(
    pqp_sw = pqp_sw_fda, pqp_n = pqp_tot,
    ivd_nonpqp_sw = ivd_sw_fda - pqp_sw_fda, ivd_nonpqp_n = ivd_tot - pqp_tot,
    or = as.numeric(ft_sw_ivd_disj$estimate), ci_low = as.numeric(ft_sw_ivd_disj$conf.int[1]),
    ci_high = as.numeric(ft_sw_ivd_disj$conf.int[2]), p = as.numeric(ft_sw_ivd_disj$p.value)
  ),
  fisher_pqp_fda_software_vs_nonngs_oncology47 = list(
    pqp_sw = pqp_sw_fda, pqp_n = pqp_tot, non_sw = non_sw_fda, non_n = non_tot,
    p = as.numeric(ft_sw_nonngs$p.value)
  ),
  fisher_pqp_fda_software_vs_nonngs_unique35 = list(
    pqp_u_sw = pqp_u_fda, pqp_u_n = pqp_u_tot, non_u_sw = non_u_fda, non_u_n = non_u_tot,
    p = as.numeric(ft_sw_uniq$p.value)
  ),
  fisher_pqp_bioinf_vs_nonngs_oncology47 = list(
    pqp_bio = pqp_bio, pqp_n = pqp_tot, non_bio = non_bio, non_n = non_tot,
    p = as.numeric(ft_bio_cdx$p.value)
  ),
  fisher_pqp_bioinf_vs_nonngs_unique35 = list(
    pqp_u_bio = pqp_u_bio, pqp_u_n = pqp_u_tot, non_u_bio = non_u_bio, non_u_n = non_u_tot,
    p = as.numeric(ft_bio_uniq$p.value)
  ),
  maude_density_all14_vs_ivd = list(
    cdx_density = nrow(maude_adj) / nrow(rec_adj), ivd_density = ivd_maude / ivd_tot,
    fold_deficit = (ivd_maude / ivd_tot) / (nrow(maude_adj) / nrow(rec_adj)),
    rate_ratio = as.numeric(pt_bs_all$estimate), ci_low = as.numeric(pt_bs_all$conf.int[1]),
    ci_high = as.numeric(pt_bs_all$conf.int[2]), p = as.numeric(pt_bs_all$p.value)
  ),
  maude_density_pqp_vs_ivd = list(
    pqp_density = pqp_maude / pqp_tot, ivd_density = ivd_maude / ivd_tot,
    fold_deficit = (ivd_maude / ivd_tot) / (pqp_maude / pqp_tot),
    rate_ratio = as.numeric(pt_bs_pqp$estimate), ci_low = as.numeric(pt_bs_pqp$conf.int[1]),
    ci_high = as.numeric(pt_bs_pqp$conf.int[2]), p = as.numeric(pt_bs_pqp$p.value)
  ),
  maude_density_ngs3_vs_ivd = list(
    ngs3_maude = ngs3_maude, ngs3_recalls = ngs3_rec,
    ngs3_density = ngs3_maude / ngs3_rec, ivd_density = ivd_maude / ivd_tot,
    fold_deficit = (ivd_maude / ivd_tot) / (ngs3_maude / ngs3_rec),
    rate_ratio = as.numeric(pt_bs_ngs3$estimate), ci_low = as.numeric(pt_bs_ngs3$conf.int[1]),
    ci_high = as.numeric(pt_bs_ngs3$conf.int[2]), p = as.numeric(pt_bs_ngs3$p.value)
  ),
  garwood_cdx_all14_density = as.list(garwood_ci(nrow(maude_adj), nrow(rec_adj))),
  garwood_cdx_all14_density_excl_noise = as.list(garwood_ci(all14_maude_excl_noise, nrow(rec_adj))),
  garwood_pqp_density = as.list(garwood_ci(pqp_maude, pqp_tot)),
  garwood_pqp_density_excl_noise = as.list(garwood_ci(pqp_maude_excl_noise, pqp_tot))
)

# ------------------------------------------------------------------------------
# 4. Algorithmic Inter-Rule Agreement (Deterministic Rule Engine A vs Engine B)
# ------------------------------------------------------------------------------
out$algorithmic_rule_agreement <- list(
  recall_47_oncology = cohen_kappa(rec_adj$rule_engine_a, rec_adj$rule_engine_b),
  recall_35_unique_events = cohen_kappa(rec_uniq$rule_engine_a, rec_uniq$rule_engine_b),
  maude_247_reports = cohen_kappa(maude_adj$rule_engine_a, maude_adj$rule_engine_b)
)

write_json(out, file.path(res_dir, "r_crossverify_p10.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)
si <- capture.output(sessionInfo())
writeLines(si, file.path(ver_dir, "r_session_info.txt"))
cat("R 4.5.3 v3.2.1 post-arbitration cross-verification complete -> r_crossverify_p10.json\n")
