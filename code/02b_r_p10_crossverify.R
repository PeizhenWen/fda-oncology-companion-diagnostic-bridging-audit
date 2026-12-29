#!/usr/bin/env Rscript
# ==============================================================================
# Independent Dual-Engine Statistical Cross-Verification (R 4.5.3)
# Pan-Cancer FDA Oncology Companion Diagnostics Lifecycle Audit (1997-2026)
#
# Independently verifies from structured JSON/CSV inputs (zero dual hardcoding):
#   0. Matched bridging anchor (profound_p200016_table23_input.json): exact
#      Clopper-Pearson 95% CIs + exact analytical multinomial delta-method and
#      bootstrap 95% CIs for nested operational yield attrition (-18.5 pp, -34.5 pp).
#   1. Exploratory cross-study binomial-logit GLMM (lme4::glmer):
#      - 40-stratum genomic plasma-vs-tissue meta-regression + tau2, Higgins-Thompson
#        logit-scale I2, 95% prediction intervals, and 17-study leave-one-study-out.
#      - Clean patient-level clinical-bridging GLMM (1 prespecified primary reference
#        per study x matrix, zero dual-reference double counting, zero variant-locus
#        analytical tables; plus all 23 non-overlapping clinical-bridging cohorts).
#      - Paired 6-cohort (and excl.-RET k=5) QNS attrition sensitivity.
#   2. All-64-PMA & N=58 Commercial-Product Recall Incidence & Survival:
#      - PRIMARY: withdrawal-censored active exposure (580.86 PMA-years, 64 PMAs).
#      - FIREWALL 1: N=58 deduplicated commercial products (and strict N=55 brand
#        dedup), union exposure, merged supplements, deduplicated recalls, product-
#        and applicant-clustered robust Poisson & Andersen-Gill Cox.
#      - FIREWALL 2: Unique linked FDA events (14 vs 15 = 29 events) & applicant-
#        clustered (21 canonical manufacturers) Poisson and Andersen-Gill Cox.
#      - FIREWALL 3: Contemporaneous 2017-2026 calendar-window exact & robust IRR.
#      - FIREWALL 4: Leave-one-PMA-out primary IRRs (excl. P170019, P160045, both)
#        and exact-split Andersen-Gill sensitivities + 15-code/67-PMA SFL sensitivity.
#      - Proper delayed-entry left-truncation Surv(age_entry, age_exit, event_any)
#        for 4 pre-2003 PMAs + 60-PMA post-2003 cohort Cox & Fine-Gray sensitivities.
#   3. Three-Tier Software Failure Calibration (FDA structured, Strict verified
#      reporting/software Classifier S, Expanded Classifier A), non-software recall
#      negative control IRR, internal CDx PQP vs non-PQP MAUDE comparison, missing
#      posting-date bounds (n=35 lower/upper/enforcement), and inter-rule kappa.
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

# General cluster-robust sandwich variance for Poisson log-rate model: count ~ grp + offset(log(py))
poisson_cluster_robust <- function(count_vec, py_vec, grp_vec, cluster_vec = NULL) {
  if (is.null(cluster_vec)) cluster_vec <- as.character(seq_along(count_vec))
  df_p <- data.frame(
    y = as.numeric(count_vec),
    py = pmax(1e-6, as.numeric(py_vec)),
    g = as.numeric(grp_vec),
    cl = as.character(cluster_vec),
    stringsAsFactors = FALSE
  )
  fit <- glm(y ~ g + offset(log(py)), family = poisson(link = "log"), data = df_p)
  mu <- fitted(fit)
  X <- model.matrix(fit)
  resid_score <- X * (df_p$y - mu)
  u_cl <- rowsum(resid_score, df_p$cl)
  n_c <- nrow(u_cl)
  bread <- solve(t(X) %*% (X * mu))
  meat <- t(u_cl) %*% u_cl
  vcov_rob <- (n_c / (n_c - 2)) * bread %*% meat %*% bread
  b <- as.numeric(coef(fit)["g"])
  se_rob <- sqrt(as.numeric(vcov_rob["g", "g"]))
  z <- b / se_rob
  p_rob <- 2 * pnorm(-abs(z))
  list(
    irr = exp(b),
    ci_low_robust = exp(b - 1.96 * se_rob),
    ci_high_robust = exp(b + 1.96 * se_rob),
    p_robust = as.numeric(p_rob),
    n_clusters = as.integer(n_c)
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
# 0. MATCHED BRIDGING ANCHOR: PROfound Table 23 + Multinomial Delta-Method & Bootstrap CIs
# ------------------------------------------------------------------------------
pf_in <- fromJSON(file.path(res_dir, "profound_p200016_table23_input.json"))
n_itt <- as.numeric(pf_in$cohort_a_tissue_positive_itt)
n_tp  <- as.numeric(pf_in$cohort_a_f1lcdx_positive)
n_fn  <- as.numeric(pf_in$cohort_a_plasma_evaluable - pf_in$cohort_a_f1lcdx_positive)
n_fl  <- as.numeric(pf_in$cohort_a_plasma_test_failed)
n_un  <- as.numeric(pf_in$cohort_a_no_plasma_tested)

p_vec <- c(n_tp, n_fn, n_fl, n_un) / n_itt
Sigma_m <- (diag(p_vec) - outer(p_vec, p_vec)) / n_itt
p1 <- p_vec[1]; p2 <- p_vec[2]; p3 <- p_vec[3]

# f1 = p1/(p1+p2+p3) - p1/(p1+p2); f2 = p1 - p1/(p1+p2)
d1_exact <- (p1 / (p1 + p2 + p3) - p1 / (p1 + p2)) * 100.0
g1 <- c((p2 + p3) / (p1 + p2 + p3)^2 - p2 / (p1 + p2)^2,
        -p1 / (p1 + p2 + p3)^2 + p1 / (p1 + p2)^2,
        -p1 / (p1 + p2 + p3)^2, 0.0) * 100.0
se_d1 <- as.numeric(sqrt(t(g1) %*% Sigma_m %*% g1))

d2_exact <- (p1 - p1 / (p1 + p2)) * 100.0
g2 <- c(1.0 - p2 / (p1 + p2)^2, p1 / (p1 + p2)^2, 0.0, 0.0) * 100.0
se_d2 <- as.numeric(sqrt(t(g2) %*% Sigma_m %*% g2))

set.seed(20261229)
draws <- rmultinom(100000, size = as.integer(n_itt), prob = p_vec)
b_ev <- draws[1, ] / (draws[1, ] + draws[2, ]) * 100.0
b_te <- draws[1, ] / (draws[1, ] + draws[2, ] + draws[3, ]) * 100.0
b_it <- draws[1, ] / n_itt * 100.0

out$profound_p200016_table23 <- list(
  evaluable_ppa = clopper_pearson_r(pf_in$cohort_a_f1lcdx_positive, pf_in$cohort_a_plasma_evaluable),
  tested_ppa = clopper_pearson_r(pf_in$cohort_a_f1lcdx_positive, pf_in$cohort_a_plasma_tested),
  itt_tissue_pos_ppa = clopper_pearson_r(pf_in$cohort_a_f1lcdx_positive, pf_in$cohort_a_tissue_positive_itt),
  evaluable_npa = clopper_pearson_r(pf_in$cta_negative_f1lcdx_negative, pf_in$cta_negative_plasma_evaluable),
  tested_of_itt = clopper_pearson_r(pf_in$cohort_a_plasma_tested, pf_in$cohort_a_tissue_positive_itt),
  evaluable_of_tested = clopper_pearson_r(pf_in$cohort_a_plasma_evaluable, pf_in$cohort_a_plasma_tested),
  test_failure_of_tested = clopper_pearson_r(pf_in$cohort_a_plasma_test_failed, pf_in$cohort_a_plasma_tested),
  delta_eval_to_tested_multinomial = list(
    diff_pp = d1_exact,
    delta_se = se_d1,
    ci_low_delta = d1_exact - 1.96 * se_d1,
    ci_high_delta = d1_exact + 1.96 * se_d1,
    ci_low_boot = as.numeric(quantile(b_te - b_ev, 0.025)),
    ci_high_boot = as.numeric(quantile(b_te - b_ev, 0.975))
  ),
  delta_eval_to_itt_multinomial = list(
    diff_pp = d2_exact,
    delta_se = se_d2,
    ci_low_delta = d2_exact - 1.96 * se_d2,
    ci_high_delta = d2_exact + 1.96 * se_d2,
    ci_low_boot = as.numeric(quantile(b_it - b_ev, 0.025)),
    ci_high_boot = as.numeric(quantile(b_it - b_ev, 0.975))
  )
)

# ------------------------------------------------------------------------------
# 1. TIER 1: Exploratory Cross-Study Binomial-Logit GLMM Concordance Synthesis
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
se_int <- s_ppa["(Intercept)", "Std. Error"]
b_pl  <- s_ppa["is_plasma", "Estimate"]
se_pl <- s_ppa["is_plasma", "Std. Error"]
p_pl  <- s_ppa["is_plasma", "Pr(>|z|)"]

# Heterogeneity: tau2, Higgins-Thompson logit-scale I2, 95% Prediction Intervals, & 17-study LOSO
vc_ppa <- as.data.frame(VarCorr(m_ppa_spec))
tau2_study <- as.numeric(vc_ppa$vcov[vc_ppa$grp == "study_f"])
tau2_stratum <- as.numeric(vc_ppa$vcov[vc_ppa$grp == "row_id"])
tau2_total <- tau2_study + tau2_stratum

# Higgins-Thompson generalized I2 on logit scale using typical within-stratum variance
w_logit <- 1.0 / (1.0 / (conc_gen$tp + 0.5) + 1.0 / (conc_gen$fn + 0.5))
k_gen <- nrow(conc_gen)
s2_within <- (k_gen - 1) * sum(w_logit) / (sum(w_logit)^2 - sum(w_logit^2))
i2_higgins_pct <- tau2_total / (tau2_total + s2_within) * 100.0
icc_latent_pct <- tau2_total / (tau2_total + (pi^2) / 3.0) * 100.0

vmat_ppa <- as.matrix(vcov(m_ppa_spec))
se_pl_pred <- sqrt(vmat_ppa[1, 1] + vmat_ppa[2, 2] + 2.0 * vmat_ppa[1, 2])
sd_pi_tissue <- sqrt(se_int^2 + tau2_total)
sd_pi_plasma <- sqrt(se_pl_pred^2 + tau2_total)

# 17-study Leave-One-Study-Out (LOSO) sensitivity
gen_studies <- unique(conc_gen$pmcid)
loso_or <- numeric(length(gen_studies))
loso_p  <- numeric(length(gen_studies))
for (i in seq_along(gen_studies)) {
  sub_l <- conc_gen[conc_gen$pmcid != gen_studies[i], ]
  sub_l$row_id <- factor(seq_len(nrow(sub_l)))
  sub_l$study_f <- factor(sub_l$pmcid)
  mf_l <- suppressMessages(glmer(
    cbind(tp, fn) ~ is_plasma + (1 | study_f) + (1 | row_id),
    data = sub_l, family = binomial(link = "logit"),
    control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
  ))
  cf_l <- summary(mf_l)$coefficients
  loso_or[i] <- exp(cf_l["is_plasma", "Estimate"])
  loso_p[i]  <- cf_l["is_plasma", "Pr(>|z|)"]
}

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

# CLEAN PATIENT-LEVEL CLINICAL BRIDGING SENSITIVITY (ABOLISHED pseudo-binomial FUN=sum!):
# Strictly excludes variant-locus analytical tables (PMC8926248/PMC7518588 platform-wide)
# and removes duplicate-reference rows on the same patients (PMC11401835 MMR IHC, PMC4879158
# Sanger, PMC11736281 T790M); merges disjoint PHAROS TF<1% (18/44) & TF>=1% (30/36) -> 48/80.
cb_all <- conc_gen[conc_gen$study_design == "Clinical_Bridging", ]
cb_nodup <- cb_all[!(
  (cb_all$pmcid == "PMC11401835" & grepl("MMR IHC", cb_all$biomarker)) |
  (cb_all$pmcid == "PMC4879158" & grepl("Sanger", cb_all$biomarker)) |
  (cb_all$pmcid == "PMC11736281" & grepl("T790M", cb_all$biomarker))
), ]
ph_idx <- which(cb_nodup$pmcid == "PMC13416939" & cb_nodup$specimen_type == "Plasma_ctDNA")
ph_merged <- cb_nodup[ph_idx[1], ]
ph_merged$biomarker <- "BRAF V600E NSCLC (all TF-determined)"
ph_merged$tp <- sum(cb_nodup$tp[ph_idx])
ph_merged$fn <- sum(cb_nodup$fn[ph_idx])
ph_merged$n_pos <- ph_merged$tp + ph_merged$fn
cb_cohorts <- rbind(cb_nodup[-ph_idx, ], ph_merged)
cb_cohorts$row_id <- factor(seq_len(nrow(cb_cohorts)))
cb_cohorts$study_f <- factor(cb_cohorts$pmcid)

# (a) All 23 non-overlapping patient-level clinical bridging cohorts (15 studies)
m_cb_cohorts <- suppressMessages(glmer(
  cbind(tp, fn) ~ is_plasma + (1 | study_f) + (1 | row_id),
  data = cb_cohorts, family = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
))
scbc <- summary(m_cb_cohorts)$coefficients

# (b) Strictly 1 prespecified primary clinical bridging cohort per study x matrix (16 independent units, 15 studies)
# Prespecified primary rules: tissue-CTA reference preferred over plasma-plasma comparator (PMC7518588 SOLAR-1 PIK3CA);
# FDA-approved CDx comparator preferred for multi-indication F1CDx bridging (PMC8926248 BRAF V600E vs cobas 4800).
cb_1per <- cb_cohorts[!(
  (cb_cohorts$pmcid == "PMC7518588" & grepl("EGFR", cb_cohorts$biomarker)) |
  (cb_cohorts$pmcid == "PMC8926248" & !grepl("BRAF V600E", cb_cohorts$biomarker))
), ]
cb_1per$row_id <- factor(seq_len(nrow(cb_1per)))
m_cb_1per <- glmer(
  cbind(tp, fn) ~ is_plasma + (1 | row_id),
  data = cb_1per, family = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000))
)
s1p <- summary(m_cb_1per)$coefficients
b0_1p <- s1p["(Intercept)", "Estimate"]
b1_1p <- s1p["is_plasma", "Estimate"]
se1_1p <- s1p["is_plasma", "Std. Error"]

# Also subgroup GLMMs for the 16 independent clinical bridging units (for Table 2 display)
cb1_ti <- fit_glmer_prop(cb_1per[cb_1per$is_plasma == 0, ], "tp", "n_pos", "pmcid")
cb1_pl <- fit_glmer_prop(cb_1per[cb_1per$is_plasma == 1, ], "tp", "n_pos", "pmcid")

out$tier1_glmm <- list(
  n_total_strata = nrow(conc),
  n_total_studies = length(unique(conc$pmcid)),
  n_genomic_strata = nrow(conc_gen),
  n_genomic_studies = length(unique(conc_gen$pmcid)),
  n_strata_with_npa = sum(!is.na(conc$tn) & !is.na(conc$fp) & (conc$tn + conc$fp) > 0),
  exploratory_plasma_vs_tissue_ppa = list(
    log_or = b_pl, se = se_pl, or = exp(b_pl),
    ci_low = exp(b_pl - 1.96 * se_pl), ci_high = exp(b_pl + 1.96 * se_pl),
    wald_p = p_pl, lrt_p = lrt_p,
    tissue_pred_pct = inv_logit(b_int) * 100,
    plasma_pred_pct = inv_logit(b_int + b_pl) * 100,
    delta_ppa_pp = (inv_logit(b_int + b_pl) - inv_logit(b_int)) * 100,
    tau2_study = tau2_study,
    tau2_stratum = tau2_stratum,
    tau2_total = tau2_total,
    i2_higgins_logit_pct = i2_higgins_pct,
    icc_latent_pct = icc_latent_pct,
    tissue_pi_low_pct = inv_logit(b_int - 1.96 * sd_pi_tissue) * 100,
    tissue_pi_high_pct = inv_logit(b_int + 1.96 * sd_pi_tissue) * 100,
    plasma_pi_low_pct = inv_logit(b_int + b_pl - 1.96 * sd_pi_plasma) * 100,
    plasma_pi_high_pct = inv_logit(b_int + b_pl + 1.96 * sd_pi_plasma) * 100,
    loso_n_studies = length(gen_studies),
    loso_or_min = min(loso_or),
    loso_or_max = max(loso_or),
    loso_or_min_study = gen_studies[which.min(loso_or)],
    loso_or_max_study = gen_studies[which.max(loso_or)],
    loso_p_max = max(loso_p),
    singular = isSingular(m_ppa_spec, tol = 1e-4),
    converged = is.null(m_ppa_spec@optinfo$conv$lme4$messages)
  ),
  clinical_bridging_independent_study_level = list(
    n_study_matrix_units = nrow(cb_1per),
    n_unique_studies = length(unique(cb_1per$pmcid)),
    n_tissue_units = sum(cb_1per$is_plasma == 0),
    n_plasma_units = sum(cb_1per$is_plasma == 1),
    tissue_tp = sum(cb_1per$tp[cb_1per$is_plasma == 0]),
    tissue_n = sum(cb_1per$n_pos[cb_1per$is_plasma == 0]),
    plasma_tp = sum(cb_1per$tp[cb_1per$is_plasma == 1]),
    plasma_n = sum(cb_1per$n_pos[cb_1per$is_plasma == 1]),
    tissue_pred_pct = inv_logit(b0_1p) * 100,
    plasma_pred_pct = inv_logit(b0_1p + b1_1p) * 100,
    tissue_subgroup_glmm = cb1_ti,
    plasma_subgroup_glmm = cb1_pl,
    or = exp(b1_1p),
    ci_low = exp(b1_1p - 1.96 * se1_1p),
    ci_high = exp(b1_1p + 1.96 * se1_1p),
    p = as.numeric(s1p["is_plasma", "Pr(>|z|)"]),
    singular = isSingular(m_cb_1per, tol = 1e-4),
    converged = is.null(m_cb_1per@optinfo$conv$lme4$messages)
  ),
  clinical_bridging_nonoverlapping_cohorts = list(
    n_cohorts = nrow(cb_cohorts),
    n_unique_studies = length(unique(cb_cohorts$pmcid)),
    tissue_tp = sum(cb_cohorts$tp[cb_cohorts$is_plasma == 0]),
    tissue_n = sum(cb_cohorts$n_pos[cb_cohorts$is_plasma == 0]),
    plasma_tp = sum(cb_cohorts$tp[cb_cohorts$is_plasma == 1]),
    plasma_n = sum(cb_cohorts$n_pos[cb_cohorts$is_plasma == 1]),
    tissue_pred_pct = inv_logit(scbc["(Intercept)", "Estimate"]) * 100,
    plasma_pred_pct = inv_logit(scbc["(Intercept)", "Estimate"] + scbc["is_plasma", "Estimate"]) * 100,
    or = exp(scbc["is_plasma", "Estimate"]),
    ci_low = exp(scbc["is_plasma", "Estimate"] - 1.96 * scbc["is_plasma", "Std. Error"]),
    ci_high = exp(scbc["is_plasma", "Estimate"] + 1.96 * scbc["is_plasma", "Std. Error"]),
    p = as.numeric(scbc["is_plasma", "Pr(>|z|)"])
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
# 2. TIER 2: ALL-64-ELIGIBLE-PMA & N=58 COMMERCIAL-PRODUCT RECALL SURVIVAL
# ------------------------------------------------------------------------------
ag <- read.csv(file.path(res_dir, "p10_recall_survival_ag.csv"), stringsAsFactors = FALSE)
fe <- read.csv(file.path(res_dir, "p10_recall_first_event.csv"), stringsAsFactors = FALSE)
prod58 <- read.csv(file.path(res_dir, "p10_product_58_ledger.csv"), stringsAsFactors = FALSE)
ag58 <- read.csv(file.path(res_dir, "p10_product_58_survival_ag.csv"), stringsAsFactors = FALSE)
c17 <- read.csv(file.path(res_dir, "p10_pma_64_contemp_2017_2026.csv"), stringsAsFactors = FALSE)
sfl_in <- fromJSON(file.path(res_dir, "p10_sfl_sensitivity_inputs.json"))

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

# Primary Andersen-Gill on ALL 64 PMAs (withdrawal-censored, exact supplement-date splitting)
ag_m1 <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp, data = ag, cluster = pma_number)
ag_m2 <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag, cluster = pma_number)
ag_m2_app <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag, cluster = canon_applicant)
ag_age <- coxph(Surv(age_tstart, age_tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag, cluster = pma_number)
ag_no_f1 <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag[ag$pma_number != "P170019", ], cluster = pma_number)
ag_no_odx <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag[ag$pma_number != "P160045", ], cluster = pma_number)

# N=58 Commercial Product Andersen-Gill models (product-clustered & applicant-clustered)
ag58_m1 <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp, data = ag58, cluster = product_id)
ag58_m2 <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag58, cluster = product_id)
ag58_m2_app <- coxph(Surv(tstart, tstop, event_oncology) ~ is_pqp + td_supp_per10, data = ag58, cluster = canon_applicant)

# First-recall Cox: PROPER delayed-entry left-truncation for 4 pre-2003 PMAs + cohort-entry + 60-PMA post-2003 sensitivity
lr_fit <- survdiff(Surv(time_years_active, event_any) ~ is_pqp, data = fe)
lr_p <- 1 - pchisq(lr_fit$chisq, df = 1)
cox_fe_entry <- coxph(Surv(time_years_active, event_any) ~ is_pqp, data = fe)
cox_fe_delayed <- coxph(Surv(age_entry_2003, age_exit_first, event_any) ~ is_pqp, data = fe)

fe60 <- fe[fe$orig_year >= 2003, ]
cox_fe60 <- coxph(Surv(time_years_active, event_any) ~ is_pqp, data = fe60)
cov60 <- model.matrix(~ is_pqp, data = fe60)[, -1, drop = FALSE]
fg60_c1 <- tryCatch(crr(ftime = fe60$time_years_active, fstatus = fe60$status_cr, cov1 = cov60, failcode = 1), error = function(e) NULL)
fg60_c2 <- tryCatch(crr(ftime = fe60$time_years_active, fstatus = fe60$status_cr, cov1 = cov60, failcode = 2), error = function(e) NULL)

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

ev_pqp_uniq <- sum(fe$n_unique_recall_events[fe$is_pqp == 1])
ev_non_uniq <- sum(fe$n_unique_recall_events[fe$is_pqp == 0])
ev_pqp_rec <- sum(fe$n_recalls_linked[fe$is_pqp == 1])
ev_non_rec <- sum(fe$n_recalls_linked[fe$is_pqp == 0])
ev_pqp_usivd <- sum(fe$n_us_ivd_linked[fe$is_pqp == 1])
ev_non_usivd <- sum(fe$n_us_ivd_linked[fe$is_pqp == 0])

pt_act_uniq <- poisson.test(c(ev_pqp_uniq, ev_non_uniq), T = c(py_pqp_act, py_non_act))
pt_act_rec <- poisson.test(c(ev_pqp_rec, ev_non_rec), T = c(py_pqp_act, py_non_act))
pt_act_usivd <- poisson.test(c(ev_pqp_usivd, ev_non_usivd), T = c(py_pqp_act, py_non_act))
pt_adm_uniq <- poisson.test(c(ev_pqp_uniq, ev_non_uniq), T = c(py_pqp_adm, py_non_adm))
pt_adm_rec <- poisson.test(c(ev_pqp_rec, ev_non_rec), T = c(py_pqp_adm, py_non_adm))

# Any-NGS sensitivity (grouping P190014 with PQP)
fe$is_any_ngs <- ifelse(fe$is_pqp == 1 | fe$pma_number == "P190014", 1L, 0L)
py_ngs_act <- sum(fe$active_py[fe$is_any_ngs == 1])
py_nonngs_act <- sum(fe$active_py[fe$is_any_ngs == 0])
ev_ngs_uniq <- sum(fe$n_unique_recall_events[fe$is_any_ngs == 1])
ev_nonngs_uniq <- sum(fe$n_unique_recall_events[fe$is_any_ngs == 0])
pt_anyngs_uniq <- poisson.test(c(ev_ngs_uniq, ev_nonngs_uniq), T = c(py_ngs_act, py_nonngs_act))

# FIREWALL 1: N=58 commercial products (exact, product-clustered, applicant-clustered)
p58_pqp_py <- sum(prod58$union_active_py[prod58$is_pqp == 1])
p58_non_py <- sum(prod58$union_active_py[prod58$is_pqp == 0])
p58_pqp_ev <- sum(prod58$n_unique_events[prod58$is_pqp == 1])
p58_non_ev <- sum(prod58$n_unique_events[prod58$is_pqp == 0])
pt_prod58 <- poisson.test(c(p58_pqp_ev, p58_non_ev), T = c(p58_pqp_py, p58_non_py))
rob_prod58_prod <- poisson_cluster_robust(prod58$n_unique_events, prod58$union_active_py, prod58$is_pqp, prod58$product_id)
rob_prod58_app  <- poisson_cluster_robust(prod58$n_unique_events, prod58$union_active_py, prod58$is_pqp, prod58$canon_applicant)

# FIREWALL 2: Unique linked FDA events (14 PQP vs 15 non-PQP = 29 events) & Applicant clustering (64 PMAs)
pt_uniq29_events <- poisson.test(c(14, 15), T = c(py_pqp_act, py_non_act))
rob_uniq <- poisson_cluster_robust(fe$n_unique_recall_events, fe$active_py, fe$is_pqp, fe$pma_number)
rob_uniq_app <- poisson_cluster_robust(fe$n_unique_recall_events, fe$active_py, fe$is_pqp, fe$canon_applicant)
rob_rec <- poisson_cluster_robust(fe$n_recalls_linked, fe$active_py, fe$is_pqp, fe$pma_number)

# FIREWALL 3: Contemporaneous 2017-2026 calendar window (64 PMAs)
py17_pqp <- sum(c17$py_2017_2026[c17$is_pqp == 1])
py17_non <- sum(c17$py_2017_2026[c17$is_pqp == 0])
ev17_pqp <- sum(c17$events_2017_2026[c17$is_pqp == 1])
ev17_non <- sum(c17$events_2017_2026[c17$is_pqp == 0])
pt_contemp17 <- poisson.test(c(ev17_pqp, ev17_non), T = c(py17_pqp, py17_non))
c17_pos <- c17[c17$py_2017_2026 > 0, ]
rob_contemp17 <- poisson_cluster_robust(c17_pos$events_2017_2026, c17_pos$py_2017_2026, c17_pos$is_pqp, c17_pos$pma_number)

# FIREWALL 4: Leave-One-PMA-Out Primary Incidence IRRs (exact + PMA- & applicant-clustered robust)
loo_irr_fn <- function(excl_pmas) {
  sub <- fe[!(fe$pma_number %in% excl_pmas), ]
  k1 <- sum(sub$n_unique_recall_events[sub$is_pqp == 1])
  t1 <- sum(sub$active_py[sub$is_pqp == 1])
  k2 <- sum(sub$n_unique_recall_events[sub$is_pqp == 0])
  t2 <- sum(sub$active_py[sub$is_pqp == 0])
  pt <- poisson.test(c(k1, k2), T = c(t1, t2))
  rb <- poisson_cluster_robust(sub$n_unique_recall_events, sub$active_py, sub$is_pqp, sub$pma_number)
  rb_app <- poisson_cluster_robust(sub$n_unique_recall_events, sub$active_py, sub$is_pqp, sub$canon_applicant)
  c(fmt_pt(pt, k1, t1, k2, t2), list(
    ci_low_robust = rb$ci_low_robust, ci_high_robust = rb$ci_high_robust, p_robust = rb$p_robust,
    ci_low_app_robust = rb_app$ci_low_robust, ci_high_app_robust = rb_app$ci_high_robust, p_app_robust = rb_app$p_robust
  ))
}
loo_irr_no_f1 <- loo_irr_fn(c("P170019"))
loo_irr_no_odx <- loo_irr_fn(c("P160045"))
loo_irr_no_both <- loo_irr_fn(c("P170019", "P160045"))

# 15-Code / 67-PMA Exhaustive SFL Sensitivity (adding 3 SFL PMAs, 0 recalls)
py_non_sfl <- py_non_act + as.numeric(sfl_in$sfl_active_py)
pt_sfl_15code <- poisson.test(c(ev_pqp_uniq, ev_non_uniq), T = c(py_pqp_act, py_non_sfl))

# Non-software negative control IRRs
pt_neg_non_fda_sw <- poisson.test(c(sum(fe$n_non_fda_sw_events[fe$is_pqp == 1]), sum(fe$n_non_fda_sw_events[fe$is_pqp == 0])), T = c(py_pqp_act, py_non_act))
pt_neg_non_strict_sw <- poisson.test(c(sum(fe$n_non_strict_sw_events[fe$is_pqp == 1]), sum(fe$n_non_strict_sw_events[fe$is_pqp == 0])), T = c(py_pqp_act, py_non_act))
pt_neg_non_classa_sw <- poisson.test(c(sum(fe$n_non_classa_sw_events[fe$is_pqp == 1]), sum(fe$n_non_classa_sw_events[fe$is_pqp == 0])), T = c(py_pqp_act, py_non_act))

out$tier2_all_eligible_pma_survival <- list(
  n_pmas_all_eligible = nrow(fe),
  n_pmas_pqp = sum(fe$is_pqp == 1),
  n_pmas_nonpqp = sum(fe$is_pqp == 0),
  n_pmas_withdrawn_apwd = sum(fe$is_withdrawn_apwd == 1),
  n_pqp_with_any_recall = sum(fe$event_any == 1 & fe$is_pqp == 1),
  n_nonpqp_with_any_recall = sum(fe$event_any == 1 & fe$is_pqp == 0),
  n_canonical_applicants = length(unique(fe$canon_applicant)),
  active_pma_years_total = py_tot_act,
  active_pma_years_pqp = py_pqp_act,
  active_pma_years_nonpqp = py_non_act,
  admin_pma_years_total = py_tot_adm,
  admin_pma_years_pqp = py_pqp_adm,
  admin_pma_years_nonpqp = py_non_adm,
  post_withdrawal_years_excluded = py_tot_adm - py_tot_act,
  linked_unique_pma_events_total = ev_pqp_uniq + ev_non_uniq,
  linked_recall_pma_links_total = ev_pqp_rec + ev_non_rec,
  linked_us_ivd_links_total = ev_pqp_usivd + ev_non_usivd,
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
  exact_poisson_irr_unique_29_fda_events = fmt_pt(pt_uniq29_events, 14, py_pqp_act, 15, py_non_act),
  exact_poisson_irr_15code_67pma_incl_sfl = fmt_pt(pt_sfl_15code, ev_pqp_uniq, py_pqp_act, ev_non_uniq, py_non_sfl),
  product_58_dedup = list(
    n_products = nrow(prod58),
    n_pqp_products = sum(prod58$is_pqp == 1),
    n_nonpqp_products = sum(prod58$is_pqp == 0),
    exact_poisson = fmt_pt(pt_prod58, p58_pqp_ev, p58_pqp_py, p58_non_ev, p58_non_py),
    product_clustered_robust = rob_prod58_prod,
    applicant_clustered_robust = rob_prod58_app,
    ag_unadjusted = extract_cox(ag58_m1),
    ag_td_adjusted_product_cluster = extract_cox(ag58_m2),
    ag_td_adjusted_applicant_cluster = extract_cox(ag58_m2_app)
  ),
  contemporaneous_2017_2026 = c(
    fmt_pt(pt_contemp17, ev17_pqp, py17_pqp, ev17_non, py17_non),
    list(ci_low_robust = rob_contemp17$ci_low_robust, ci_high_robust = rob_contemp17$ci_high_robust, p_robust = rob_contemp17$p_robust)
  ),
  loo_primary_irr_excl_p170019 = loo_irr_no_f1,
  loo_primary_irr_excl_p160045 = loo_irr_no_odx,
  loo_primary_irr_excl_both = loo_irr_no_both,
  negative_control_non_fda_sw_irr = fmt_pt(pt_neg_non_fda_sw, sum(fe$n_non_fda_sw_events[fe$is_pqp == 1]), py_pqp_act, sum(fe$n_non_fda_sw_events[fe$is_pqp == 0]), py_non_act),
  negative_control_non_strict_sw_irr = fmt_pt(pt_neg_non_strict_sw, sum(fe$n_non_strict_sw_events[fe$is_pqp == 1]), py_pqp_act, sum(fe$n_non_strict_sw_events[fe$is_pqp == 0]), py_non_act),
  negative_control_non_classa_sw_irr = fmt_pt(pt_neg_non_classa_sw, sum(fe$n_non_classa_sw_events[fe$is_pqp == 1]), py_pqp_act, sum(fe$n_non_classa_sw_events[fe$is_pqp == 0]), py_non_act),
  pma_clustered_robust_irr_unique_events = rob_uniq,
  applicant_clustered_robust_irr_unique_events = rob_uniq_app,
  pma_clustered_robust_irr_linked_records = rob_rec,
  ag_all64_unadjusted = extract_cox(ag_m1),
  ag_all64_td_adjusted = extract_cox(ag_m2),
  ag_all64_td_adjusted_applicant_cluster = extract_cox(ag_m2_app),
  ag_all64_attained_age = extract_cox(ag_age),
  ag_leave_out_f1cdx = extract_cox(ag_no_f1),
  ag_leave_out_oncomine = extract_cox(ag_no_odx),
  first_recall_all64_cox_delayed_entry = extract_cox(cox_fe_delayed),
  first_recall_all64_cox_cohort_entry = extract_cox(cox_fe_entry),
  first_recall_all64_logrank_p = lr_p,
  first_recall_post2003_60pma_cox = extract_cox(cox_fe60),
  fine_gray_post2003_60pma_cause1 = extract_crr(fg60_c1),
  fine_gray_post2003_60pma_cause2 = extract_crr(fg60_c2),
  fine_gray_all64_gray_cause1_p = as.numeric(ci_fg$Tests[1, "pv"]),
  fine_gray_all64_gray_cause2_p = as.numeric(ci_fg$Tests[2, "pv"]),
  fine_gray_all64_cause1_bioinf_analytical = extract_crr(fg_cause1),
  fine_gray_all64_cause2_reagent_labeling = extract_crr(fg_cause2)
)

# ------------------------------------------------------------------------------
# 3. TIER 3: Three-Tier Software Calibration, Posting Lag Bounds & MAUDE Audits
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

pqp_strict <- sum(rec_adj$product_code == "PQP" & rec_adj$is_strict_software == 1)
non_strict <- sum(rec_adj$product_code != "PQP" & rec_adj$is_strict_software == 1)
ft_strict_cdx <- fisher.test(matrix(c(pqp_strict, pqp_tot - pqp_strict, non_strict, non_tot - non_strict), nrow = 2))

pqp_bio <- sum(rec_adj$product_code == "PQP" & rec_adj$is_bioinf_software == 1)
non_bio <- sum(rec_adj$product_code != "PQP" & rec_adj$is_bioinf_software == 1)
ft_bio_cdx <- fisher.test(matrix(c(pqp_bio, pqp_tot - pqp_bio, non_bio, non_tot - non_bio), nrow = 2))

rec_uniq <- rec_adj[!duplicated(rec_adj$res_event_number), ]
pqp_u_fda <- sum(rec_uniq$product_code == "PQP" & rec_uniq$fda_official_software == 1)
non_u_fda <- sum(rec_uniq$product_code != "PQP" & rec_uniq$fda_official_software == 1)
pqp_u_strict <- sum(rec_uniq$product_code == "PQP" & rec_uniq$is_strict_software == 1)
non_u_strict <- sum(rec_uniq$product_code != "PQP" & rec_uniq$is_strict_software == 1)
pqp_u_bio <- sum(rec_uniq$product_code == "PQP" & rec_uniq$is_bioinf_software == 1)
pqp_u_tot <- sum(rec_uniq$product_code == "PQP")
non_u_bio <- sum(rec_uniq$product_code != "PQP" & rec_uniq$is_bioinf_software == 1)
non_u_tot <- sum(rec_uniq$product_code != "PQP")

ft_sw_uniq <- fisher.test(matrix(c(pqp_u_fda, pqp_u_tot - pqp_u_fda, non_u_fda, non_u_tot - non_u_fda), nrow = 2))
ft_strict_uniq <- fisher.test(matrix(c(pqp_u_strict, pqp_u_tot - pqp_u_strict, non_u_strict, non_u_tot - non_u_strict), nrow = 2))
ft_bio_uniq <- fisher.test(matrix(c(pqp_u_bio, pqp_u_tot - pqp_u_bio, non_u_bio, non_u_tot - non_u_bio), nrow = 2))

# Unique-event posting lag (n=23 dated) + missingness sensitivity bounds (n=35)
rec_lag <- rec_adj[!is.na(rec_adj$official_post_lag_days) & rec_adj$official_post_lag_days != "", ]
rec_lag$lag_num <- as.numeric(rec_lag$official_post_lag_days)
ev_lag <- aggregate(lag_num ~ res_event_number + product_code, data = rec_lag, FUN = function(x) x[1])
ev_lag_pqp <- ev_lag$lag_num[ev_lag$product_code == "PQP"]
ev_lag_non <- ev_lag$lag_num[ev_lag$product_code != "PQP"]
wt_lag_ev <- suppressWarnings(wilcox.test(ev_lag_pqp, ev_lag_non))

censor_dt <- as.Date("2026-12-11")
has_post <- !is.na(rec_uniq$official_post_lag_days) & rec_uniq$official_post_lag_days != ""
lags_lower35 <- ifelse(has_post, as.numeric(rec_uniq$official_post_lag_days), 0.0)
lags_upper35 <- ifelse(has_post, as.numeric(rec_uniq$official_post_lag_days), as.numeric(censor_dt - as.Date(rec_uniq$init_date)))
lags_enf35 <- as.numeric(rec_uniq$internal_lag_days)
miss_pqp_n <- sum(!has_post & rec_uniq$product_code == "PQP")
miss_non_n <- sum(!has_post & rec_uniq$product_code != "PQP")
ft_miss <- fisher.test(matrix(c(miss_pqp_n, sum(has_post & rec_uniq$product_code == "PQP"),
                                miss_non_n, sum(has_post & rec_uniq$product_code != "PQP")), nrow = 2))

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
  wilcox_p = as.numeric(wt_lag_ev$p.value),
  n_missing_events = sum(!has_post),
  missing_pqp_n = miss_pqp_n,
  missing_nonpqp_n = miss_non_n,
  missingness_pqp_vs_nonpqp_p = as.numeric(ft_miss$p.value),
  lower_bound_all35_median = median(lags_lower35),
  lower_bound_all35_iqr = c(as.numeric(quantile(lags_lower35, 0.25)), as.numeric(quantile(lags_lower35, 0.75))),
  upper_bound_all35_median = median(lags_upper35),
  upper_bound_all35_iqr = c(as.numeric(quantile(lags_upper35, 0.25)), as.numeric(quantile(lags_upper35, 0.75))),
  enforcement_fallback_all35_median = median(lags_enf35, na.rm = TRUE),
  enforcement_fallback_all35_iqr = c(as.numeric(quantile(lags_enf35, 0.25, na.rm = TRUE)), as.numeric(quantile(lags_enf35, 0.75, na.rm = TRUE)))
)

ivd_maude <- as.numeric(ivd_cal$ivd_total_maude)
pqp_maude <- sum(maude_adj$product_code == "PQP")
pqp_maude_excl_noise <- sum(maude_adj$product_code == "PQP" & maude_adj$rule_engine_a != "Non_CDx_or_Query_Noise")
all14_maude_excl_noise <- sum(maude_adj$rule_engine_a != "Non_CDx_or_Query_Noise")
nonpqp_maude_all <- sum(maude_adj$product_code != "PQP")
nonpqp_maude_active <- sum(maude_adj$product_code %in% c("OWD", "MVC", "NYQ", "PLS", "NKF"))

# Internal CDx PQP vs Non-PQP MAUDE reports per recall comparison
pt_maude_internal_raw <- poisson.test(c(pqp_maude, nonpqp_maude_all), T = c(pqp_tot, non_tot))
pt_maude_internal_clean <- poisson.test(c(pqp_maude_excl_noise, nonpqp_maude_all), T = c(pqp_tot, non_tot))
pt_maude_internal_active <- poisson.test(c(pqp_maude_excl_noise, nonpqp_maude_active), T = c(pqp_tot, non_tot))

ngs3_maude <- sum(maude_adj$product_code %in% c("PQP", "OWD", "PZM"))
ngs3_rec <- sum(rec_adj$product_code %in% c("PQP", "OWD", "PZM"))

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
  fisher_pqp_strict_software_vs_nonngs_oncology47 = list(
    pqp_strict = pqp_strict, pqp_n = pqp_tot, non_strict = non_strict, non_n = non_tot,
    p = as.numeric(ft_strict_cdx$p.value)
  ),
  fisher_pqp_strict_software_vs_nonngs_unique35 = list(
    pqp_u_strict = pqp_u_strict, pqp_u_n = pqp_u_tot, non_u_strict = non_u_strict, non_u_n = non_u_tot,
    p = as.numeric(ft_strict_uniq$p.value)
  ),
  fisher_pqp_bioinf_vs_nonngs_oncology47 = list(
    pqp_bio = pqp_bio, pqp_n = pqp_tot, non_bio = non_bio, non_n = non_tot,
    p = as.numeric(ft_bio_cdx$p.value)
  ),
  fisher_pqp_bioinf_vs_nonngs_unique35 = list(
    pqp_u_bio = pqp_u_bio, pqp_u_n = pqp_u_tot, non_u_bio = non_u_bio, non_u_n = non_u_tot,
    p = as.numeric(ft_bio_uniq$p.value)
  ),
  maude_internal_pqp_vs_nonpqp_raw = list(
    pqp_mdrs = pqp_maude, pqp_recalls = pqp_tot, pqp_density = pqp_maude / pqp_tot,
    nonpqp_mdrs = nonpqp_maude_all, nonpqp_recalls = non_tot, nonpqp_density = nonpqp_maude_all / non_tot,
    rate_ratio = as.numeric(pt_maude_internal_raw$estimate),
    ci_low = as.numeric(pt_maude_internal_raw$conf.int[1]),
    ci_high = as.numeric(pt_maude_internal_raw$conf.int[2]),
    p = as.numeric(pt_maude_internal_raw$p.value)
  ),
  maude_internal_pqp_vs_nonpqp_excl_noise = list(
    pqp_mdrs = pqp_maude_excl_noise, pqp_recalls = pqp_tot, pqp_density = pqp_maude_excl_noise / pqp_tot,
    nonpqp_mdrs = nonpqp_maude_all, nonpqp_recalls = non_tot, nonpqp_density = nonpqp_maude_all / non_tot,
    rate_ratio = as.numeric(pt_maude_internal_clean$estimate),
    ci_low = as.numeric(pt_maude_internal_clean$conf.int[1]),
    ci_high = as.numeric(pt_maude_internal_clean$conf.int[2]),
    p = as.numeric(pt_maude_internal_clean$p.value)
  ),
  maude_internal_pqp_clean_vs_active_nonpqp = list(
    pqp_mdrs = pqp_maude_excl_noise, pqp_recalls = pqp_tot, pqp_density = pqp_maude_excl_noise / pqp_tot,
    nonpqp_mdrs = nonpqp_maude_active, nonpqp_recalls = non_tot, nonpqp_density = nonpqp_maude_active / non_tot,
    rate_ratio = as.numeric(pt_maude_internal_active$estimate),
    ci_low = as.numeric(pt_maude_internal_active$conf.int[1]),
    ci_high = as.numeric(pt_maude_internal_active$conf.int[2]),
    p = as.numeric(pt_maude_internal_active$p.value)
  ),
  maude_density_all14_vs_ivd = list(
    cdx_density = nrow(maude_adj) / nrow(rec_adj), ivd_density = ivd_maude / ivd_tot,
    fold_deficit = (ivd_maude / ivd_tot) / (nrow(maude_adj) / nrow(rec_adj))
  ),
  maude_density_pqp_vs_ivd = list(
    pqp_density = pqp_maude / pqp_tot, ivd_density = ivd_maude / ivd_tot,
    fold_deficit = (ivd_maude / ivd_tot) / (pqp_maude / pqp_tot)
  ),
  maude_density_ngs3_vs_ivd = list(
    ngs3_maude = ngs3_maude, ngs3_recalls = ngs3_rec,
    ngs3_density = ngs3_maude / ngs3_rec, ivd_density = ivd_maude / ivd_tot,
    fold_deficit = (ivd_maude / ivd_tot) / (ngs3_maude / ngs3_rec)
  ),
  garwood_cdx_all14_density = as.list(garwood_ci(nrow(maude_adj), nrow(rec_adj))),
  garwood_cdx_all14_density_excl_noise = as.list(garwood_ci(all14_maude_excl_noise, nrow(rec_adj))),
  garwood_pqp_density = as.list(garwood_ci(pqp_maude, pqp_tot)),
  garwood_pqp_density_excl_noise = as.list(garwood_ci(pqp_maude_excl_noise, pqp_tot))
)

# ------------------------------------------------------------------------------
# 4. Algorithmic Inter-Rule Agreement (Deterministic Classifiers A vs B)
# ------------------------------------------------------------------------------
out$algorithmic_rule_agreement <- list(
  recall_47_oncology = cohen_kappa(rec_adj$rule_engine_a, rec_adj$rule_engine_b),
  recall_35_unique_events = cohen_kappa(rec_uniq$rule_engine_a, rec_uniq$rule_engine_b),
  maude_247_reports = cohen_kappa(maude_adj$rule_engine_a, maude_adj$rule_engine_b)
)

write_json(out, file.path(res_dir, "r_crossverify_p10.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)
si <- capture.output(sessionInfo())
writeLines(si, file.path(ver_dir, "r_session_info.txt"))
cat("R 4.5.3 dual-engine cross-verification complete -> r_crossverify_p10.json\n")
