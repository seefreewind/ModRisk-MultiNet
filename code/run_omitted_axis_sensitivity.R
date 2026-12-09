#!/usr/bin/env Rscript
.libPaths(c(
  "/Volumes/EMPTY2TB/ModRisk-MultiNet/final_revision_closeout/R_lib",
  "/Volumes/EMPTY2TB/ModRisk-MultiNet/final_major_revision/R_lib",
  "/Users/zy/.codex/tools/R_lib",
  .libPaths()
))
suppressPackageStartupMessages({library(data.table); library(MVMR)})

root <- normalizePath("/Volumes/EMPTY2TB/ModRisk-MultiNet", mustWork = TRUE)
work <- file.path(root, "round3_final_reconciliation_20261209")
out <- file.path(work, "audit")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

d0 <- fread(file.path(root, "results/phase4_repair/PRIMARY_MVMR_CORRECTED_INPUT.tsv.gz"))
g0 <- readRDS(file.path(root, "results/phase4_repair2/PRIMARY_BMI_SMK_GENCOV_LAMBDA.rds"))
g0 <- g0[match(d0$SNP, names(g0))]

pal <- fread(file.path(root, "pre_submission_technical_closeout/03_palindromic_audit/PALINDROMIC_SNP_EAF_AUDIT.tsv"))
pal_excluded <- pal[decision == "UNRESOLVED_FREQUENCY_AMBIGUOUS", unique(SNP)]
strict_keep <- !(d0$SNP %chin% pal_excluded)
stopifnot(sum(strict_keep) == 406L)

manifest <- fread(file.path(root, "second_round_major_revision_20261209/qa_build/11_Additional_file_8_MR_Instrument_Manifest.tsv"))
other11 <- manifest[
  analysis_set == "MVMR_CANDIDATE_423" &
    neither_BMI_nor_SMK_GWS == TRUE,
  .(
    SNP = unique(SNP),
    strict_primary_role = unique(strict_primary_role),
    other_axis_GWS_basis = unique(six_axis_GWS_memberships)
  ),
  by = SNP
]
other11 <- unique(other11, by = "SNP")
stopifnot(nrow(other11) == 11L)
stopifnot(all(other11$strict_primary_role == "CURRENT_PRIMARY"))
other11[, remains_in_strict_406 := SNP %chin% d0$SNP[strict_keep]]
stopifnot(all(other11$remains_in_strict_406))
setorder(other11, SNP)
fwrite(other11, file.path(out, "MVMR_OMITTED_AXIS_11_SNP_LIST.tsv"), sep = "\t")

outcomes <- c(
  "COPD", "HF", "OA", "alcohol_problems", "carpal_tunnel", "coronary_heart",
  "diabetes_type_2", "fibromyalgia", "gastritis_duodenitis", "gout",
  "hypertension", "insomnia", "periph_neuro", "sleep_apnoea", "valve_nonrheumatic"
)

run_model <- function(model_name, keep) {
  d <- copy(d0[keep])
  gc <- g0[keep]
  same <- d$BMI_EA == d$SMK_EA & d$BMI_OA == d$SMK_OA
  swap <- d$BMI_EA == d$SMK_OA & d$BMI_OA == d$SMK_EA
  stopifnot(all(same | swap))
  d[swap, BMI_beta := -BMI_beta]

  effect_rows <- list()
  q_rows <- list()
  for (o in outcomes) {
    by <- d[[paste0(o, "_beta")]]
    sy <- d[[paste0(o, "_SE")]]
    ok <- is.finite(d$BMI_beta) & is.finite(d$BMI_SE) & d$BMI_SE > 0 &
      is.finite(d$SMK_beta) & is.finite(d$SMK_SE) & d$SMK_SE > 0 &
      is.finite(by) & is.finite(sy) & sy > 0
    x <- format_mvmr(
      cbind(d$BMI_beta[ok], d$SMK_beta[ok]), by[ok],
      cbind(d$BMI_SE[ok], d$SMK_SE[ok]), sy[ok], d$SNP[ok]
    )
    gc_o <- gc[ok]
    n <- nrow(x)
    invisible(capture.output(fit <- ivw_mvmr(x, gencov = gc_o)))
    invisible(capture.output(strength <- strength_mvmr(x, gencov = gc_o)))
    invisible(capture.output(qfit <- pleiotropy_mvmr(x, gencov = gc_o, estimator = "ivw")))
    crit <- qt(0.975, df = n - 2L)
    effect_rows[[o]] <- rbind(
      data.table(
        model = model_name, outcome = o, exposure = "BMI", n_instruments = n,
        beta = fit["exposure1", "Estimate"], SE = fit["exposure1", "Std. Error"],
        CI_lower = fit["exposure1", "Estimate"] - crit * fit["exposure1", "Std. Error"],
        CI_upper = fit["exposure1", "Estimate"] + crit * fit["exposure1", "Std. Error"],
        P = fit["exposure1", "Pr(>|t|)"], conditional_F = as.numeric(strength[1, "exposure1"])
      ),
      data.table(
        model = model_name, outcome = o, exposure = "Smoking initiation", n_instruments = n,
        beta = fit["exposure2", "Estimate"], SE = fit["exposure2", "Std. Error"],
        CI_lower = fit["exposure2", "Estimate"] - crit * fit["exposure2", "Std. Error"],
        CI_upper = fit["exposure2", "Estimate"] + crit * fit["exposure2", "Std. Error"],
        P = fit["exposure2", "Pr(>|t|)"], conditional_F = as.numeric(strength[1, "exposure2"])
      )
    )
    q_rows[[o]] <- data.table(
      model = model_name, outcome = o, Q = qfit$Qstat, Q_df = n - 2L, Q_P = qfit$Qpval
    )
  }
  effects <- rbindlist(effect_rows)
  effects[, FDR_q := p.adjust(P, method = "BH")]
  qtab <- rbindlist(q_rows)
  qtab[, Q_FDR_q := p.adjust(Q_P, method = "BH")]
  list(effects = effects, q = qtab)
}

primary <- run_model("STRICT_PRIMARY_406", strict_keep)
restricted_keep <- strict_keep & !(d0$SNP %chin% other11$SNP)
stopifnot(sum(restricted_keep) == 395L)
restricted <- run_model("STRICT_395_EXCLUDING_OMITTED_AXIS_11", restricted_keep)

p <- merge(primary$effects, primary$q, by = c("model", "outcome"))
s <- merge(restricted$effects, restricted$q, by = c("model", "outcome"))
setnames(p, setdiff(names(p), c("outcome", "exposure")), paste0("primary_", setdiff(names(p), c("outcome", "exposure"))))
setnames(s, setdiff(names(s), c("outcome", "exposure")), paste0("sensitivity_", setdiff(names(s), c("outcome", "exposure"))))
cmp <- merge(p, s, by = c("outcome", "exposure"), sort = FALSE)
cmp[, excluded_SNP_count := 11L]
cmp[, excluded_SNPs := paste(other11$SNP, collapse = ",")]
cmp[, absolute_beta_change := abs(sensitivity_beta - primary_beta)]
cmp[, relative_beta_change := fifelse(abs(primary_beta) > .Machine$double.eps,
                                      (sensitivity_beta - primary_beta) / abs(primary_beta), NA_real_)]
cmp[, direction_consistent := sign(sensitivity_beta) == sign(primary_beta)]
cmp[, nominal_significance_consistent := (sensitivity_P < 0.05) == (primary_P < 0.05)]
cmp[, FDR_significance_consistent := (sensitivity_FDR_q < 0.05) == (primary_FDR_q < 0.05)]
cmp[, conditional_F_change := sensitivity_conditional_F - primary_conditional_F]
cmp[, interpretation_status := fifelse(
  !direction_consistent, "DIRECTION_CHANGED",
  fifelse(!FDR_significance_consistent, "FDR_STATUS_CHANGED",
          fifelse(!nominal_significance_consistent, "NOMINAL_STATUS_CHANGED", "CONSISTENT"))
)]
setcolorder(cmp, c(
  "outcome", "exposure", "excluded_SNP_count", "excluded_SNPs",
  "primary_n_instruments", "sensitivity_n_instruments",
  "primary_beta", "sensitivity_beta", "absolute_beta_change", "relative_beta_change",
  "primary_SE", "sensitivity_SE", "primary_CI_lower", "primary_CI_upper",
  "sensitivity_CI_lower", "sensitivity_CI_upper", "primary_P", "sensitivity_P",
  "primary_FDR_q", "sensitivity_FDR_q", "direction_consistent",
  "nominal_significance_consistent", "FDR_significance_consistent",
  "primary_conditional_F", "sensitivity_conditional_F", "conditional_F_change",
  "primary_Q", "sensitivity_Q", "primary_Q_df", "sensitivity_Q_df",
  "primary_Q_P", "sensitivity_Q_P", "primary_Q_FDR_q", "sensitivity_Q_FDR_q",
  "interpretation_status", "primary_model", "sensitivity_model"
))
fwrite(cmp, file.path(out, "MVMR_OMITTED_AXIS_11_SNP_SENSITIVITY.tsv"), sep = "\t")

cat(sprintf(
  "OMITTED_AXIS_SENSITIVITY_COMPLETE rows=%d direction_changes=%d nominal_changes=%d FDR_changes=%d\n",
  nrow(cmp), sum(!cmp$direction_consistent), sum(!cmp$nominal_significance_consistent),
  sum(!cmp$FDR_significance_consistent)
))
