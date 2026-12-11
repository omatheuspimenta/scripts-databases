#!/usr/bin/env Rscript
# Round 3, Reviewer 2 major comment 2.
# Refits the gene-detection mixed model with gene detection defined as TPM >= 1
# (alongside the original TPM > 0), recomputes model-adjusted predictions at the
# compendium median depth, recomputes the within-BioProject contrasts, and adds
# BioProject-level cluster-bootstrap CIs that do not rely on normal residuals.
#
#   Rscript sensitivity_tpm1_models.R [ANALYSIS_SET] [OUTDIR] [N_BOOT]
#
# Model and filters are identical to 4_comment/scripts/analyse_reference_bias.R.

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(lme4)
})

args   <- commandArgs(trailingOnly = TRUE)
ANN    <- if (length(args) >= 1) args[1] else "../4_comment/annotation/analysis_set.tsv"
OUT    <- if (length(args) >= 2) args[2] else "tables"
N_BOOT <- if (length(args) >= 3) as.integer(args[3]) else 1000
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
set.seed(20261208)

GROUP_LEVELS <- c("R570 (reference genotype)",
                  "Saccharum hybrid cultivar (non-R570)",
                  "Saccharum officinarum",
                  "Saccharum spontaneum",
                  "Tripidium arundinaceum (outgroup)")
RESPONSES <- c(gt0 = "genes_detected_gt0", ge1 = "genes_detected_ge1")
THRESH    <- c(gt0 = "TPM > 0", ge1 = "TPM >= 1")

ann <- read_tsv(ANN, show_col_types = FALSE) %>%
  mutate(species_group = factor(species_group, levels = GROUP_LEVELS),
         log_depth = log10(num_mapped),
         bioproject = factor(bioproject)) %>%
  filter(!is.na(percent_mapped), !is.na(num_mapped), num_mapped > 0)
model_df <- ann %>% filter(!is.na(fastqc_raw_avg_read_length)) %>% droplevels()
cat(sprintf("%d runs, %d BioProjects\n", nrow(model_df), n_distinct(model_df$bioproject)))

fit_model <- function(df, response) {
  form <- as.formula(paste(response,
    "~ species_group + log_depth + fastqc_raw_avg_read_length + (1 | bioproject)"))
  suppressMessages(suppressWarnings(
    lmer(form, data = df, REML = TRUE, control = lmerControl(optimizer = "bobyqa"))))
}

ref_depth <- median(ann$num_mapped, na.rm = TRUE)
med_len   <- median(model_df$fastqc_raw_avg_read_length, na.rm = TRUE)
predict_pct <- function(m) {
  lv <- levels(model.frame(m)$species_group)
  newd <- data.frame(species_group = factor(lv, levels = lv),
                     log_depth = log10(ref_depth),
                     fastqc_raw_avg_read_length = med_len)
  p <- predict(m, newdata = newd, re.form = NA)
  setNames(100 * p / p[lv == GROUP_LEVELS[1]], lv)
}

# ── point estimates + Wald CIs, both thresholds ──────────────────────────────
models <- lapply(RESPONSES, function(r) fit_model(model_df, r))
fixed <- bind_rows(lapply(names(RESPONSES), function(k) {
  m  <- models[[k]]
  ci <- confint(m, method = "Wald", parm = "beta_")
  data.frame(threshold = THRESH[[k]], term = names(fixef(m)),
             estimate = fixef(m), wald_low = ci[, 1], wald_high = ci[, 2])
}))
icc <- bind_rows(lapply(names(RESPONSES), function(k) {
  vc <- as.data.frame(VarCorr(models[[k]]))
  vp <- vc$vcov[vc$grp == "bioproject"]; vr <- vc$vcov[vc$grp == "Residual"]
  data.frame(threshold = THRESH[[k]], icc_bioproject = vp / (vp + vr))
}))
preds <- bind_rows(lapply(names(RESPONSES), function(k) {
  m <- models[[k]]; lv <- levels(model.frame(m)$species_group)
  newd <- data.frame(species_group = factor(lv, levels = lv),
                     log_depth = log10(ref_depth), fastqc_raw_avg_read_length = med_len)
  p <- predict(m, newdata = newd, re.form = NA)
  data.frame(threshold = THRESH[[k]], species_group = lv,
             genes_predicted = round(p), pct_of_R570 = round(100 * p / p[1], 1))
}))

# ── BioProject cluster bootstrap ─────────────────────────────────────────────
# Resample whole BioProjects with replacement (duplicates get new IDs so each copy
# keeps its own random intercept). Groups absent from a resample are NA there;
# the number of resamples that estimated each group is reported.
projects <- levels(model_df$bioproject)
by_proj  <- split(model_df, model_df$bioproject)
boot_one <- function(b) {
  pick <- sample(projects, length(projects), replace = TRUE)
  d <- bind_rows(lapply(seq_along(pick), function(i)
         mutate(by_proj[[pick[i]]], bioproject = paste0(pick[i], "_", i)))) %>%
       mutate(bioproject = factor(bioproject)) %>% droplevels()
  if (!"R570 (reference genotype)" %in% d$species_group) return(NULL)
  bind_rows(lapply(names(RESPONSES), function(k) {
    m <- tryCatch(fit_model(d, RESPONSES[[k]]), error = function(e) NULL)
    if (is.null(m)) return(NULL)
    fe <- fixef(m); pc <- predict_pct(m)
    sg <- grep("^species_group", names(fe), value = TRUE)
    bind_rows(
      data.frame(b = b, threshold = THRESH[[k]], quantity = "estimate",
                 term = sg, value = fe[sg]),
      data.frame(b = b, threshold = THRESH[[k]], quantity = "pct_of_R570",
                 term = names(pc), value = pc))
  }))
}
cat(sprintf("bootstrap: %d resamples of %d BioProjects\n", N_BOOT, length(projects)))
boot <- bind_rows(lapply(seq_len(N_BOOT), function(b) {
  if (b %% 100 == 0) cat("  ", b, "\n"); boot_one(b) }))
write_tsv(boot, file.path(OUT, "bootstrap_draws.tsv.gz"))

boot_ci <- boot %>% group_by(threshold, quantity, term) %>%
  summarise(n_resamples = n(),
            boot_low = quantile(value, .025, na.rm = TRUE),
            boot_high = quantile(value, .975, na.rm = TRUE), .groups = "drop")

# ── within-BioProject contrasts at both thresholds ───────────────────────────
within <- bind_rows(lapply(names(RESPONSES), function(k) {
  r <- RESPONSES[[k]]
  ann %>% group_by(bioproject) %>% filter(n_distinct(species_group) > 1) %>% ungroup() %>%
    group_by(bioproject, species_group) %>%
    summarise(n = n(), genes = median(.data[[r]], na.rm = TRUE), .groups = "drop") %>%
    group_by(bioproject) %>%
    mutate(baseline = as.character(species_group)[which.min(match(species_group, GROUP_LEVELS))],
           genes_baseline = genes[which.min(match(species_group, GROUP_LEVELS))]) %>%
    ungroup() %>% filter(as.character(species_group) != baseline) %>%
    mutate(threshold = THRESH[[k]], delta_genes = round(genes - genes_baseline),
           pct_of_baseline = round(100 * genes / genes_baseline, 1))
}))

# ── assemble ─────────────────────────────────────────────────────────────────
est <- fixed %>% filter(grepl("^species_group", term)) %>%
  left_join(filter(boot_ci, quantity == "estimate") %>% select(-quantity),
            by = c("threshold", "term")) %>%
  mutate(term = sub("^species_group", "", term),
         across(c(estimate, wald_low, wald_high, boot_low, boot_high), round))
pct <- preds %>%
  left_join(filter(boot_ci, quantity == "pct_of_R570") %>% select(-quantity),
            by = c("threshold", "species_group" = "term")) %>%
  mutate(across(c(boot_low, boot_high), ~round(.x, 1)))

write_tsv(est,    file.path(OUT, "SupplementaryTable35A_group_differences_vs_R570.tsv"))
write_tsv(pct,    file.path(OUT, "SupplementaryTable35B_model_adjusted_predictions.tsv"))
write_tsv(within, file.path(OUT, "SupplementaryTable35C_within_bioproject_detection.tsv"))
write_tsv(icc %>% mutate(icc_bioproject = round(icc_bioproject, 3)),
          file.path(OUT, "SupplementaryTable35D_bioproject_variance_share.tsv"))

cat("\n== species-group differences from R570 (genes) ==\n"); print(as.data.frame(est), row.names = FALSE)
cat("\n== model-adjusted predictions (% of R570) ==\n");      print(as.data.frame(pct), row.names = FALSE)
cat("\n== within-BioProject ==\n")
print(as.data.frame(within %>% select(threshold, bioproject, species_group, n, baseline,
                                      delta_genes, pct_of_baseline)), row.names = FALSE)
cat("\ndone\n")
