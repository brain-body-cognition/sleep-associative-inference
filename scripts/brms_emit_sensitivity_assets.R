#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(brms)
  library(posterior)
  library(dplyr)
  library(yaml)
})
options(contrasts = c("contr.sum", "contr.poly"))
source("R/summarise_fits.R")
source("R/utils_summaries.R")

ids <- c("h7_rt_choice_correct_gaussian", "h1_sss_brms", "h2_sss_brms")
fits_dir <- "outputs/models"
for (subdir in c("brms_summary", "brms_preds", "brms_stan", "loo")) {
  dir.create(file.path(fits_dir, subdir), recursive = TRUE, showWarnings = FALSE)
}
dir.create("outputs/summaries", recursive = TRUE, showWarnings = FALSE)
summary_path <- "outputs/summary.yml"
sumy <- yaml::read_yaml(summary_path)
original <- sumy
# Software versions and input counts recorded when the models were fitted.
recorded <- yaml::read_yaml("outputs/summaries/sensitivity_diagnostics.yml")
preflight <- list(versions = recorded$versions, counts = recorded$data_preflight$counts,
                  missing_sss = recorded$data_preflight$missing_sss)
report <- list(versions = preflight$versions,
               data_preflight = list(counts = preflight$counts,
                                     missing_sss = as.data.frame(preflight$missing_sss)),
               models = list())

summ_est <- function(x) {
  stopifnot(all(is.finite(x)))
  list(est = median(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)))
}
summ_b <- function(x) {
  out <- summ_est(x)
  format_b <- function(value) num(if (abs(value) < .005) 0 else value, 2)
  out$b_cri_str <- sprintf("*b* = %s, 95%% CrI [%s, %s]",
                          format_b(out$est), format_b(out$lo), format_b(out$hi))
  out
}
summ_or <- function(x) {
  out <- summ_est(x)
  names(out)[1] <- "or"
  out$or_cri_str <- or_cri_str(out$or, out$lo, out$hi)
  out
}
summ_pp <- function(x) {
  out <- summ_est(x)
  out$pp_cri_str <- paste0(num(out$est, 1), " percentage points, 95% CrI [",
                         num(out$lo, 1), ", ", num(out$hi, 1), "]")
  out
}
joint_predictions <- function(fit, nd) {
  for (col in intersect(names(nd), names(fit$data))) {
    if (is.factor(fit$data[[col]])) {
      nd[[col]] <- factor(nd[[col]], levels = levels(fit$data[[col]]))
      contrasts(nd[[col]]) <- contrasts(fit$data[[col]])
    }
  }
  # One call retains identical posterior draw IDs across all cells and contrasts.
  draws <- brms::posterior_epred(fit, newdata = nd, re_formula = NA)
  stopifnot(ncol(draws) == nrow(nd), all(is.finite(draws)))
  preds <- cbind(nd, data.frame(mean = colMeans(draws),
                               q025 = apply(draws, 2, quantile, .025),
                               q975 = apply(draws, 2, quantile, .975)))
  list(nd = nd, draws = draws, preds = preds)
}
odds <- function(p) p / (1 - p)

for (id in ids) {
  message("SUMMARISING ", id)
  fit <- readRDS(file.path(fits_dir, paste0(id, ".rds")))
  stopifnot(inherits(fit, "brmsfit"), methods::is(fit$fit, "stanfit"))
  pars <- posterior::as_draws_df(fit)
  convergence <- posterior::summarise_draws(pars)
  nuts <- brms::nuts_params(fit)
  sampler <- fit$fit@stan_args[[1]]
  max_depth <- as.integer(sampler$max_depth)
  stopifnot(length(max_depth) == 1L, is.finite(max_depth))
  diag <- list(rhat_max = max(convergence$rhat, na.rm = TRUE),
               ess_bulk_min = min(convergence$ess_bulk, na.rm = TRUE),
               ess_tail_min = min(convergence$ess_tail, na.rm = TRUE),
               n_divergent = sum(nuts$Parameter == "divergent__" & nuts$Value == 1),
               n_treedepth_hits = sum(nuts$Parameter == "treedepth__" & nuts$Value >= max_depth),
               max_treedepth = max_depth)
  diag$flagged <- diag$rhat_max > 1.01 || diag$n_divergent > 0 ||
    diag$ess_bulk_min < 400 || diag$n_treedepth_hits > 0
  print(diag)
  stopifnot(as.character(fit$version$brms) == preflight$versions$brms,
            as.character(fit$version$cmdstan) == preflight$versions$CmdStan)
  sampling <- list(chains = length(fit$fit@stan_args), iter = sampler$iter,
                   warmup = sampler$warmup, adapt_delta = sampler$delta,
                   max_treedepth = max_depth, threads = as.integer(sampler$num_threads),
                   seed = as.integer(sampler$seed))
  term_names <- rownames(brms::fixef(fit))
  if (id == "h7_rt_choice_correct_gaussian") {
    pred <- joint_predictions(fit, expand.grid(group_f = c("Wake", "Sleep"),
                                              type_f = c("ab", "bc", "ac"),
                                              stringsAsFactors = FALSE))
    at <- function(g, t) pred$draws[, which(pred$nd$group_f == g & pred$nd$type_f == t)]
    ab_w <- at("Wake", "ab"); bc_w <- at("Wake", "bc"); ac_w <- at("Wake", "ac")
    ab_s <- at("Sleep", "ab"); bc_s <- at("Sleep", "bc"); ac_s <- at("Sleep", "ac")
    sumy$brms$rt$choice_correct <- list(
      bc_vs_ab = summ_b(((bc_w - ab_w) + (bc_s - ab_s)) / 2),
      ac_vs_bc = summ_b(((ac_w - bc_w) + (ac_s - bc_s)) / 2),
      ac_vs_ab_x_sleep = summ_b((ac_s - ab_s) - (ac_w - ab_w)),
      ac_vs_bc_x_sleep = summ_b((ac_s - bc_s) - (ac_w - bc_w)),
      ac_vs_direct_mean_x_sleep = summ_b((ac_s - (ab_s + bc_s) / 2) -
                                          (ac_w - (ab_w + bc_w) / 2)),
      prediction = list(scale = "log1p(reaction_time)", random_effects = "zero",
                        group_averaging = "equal", joint_posterior_draws = nrow(pred$draws)))
    terms <- do.call(rbind, lapply(term_names, function(term) {
      x <- pars[[paste0("b_", term)]]
      cbind(data.frame(term = term, scale = "log1p_rt"), as.data.frame(summ_est(x)))
    }))
  } else {
    # brms retains formula columns only; the validated preparation records the raw centre.
    sss_mean <- preflight$counts[[id]]$sss_mean
    ratings <- if (id == "h1_sss_brms") {
      distinct(fit$data, id, time_f, sss_c)
    } else {
      distinct(fit$data, id, sss_c)
    }
    stopifnot(length(sss_mean) == 1L, is.finite(sss_mean),
              abs(mean(ratings$sss_c)) < 1e-10,
              nrow(fit$data) == preflight$counts[[id]]$trials)
    prediction_info <- list(sss_c = 0, sss_observed_mean = sss_mean,
                            random_effects = "zero", joint_posterior_draws = nrow(pars))
    if (id == "h1_sss_brms") {
      pred <- joint_predictions(fit, expand.grid(group_f = c("Wake", "Sleep"),
                                                time_f = c("T1", "T2"), pair_f = c("ab", "bc"),
                                                sss_c = 0, stringsAsFactors = FALSE))
      at <- function(g, t) rowMeans(pred$draws[, pred$nd$group_f == g & pred$nd$time_f == t,
                                             drop = FALSE])
      w1 <- at("Wake", "T1"); w2 <- at("Wake", "T2")
      s1 <- at("Sleep", "T1"); s2 <- at("Sleep", "T2")
      interaction <- term_names[vapply(strsplit(term_names, ":", fixed = TRUE),
                                      function(x) length(x) == 2L && "sss_c" %in% x &&
                                        any(grepl("^time_f", x)), logical(1))]
      stopifnot(length(interaction) == 1L)
      slope <- pars$b_sss_c
      slope_time <- pars[[paste0("b_", interaction)]]
      time_contrasts <- contrasts(fit$data$time_f)[, 1]
      sumy$brms$direct_sss <- list(
        grp_time = summ_or((odds(s2) / odds(s1)) / (odds(w2) / odds(w1))),
        sss_c = c(summ_or(exp(slope)), list(coefficient_key = "sss_c")),
        sss_c_x_time = c(summ_or(exp(slope_time)), list(coefficient_key = interaction)),
        sss_OR_by_time = lapply(setNames(c("T1", "T2"), c("T1", "T2")),
                               function(t) summ_or(exp(slope + time_contrasts[t] * slope_time))),
        forgetting_pp = list(Wake = summ_pp((w1 - w2) * 100),
                             Sleep = summ_pp((s1 - s2) * 100),
                             sleep_minus_wake = summ_pp(((s1 - s2) - (w1 - w2)) * 100)),
        prediction = c(prediction_info, list(pair_averaging = "equal", time_coding = as.list(time_contrasts),
                       grp_time_definition = "(T2/T1 odds ratio in Sleep) / (T2/T1 odds ratio in Wake), after equal averaging of AB/BC probabilities")))
    } else {
      pred <- joint_predictions(fit, data.frame(group_f = c("Wake", "Sleep"), sss_c = 0))
      sumy$brms$indirect_sss <- list(
        group_OR = summ_or(odds(pred$draws[, 2]) / odds(pred$draws[, 1])),
        sss_c = c(summ_or(exp(pars$b_sss_c)), list(coefficient_key = "sss_c")),
        prediction = prediction_info)
    }
    terms <- summarise_brms_terms(fit, term_names, scale = "OR")
  }
  saveRDS(pred$preds, file.path(fits_dir, "brms_preds", paste0(id, "_preds.rds")))
  model_summary <- list(diag = diag, preds = pred$preds, terms = terms)
  saveRDS(model_summary,
          file.path(fits_dir, "brms_summary", paste0(id, "_summary.rds")))
  if (id == "h7_rt_choice_correct_gaussian") {
    saveRDS(model_summary, file.path(fits_dir, "brms_summary", paste0(id, "_fit_summary.rds")))
  }
  writeLines(trimws(brms::stancode(fit), which = "right"),
             file.path(fits_dir, "brms_stan", paste0(id, ".stan")))
  message("LOO ", id)
  lo <- brms::loo(fit, cores = 4)
  k <- loo::pareto_k_values(lo)
  loo_summary <- list(elpd_loo = unname(lo$estimates["elpd_loo", "Estimate"]),
                      se_elpd_loo = unname(lo$estimates["elpd_loo", "SE"]),
                      looic = unname(lo$estimates["looic", "Estimate"]),
                      p_loo = unname(lo$estimates["p_loo", "Estimate"]), n = nrow(fit$data),
                      pareto_k_max = max(k), pareto_k_gt_0_7 = sum(k > .7),
                      pareto_k_gt_1 = sum(k > 1))
  saveRDS(loo_summary, file.path(fits_dir, "loo", paste0(id, "_loo.rds")))
  meta_path <- file.path(fits_dir, paste0(id, ".yml"))
  meta <- yaml::read_yaml(meta_path)
  meta[names(diag)] <- diag
  meta$participants <- n_distinct(fit$data$id)
  meta$trials <- nrow(fit$data)
  meta$versions <- preflight$versions
  meta$sampling <- sampling
  yaml::write_yaml(meta, meta_path)
  sumy$brms[[id]] <- diag
  report$models[[id]] <- list(participants = meta$participants, trials = meta$trials,
                              diagnostics = diag, sampling = sampling, loo = loo_summary)
  rm(fit, pars, convergence, nuts, pred, lo)
  gc()
}
# Preserve every existing primary summary and unrelated key exactly as read.
strip_sensitivity <- function(x) {
  x$brms[ids] <- NULL
  x$brms$direct_sss <- NULL
  x$brms$indirect_sss <- NULL
  x$brms$rt$choice_correct <- NULL
  x
}
stopifnot(identical(strip_sensitivity(original), strip_sensitivity(sumy)))
yaml::write_yaml(report, "outputs/summaries/sensitivity_diagnostics.yml")
yaml::write_yaml(sumy, summary_path)
message("Sensitivity assets emitted; primary summary values preserved.")
