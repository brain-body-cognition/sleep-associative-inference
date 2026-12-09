#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(brms)
  library(flextable)
  library(ggplot2)
  library(here)
  library(knitr)
  library(patchwork)
  library(yaml)
})

root <- here::here()
fits_dir <- here::here("outputs", "models")
fig_dir <- here::here("outputs", "figures", "publication")
tbl_dir <- here::here("outputs", "tables", "publication")
summary_yml <- yaml::read_yaml(here::here("outputs", "summary.yml"))
summary_dir <- here::here("outputs", "summaries")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

require_fit <- function(filename) {
  path <- file.path(fits_dir, filename)
  if (!file.exists(path)) stop("Missing brms fit: ", path)
  fit <- readRDS(path)
  if (!inherits(fit, "brmsfit")) stop("Not a brmsfit: ", path)
  # Validate fitted model terms before emitting supplementary tables.
  fe_names <- try(rownames(brms::fixef(fit)), silent = TRUE)
  if (!inherits(fe_names, "try-error") && length(fe_names)) {
    if (any(grepl("tod_(sin|cos)", fe_names))) {
      stop(
        "Legacy time-of-day covariates detected in fit '", filename, "'. ",
        "Refit the brms models from the current registry, then rerun brms supplementary asset emission."
      )
    }
  }
  fit
}

is_or_scale <- function(fit) {
  fam <- fit$family$family
  link <- fit$family$link
  (fam %in% c("bernoulli", "cumulative")) && (link %in% c("logit", "logit"))
}

pretty_param <- function(x) {
  raw <- x
  x <- sub("^b_", "", x)
  x <- gsub("_", " ", x, fixed = TRUE)
  x <- gsub(":", " × ", x, fixed = TRUE)

  # brms sometimes appends a response index digit to term names (e.g., `group_f21`,
  # `tod_sin1`, `type_f11`). Strip only where it represents an appended index,
  # not where the digit is part of factor coding (e.g., `time_f1`, `pair_f1`).
  x <- sub("(group f2)\\d+$", "\\1", x)
  x <- sub("(type f[12])\\d+$", "\\1", x)
  x <- sub("(tod (sin|cos))\\d+$", "\\1", x)
  x <- gsub("group f2", "Group", x, fixed = TRUE)
  x <- gsub("group fSleep", "Group", x, fixed = TRUE)

  x <- gsub("time f1", "Time", x, fixed = TRUE)
  x <- gsub("pair f1", "Pair", x, fixed = TRUE)

  x <- gsub("tod sin", "Time of day (sin)", x, fixed = TRUE)
  x <- gsub("tod cos", "Time of day (cos)", x, fixed = TRUE)

  x <- gsub("type f1", "A–B trial-type contrast", x, fixed = TRUE)
  x <- gsub("type f2", "B–C trial-type contrast", x, fixed = TRUE)

  if (identical(raw, x)) x else x
}

format_num <- function(x) sprintf("%.2f", as.numeric(x))

format_ratio <- function(x) sprintf("%.2f", as.numeric(x))

ratio_cri_str <- function(mid, lo, hi) {
  paste0(format_ratio(mid), " [", format_ratio(lo), ", ", format_ratio(hi), "]")
}

summ_ratio <- function(log_draws) {
  ratio_draws <- exp(as.numeric(log_draws))
  mid <- stats::median(ratio_draws, na.rm = TRUE)
  lo <- stats::quantile(ratio_draws, 0.025, na.rm = TRUE, names = FALSE)
  hi <- stats::quantile(ratio_draws, 0.975, na.rm = TRUE, names = FALSE)
  list(
    ratio = mid,
    lo = lo,
    hi = hi,
    ratio_cri_str = ratio_cri_str(mid, lo, hi)
  )
}

summ_fit_diag <- function(fit) {
  summ <- try(posterior::summarise_draws(posterior::as_draws_df(fit)), silent = TRUE)
  if (inherits(summ, "try-error")) {
    summ <- tryCatch(fit$fit$summary(), error = function(e) NULL)
    if (is.null(summ)) {
      summ <- as.data.frame(rstan::summary(fit$fit)$summary)
      names(summ) <- sub("^Rhat$", "rhat", names(summ))
      names(summ) <- sub("^n_eff$", "ess_bulk", names(summ))
      if (!"ess_tail" %in% names(summ)) summ$ess_tail <- NA_real_
    }
  }
  np <- brms::nuts_params(fit)
  ess_tail_min <- if (all(is.na(summ$ess_tail))) NA_real_ else min(summ$ess_tail, na.rm = TRUE)
  list(
    rhat_max = max(summ$rhat, na.rm = TRUE),
    ess_bulk_min = min(summ$ess_bulk, na.rm = TRUE),
    ess_tail_min = ess_tail_min,
    n_divergent = sum(np$Parameter == "divergent__" & np$Value == 1L, na.rm = TRUE)
  )
}

summ_primary_diagnostics <- function(fits) {
  diagnostics <- lapply(fits, summ_fit_diag)
  rhat_values <- vapply(diagnostics, function(x) x$rhat_max, numeric(1))
  ess_bulk_values <- vapply(diagnostics, function(x) x$ess_bulk_min, numeric(1))
  divergent_values <- vapply(diagnostics, function(x) x$n_divergent, numeric(1))

  if (any(!is.finite(rhat_values)) || any(!is.finite(ess_bulk_values)) || any(!is.finite(divergent_values))) {
    stop("Primary model diagnostics contain non-finite R-hat, bulk ESS, or divergence values.")
  }

  rhat_max <- max(rhat_values)
  ess_bulk_min <- min(ess_bulk_values)
  n_divergent <- sum(divergent_values)

  list(
    model_count = length(fits),
    rhat_max = rhat_max,
    rhat_max_str = sprintf("%.3f", rhat_max),
    ess_bulk_min = ess_bulk_min,
    ess_bulk_min_str = format(round(ess_bulk_min), big.mark = ",", scientific = FALSE),
    n_divergent = n_divergent,
    n_divergent_str = format(n_divergent, big.mark = ",", scientific = FALSE),
    by_model = diagnostics
  )
}

summ_b_terms <- function(fit) {
  ps <- brms::posterior_summary(fit, robust = TRUE, probs = c(0.025, 0.975))
  df <- data.frame(
    param = rownames(ps),
    median = ps[, "Estimate"],
    lo = ps[, "Q2.5"],
    hi = ps[, "Q97.5"],
    stringsAsFactors = FALSE
  )
  df <- df[grepl("^b_", df$param), , drop = FALSE]
  df <- df[df$param != "b_Intercept", , drop = FALSE]
  df
}

# ------------------------------------------------------------------
# Supplementary Figure S1: Posterior predictive checks (multi-panel)
# ------------------------------------------------------------------
fit_direct <- require_fit("h1_max_brms.rds")
fit_ac <- require_fit("h2_ac_brms.rds")
fit_rt <- require_fit("h7_rt_choice_gaussian.rds")
fit_source_ppc <- require_fit("h4_source_cumulative.rds")
fit_source_h4 <- require_fit("h4_source_ac_cumulative.rds")
fit_banino <- require_fit("banino_monotonic.rds")
fit_gating <- require_fit("h6_gating_min_brms.rds")
fit_inference <- require_fit("h5_inference_brms.rds")

ndraws <- if (tolower(Sys.getenv("BRMS_SMOKE", unset = "0")) %in% c("1", "true", "yes")) 20 else 50
ppc_seed <- as.integer(Sys.getenv("BRMS_PPC_SEED", "202503"))
set.seed(ppc_seed)

p1 <- brms::pp_check(fit_direct, ndraws = ndraws) + ggtitle("Direct accuracy (H1)")
p2 <- brms::pp_check(fit_ac, ndraws = ndraws) + ggtitle("A–C accuracy (H2)")
p3 <- brms::pp_check(fit_rt, type = "dens_overlay", ndraws = ndraws) + ggtitle("Choice RT (H3)")
p4 <- brms::pp_check(fit_source_ppc, ndraws = ndraws) + ggtitle("Source ratings (H4)")

strip_title <- function(p) {
  p + labs(title = NULL, subtitle = NULL, caption = NULL) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank()
    )
}

p1 <- strip_title(p1)
p2 <- strip_title(p2)
p3 <- strip_title(p3)
p4 <- strip_title(p4)

ppc <- (p1 | p2) / (p3 | p4) + patchwork::plot_annotation(tag_levels = "A")
ppc_path <- file.path(fig_dir, "fig_ppc_model_families.png")
ggsave(filename = ppc_path, plot = ppc, width = 10, height = 7, dpi = 300)

primary_diagnostics <- summ_primary_diagnostics(list(
  direct_accuracy = fit_direct,
  ac_accuracy = fit_ac,
  choice_rt = fit_rt,
  source_ratings = fit_source_ppc
))
primary_diagnostics_path <- file.path(summary_dir, "primary_model_diagnostics.yml")
yaml::write_yaml(primary_diagnostics, primary_diagnostics_path)

model_nobs <- function(fit) {
  n <- nrow(fit$data)
  if (!is.finite(n) || n < 1L) stop("Could not determine fitted observation count for ", deparse(fit$formula$formula))
  n
}

model_diag_payload <- function(model, fit) {
  d <- summ_fit_diag(fit)
  list(
    model = model,
    observations = format(model_nobs(fit), big.mark = ",", scientific = FALSE),
    rhat_max = sprintf("%.3f", d$rhat_max),
    ess_bulk_min = format(round(d$ess_bulk_min), big.mark = ",", scientific = FALSE),
    divergences = as.integer(d$n_divergent)
  )
}

fixed_effect_diag_payload <- function(fit, term) {
  draws_summary <- posterior::summarise_draws(posterior::as_draws_df(fit))
  variable <- if (grepl("^(b_|bsp_|simo_)", term)) term else paste0("b_", term)
  row <- draws_summary[draws_summary$variable == variable, , drop = FALSE]
  if (nrow(row) != 1L) stop("Missing posterior diagnostic for ", variable)
  list(
    variable = variable,
    rhat = as.numeric(row$rhat),
    rhat_str = sprintf("%.3f", as.numeric(row$rhat)),
    ess_bulk = as.numeric(row$ess_bulk),
    ess_bulk_str = format(round(as.numeric(row$ess_bulk)), big.mark = ",", scientific = FALSE)
  )
}

h4_group_term <- if ("group_fSleep" %in% rownames(brms::fixef(fit_source_h4))) {
  "group_fSleep"
} else if ("group_f2" %in% rownames(brms::fixef(fit_source_h4))) {
  "group_f2"
} else {
  matches <- grep("^group_f", rownames(brms::fixef(fit_source_h4)), value = TRUE)
  if (length(matches)) matches[1] else stop("No H4 group coefficient found")
}

supplement_diagnostics <- list(
  models = list(
    model_diag_payload("H1 direct accuracy", fit_direct),
    model_diag_payload("H2 A–C accuracy", fit_ac),
    model_diag_payload("H3 choice RT", fit_rt),
    model_diag_payload("H4 A–C source rating", fit_source_h4),
    model_diag_payload("H5 source attribution", fit_banino),
    model_diag_payload("H6 premise count", fit_inference),
    model_diag_payload("H6 weakest premise strength", fit_gating)
  ),
  h4_ac_focal_group = fixed_effect_diag_payload(fit_source_h4, h4_group_term),
  h6b_focal_effects = list(
    premise_count = fixed_effect_diag_payload(fit_inference, "bsp_modirect_correct_count_mo"),
    premise_count_x_group = fixed_effect_diag_payload(fit_inference, "bsp_modirect_correct_count_mo:group_f2")
  )
)
supplement_diagnostics_path <- file.path(summary_dir, "supplement_model_diagnostics.yml")
yaml::write_yaml(supplement_diagnostics, supplement_diagnostics_path)

# ------------------------------------------------------------------
# Supplementary Table S1: Fixed-effect summaries for primary models
# ------------------------------------------------------------------
models <- list(
  list(id = "H1: Direct accuracy", fit = fit_direct),
  list(id = "H2: A–C accuracy", fit = fit_ac),
  list(id = "H3: Choice RT", fit = fit_rt),
  list(id = "H4: A–C source ratings", fit = fit_source_h4)
)

rows <- list()
for (m in models) {
  df <- summ_b_terms(m$fit)
  or_scale <- is_or_scale(m$fit)
  is_threshold <- grepl("^b_Intercept\\[", df$param)
  is_fixed <- !is_threshold

  scale <- rep("b", nrow(df))
  if (or_scale) {
    scale[is_fixed] <- "OR"
    df$median[is_fixed] <- exp(df$median[is_fixed])
    df$lo[is_fixed] <- exp(df$lo[is_fixed])
    df$hi[is_fixed] <- exp(df$hi[is_fixed])
  }
  scale[is_threshold] <- "Threshold"

  out <- data.frame(
    Model = m$id,
    Parameter = vapply(df$param, pretty_param, character(1)),
    Scale = scale,
    Median = vapply(df$median, format_num, character(1)),
    `95% CrI` = paste0("[", vapply(df$lo, format_num, character(1)), ", ", vapply(df$hi, format_num, character(1)), "]"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  rows[[length(rows) + 1]] <- out
}

require_summary_effect <- function(path) {
  node <- summary_yml
  for (part in path) {
    node <- node[[part]]
    if (is.null(node)) stop("Missing summary effect: ", paste(path, collapse = "."))
  }
  required <- c("or", "lo", "hi")
  if (!all(required %in% names(node))) {
    stop("Summary effect lacks OR/CrI fields: ", paste(path, collapse = "."))
  }
  node
}

summary_or_row <- function(model, parameter, path) {
  effect <- require_summary_effect(path)
  data.frame(
    Model = model,
    Parameter = parameter,
    Scale = "OR",
    Median = format_num(effect$or),
    `95% CrI` = paste0("[", format_num(effect$lo), ", ", format_num(effect$hi), "]"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

summary_rows <- do.call(rbind, list(
  summary_or_row(
    "H5: A–C by source attribution",
    "A–B source rating",
    c("brms", "banino", "ab_src_linear")
  ),
  summary_or_row(
    "H5: A–C by source attribution",
    "B–C source rating",
    c("brms", "banino", "bc_src_linear")
  ),
  summary_or_row(
    "H5: A–C by source attribution",
    "A–B source rating × Group",
    c("brms", "banino", "ab_src_x_sleep")
  ),
  summary_or_row(
    "H5: A–C by source attribution",
    "B–C source rating × Group",
    c("brms", "banino", "bc_src_x_sleep")
  ),
  summary_or_row(
    "H6: A–C by premise count",
    "Premise count",
    c("brms", "inference", "direct_count_main")
  ),
  summary_or_row(
    "H6: A–C by premise count",
    "Premise count × Group",
    c("brms", "inference", "direct_count_x_sleep")
  ),
  summary_or_row(
    "H6: A–C by weakest premise strength",
    "Weakest premise strength",
    c("brms", "gating", "weakest_strength")
  ),
  summary_or_row(
    "H6: A–C by weakest premise strength",
    "Weakest premise strength × Group",
    c("brms", "gating", "weakest_strength_x_sleep")
  )
))

tab <- rbind(do.call(rbind, rows), summary_rows)
tab_path_rds <- file.path(tbl_dir, "tbl_s1_fixed_effects.ft.rds")
tab_path_md <- file.path(tbl_dir, "tbl_s1_fixed_effects.md")

make_display_tab <- function(tab) {
  rows <- list()
  for (model in unique(tab$Model)) {
    df <- tab[tab$Model == model, , drop = FALSE]
    rows[[length(rows) + 1]] <- data.frame(
      Parameter = model,
      Scale = "",
      Median = "",
      `95% CrI` = "",
      row_type = "model",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    rows[[length(rows) + 1]] <- data.frame(
      Parameter = df$Parameter,
      Scale = df$Scale,
      Median = df$Median,
      `95% CrI` = df[["95% CrI"]],
      row_type = "estimate",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }
  do.call(rbind, rows)
}

tab_display <- make_display_tab(tab)
model_rows <- which(tab_display$row_type == "model")
tab_display$row_type <- NULL

ft <- flextable::flextable(tab_display)
ft <- flextable::theme_apa(ft)
for (i in model_rows) {
  ft <- flextable::merge_at(ft, i = i, j = 1:4, part = "body")
}
ft <- flextable::bold(ft, i = model_rows, bold = TRUE, part = "body")
ft <- flextable::align(ft, i = model_rows, align = "left", part = "body")
ft <- flextable::align(ft, j = c("Scale", "Median", "95% CrI"), align = "center", part = "all")
ft <- flextable::valign(ft, valign = "top", part = "all")
ft <- flextable::width(ft, j = "Parameter", width = 3.7)
ft <- flextable::width(ft, j = "Scale", width = 0.85)
ft <- flextable::width(ft, j = "Median", width = 0.65)
ft <- flextable::width(ft, j = "95% CrI", width = 1.0)
ft <- flextable::set_table_properties(ft, layout = "fixed", width = 1)
saveRDS(ft, tab_path_rds)

md <- knitr::kable(tab_display, format = "pipe", row.names = FALSE)
writeLines(as.character(md), con = tab_path_md, sep = "\n")

cat("✓ Wrote ", ppc_path, "\n", sep = "")
cat("✓ Wrote ", primary_diagnostics_path, "\n", sep = "")
cat("✓ Wrote ", supplement_diagnostics_path, "\n", sep = "")
cat("✓ Wrote ", tab_path_rds, "\n", sep = "")
cat("✓ Wrote ", tab_path_md, "\n", sep = "")
