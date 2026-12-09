summarise_pd <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA_real_)
  mean(x > 0, na.rm = TRUE)
}

summarise_rope <- function(x, low, high) {
  if (is.null(x) || length(x) == 0) return(NA_real_)
  mean(x >= low & x <= high, na.rm = TRUE)
}

# Get posterior draws for a named fixed-effect term from a brmsfit
brms_draws_for_term <- function(fit, term) {
  stopifnot(inherits(fit, "brmsfit"))
  dr <- posterior::as_draws_df(fit)
  # brms names fixed effects as b_<term>
  nm <- paste0("b_", term)
  if (!nm %in% names(dr)) return(numeric(0))
  as.numeric(dr[[nm]])
}

# Summarise a set of fixed-effect terms with PD and ROPE
summarise_brms_terms <- function(fit, terms, rope = c(-0.09531, 0.09531), scale = c("logit", "OR")) {
  scale <- match.arg(scale)
  out <- lapply(terms, function(t) {
    draws <- brms_draws_for_term(fit, t)
    if (scale == "OR") {
      or_draws <- exp(draws)
      med <- stats::median(or_draws, na.rm = TRUE)
      ci <- stats::quantile(or_draws, probs = c(0.025, 0.975), na.rm = TRUE)
      pd <- summarise_pd(draws)
      rope_p <- summarise_rope(or_draws, low = 0.90, high = 1.10)
      data.frame(term = t, median = med, ci_low = ci[[1]], ci_high = ci[[2]], pd = pd, rope_p = rope_p, scale = "OR")
    } else {
      med <- stats::median(draws, na.rm = TRUE)
      ci <- stats::quantile(draws, probs = c(0.025, 0.975), na.rm = TRUE)
      pd <- summarise_pd(draws)
      rope_p <- summarise_rope(draws, low = rope[1], high = rope[2])
      data.frame(term = t, median = med, ci_low = ci[[1]], ci_high = ci[[2]], pd = pd, rope_p = rope_p, scale = "logit")
    }
  })
  do.call(rbind, out)
}

# Predict on response scale for a grid over selected factors.
predict_brms_cells <- function(fit, factors = c("group_f", "time_f", "pair_f", "type_f"), nd = NULL, re_formula = NA) {
  stopifnot(inherits(fit, "brmsfit"))
  df <- fit$data
  facs <- intersect(factors, names(df))
  if (length(facs) == 0 && is.null(nd)) {
    stop("No factor columns in fit$data and no newdata provided")
  }
  if (is.null(nd)) {
    grids <- lapply(facs, function(f) if (is.factor(df[[f]])) levels(df[[f]]) else if (is.character(df[[f]])) sort(unique(df[[f]])) else sort(unique(df[[f]])))
    names(grids) <- facs
    nd <- do.call(expand.grid, c(grids, stringsAsFactors = FALSE))
  }
  # Add missing required columns with reference values from data where needed
  miss <- setdiff(names(fit$data), names(nd))
  if (length(miss)) {
    for (m in miss) {
      nd[[m]] <- if (is.factor(fit$data[[m]])) levels(fit$data[[m]])[1] else fit$data[[m]][1]
    }
  }
  # Get expected response draws marginalizing over REs
  smoke_env <- tolower(Sys.getenv("BRMS_SMOKE", unset = "0"))
  smoke_opt <- isTRUE(getOption("sleepgen.bayes.smoke", FALSE))
  smoke <- smoke_env %in% c("1", "true", "yes") || smoke_opt
  ndraws <- if (isTRUE(smoke)) 500 else 2000
  set.seed(20260608)
  ed <- try(tidybayes::add_epred_draws(nd, fit, re_formula = re_formula, ndraws = ndraws), silent = TRUE)
  if (inherits(ed, "try-error")) {
    fd <- tidybayes::add_fitted_draws(nd, fit, re_formula = re_formula, ndraws = ndraws)
  } else {
    fd <- ed
  }
  value_col <- intersect(c(".value", ".epred", ".prediction"), names(fd))
  if (length(value_col) == 0) {
    stop("Missing expected tidybayes prediction draw column.")
  }
  value_col <- value_col[1]
  by_cols <- intersect(factors, names(fd))
  agg <- fd |>
    dplyr::group_by(dplyr::across(dplyr::all_of(by_cols))) |>
    dplyr::summarise(
      mean = mean(.data[[value_col]], na.rm = TRUE),
      q025 = stats::quantile(.data[[value_col]], 0.025, na.rm = TRUE),
      q975 = stats::quantile(.data[[value_col]], 0.975, na.rm = TRUE),
      .groups = "drop"
    )
  as.data.frame(agg)
}

# High-level helper that returns a list with diagnostics + predictions + optional term summaries
summarise_brms_fit <- function(fit, terms = NULL, rope_or = c(0.90, 1.10)) {
  stopifnot(inherits(fit, "brmsfit"))
  # Diagnostics
  diag <- list(rhat_max = NA_real_, ess_bulk_min = NA_real_, ess_tail_min = NA_real_, n_divergent = NA_integer_)
  # Use posterior's current convergence summaries first so cmdstanr and rstan
  # fits are reported on the same diagnostic scale.
  backend_ok <- FALSE
  summ <- try(posterior::summarise_draws(posterior::as_draws_df(fit)), silent = TRUE)
  if (!inherits(summ, "try-error") && all(c("rhat", "ess_bulk", "ess_tail") %in% names(summ))) {
    diag$rhat_max <- suppressWarnings(max(summ$rhat, na.rm = TRUE))
    diag$ess_bulk_min <- suppressWarnings(min(summ$ess_bulk, na.rm = TRUE))
    diag$ess_tail_min <- suppressWarnings(min(summ$ess_tail, na.rm = TRUE))
    backend_ok <- TRUE
  }
  if (!backend_ok) {
    # cmdstanr backend
    s <- try(fit$fit$summary(), silent = TRUE)
    if (!inherits(s, "try-error") && is.data.frame(s) && all(c("rhat","ess_bulk","ess_tail") %in% names(s))) {
      diag$rhat_max <- suppressWarnings(max(s$rhat, na.rm = TRUE))
      diag$ess_bulk_min <- suppressWarnings(min(s$ess_bulk, na.rm = TRUE))
      diag$ess_tail_min <- suppressWarnings(min(s$ess_tail, na.rm = TRUE))
      backend_ok <- TRUE
    }
  }
  if (!backend_ok) {
    # rstan backend
    rs <- try(rstan::summary(fit$fit)$summary, silent = TRUE)
    if (!inherits(rs, "try-error") && is.matrix(rs) && all(c("Rhat","n_eff") %in% colnames(rs))) {
      diag$rhat_max <- suppressWarnings(max(rs[,"Rhat"], na.rm = TRUE))
      diag$ess_bulk_min <- suppressWarnings(min(rs[,"n_eff"], na.rm = TRUE))
      backend_ok <- TRUE
    }
  }
  np <- try(brms::nuts_params(fit), silent = TRUE)
  if (!inherits(np, "try-error") && length(np)) {
    diag$n_divergent <- sum(np$Parameter == "divergent__" & np$Value == 1L, na.rm = TRUE)
  }
  # Predictions on response scale for common factors
  preds <- predict_brms_cells(fit)
  term_tbl <- NULL
  if (!is.null(terms) && length(terms)) {
    term_tbl <- summarise_brms_terms(fit, terms, rope = log(rope_or))
  }
  list(diag = diag, preds = preds, terms = term_tbl)
}

save_brms_summary <- function(fit_rds_path, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  fit <- readRDS(fit_rds_path)
  if (!inherits(fit, "brmsfit")) stop("Expected a brmsfit at ", fit_rds_path)
  sm <- summarise_brms_fit(fit)
  id <- tools::file_path_sans_ext(basename(fit_rds_path))
  out <- file.path(outdir, paste0(id, "_summary.rds"))
  saveRDS(sm, out)
  out
}

save_brms_preds <- function(fit_rds_path, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  fit <- readRDS(fit_rds_path)
  if (!inherits(fit, "brmsfit")) stop("Expected a brmsfit at ", fit_rds_path)
  preds <- try(predict_brms_cells(fit), silent = TRUE)
  if (inherits(preds, "try-error") || is.null(preds)) {
    return(character(0))
  }
  id <- tools::file_path_sans_ext(basename(fit_rds_path))
  out <- file.path(outdir, paste0(id, "_preds.rds"))
  saveRDS(preds, out)
  out
}
