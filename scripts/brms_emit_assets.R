#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(here)
  library(yaml)
})

# Ensure helper infix `%||%` and run utils are available
source(here::here("scripts", "run_utils.R"))

root <- here::here()
fits_dir <- here::here("outputs", "models")
preds_dir <- file.path(fits_dir, "brms_preds")
summ_dir  <- file.path(fits_dir, "brms_summary")
dir.create(preds_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(summ_dir,  recursive = TRUE, showWarnings = FALSE)

source(here::here("R", "summarise_fits.R"))
source(here::here("R", "utils_summaries.R"))

is_brms <- function(path) {
  ok <- FALSE
  try({ ok <- inherits(readRDS(path), "brmsfit") }, silent = TRUE)
  ok
}

copy_factor_metadata <- function(x, template) {
  if (!is.factor(template)) {
    return(x)
  }
  x <- if (is.ordered(template)) {
    ordered(as.character(x), levels = levels(template))
  } else {
    factor(as.character(x), levels = levels(template))
  }
  contrasts(x) <- contrasts(template)
  x
}

fill_missing_cols <- function(fit, nd) {
  fit_data <- fit$data
  miss <- setdiff(names(fit_data), names(nd))
  if (length(miss)) {
    for (m in miss) {
      nd[[m]] <- if (is.factor(fit_data[[m]])) levels(fit_data[[m]])[1] else fit_data[[m]][1]
    }
  }
  common <- intersect(names(fit_data), names(nd))
  for (m in common) {
    if (is.factor(fit_data[[m]])) {
      nd[[m]] <- copy_factor_metadata(nd[[m]], fit_data[[m]])
    }
  }
  nd
}

epred_safe <- function(fit, newdata, ...) {
  newdata <- fill_missing_cols(fit, newdata)
  posterior_epred(fit, newdata = newdata, ...)
}

rds <- list.files(fits_dir, pattern = "\\.rds$", full.names = TRUE)
brms_rds <- Filter(is_brms, rds)
if (!length(brms_rds)) {
  stop("No brms fits found under ", fits_dir, ". Run: make models-bayes")
}

emit_one <- function(path) {
  id <- tools::file_path_sans_ext(basename(path))
  fit <- readRDS(path)
  sm <- summarise_brms_fit(fit)
  # Save predictions (required for publication figures)
  pred_path <- file.path(preds_dir, paste0(id, "_preds.rds"))
  if (!is.null(sm$preds)) saveRDS(sm$preds, pred_path)
  # Save summary blob for optional diagnostics
  summ_path <- file.path(summ_dir, paste0(id, "_summary.rds"))
  saveRDS(sm, summ_path)
  list(id = id, diag = sm$diag, preds = file.exists(pred_path))
}

items <- lapply(brms_rds, emit_one)

# Merge diagnostics into outputs/summary.yml under brms:
sumy_path <- here::here("outputs", "summary.yml")
sumy <- list()
if (file.exists(sumy_path)) {
  sumy <- try(yaml::read_yaml(sumy_path), silent = TRUE)
  if (inherits(sumy, "try-error") || is.null(sumy)) sumy <- list()
}
sumy$brms <- sumy$brms %||% list()
for (it in items) {
  sumy$brms[[it$id]] <- list(
    rhat_max = it$diag$rhat_max,
    ess_bulk_min = it$diag$ess_bulk_min,
    ess_tail_min = it$diag$ess_tail_min,
    n_divergent = it$diag$n_divergent
  )
}

# ---------- Add compact Bayesian summaries used in public summaries ----------
suppressPackageStartupMessages(library(brms))
suppressPackageStartupMessages(library(posterior))

# Helper: summarise a numeric draw vector to median and 95% CrI
summ_draws <- function(x) {
  x <- as.numeric(x)
  stats::setNames(list(
    prob = stats::median(x, na.rm = TRUE),
    lo   = stats::quantile(x, 0.025, na.rm = TRUE, names = FALSE),
    hi   = stats::quantile(x, 0.975, na.rm = TRUE, names = FALSE)
  ), c("prob","lo","hi"))
}

summ_est <- function(draws) {
  draws <- as.numeric(draws)
  list(
    est = stats::median(draws, na.rm = TRUE),
    lo = stats::quantile(draws, 0.025, na.rm = TRUE, names = FALSE),
    hi = stats::quantile(draws, 0.975, na.rm = TRUE, names = FALSE)
  )
}

# Odds helpers
.pclip <- function(p) pmin(pmax(as.numeric(p), 1e-6), 1 - 1e-6)
.odds   <- function(p) .pclip(p) / (1 - .pclip(p))
summ_or <- function(or_draws) {
  or_draws <- as.numeric(or_draws)
  list(
    or = stats::median(or_draws, na.rm = TRUE),
    lo = stats::quantile(or_draws, 0.025, na.rm = TRUE, names = FALSE),
    hi = stats::quantile(or_draws, 0.975, na.rm = TRUE, names = FALSE)
  )
}

draw_value <- function(draws, variable) {
  if (!variable %in% names(draws)) {
    stop("Missing posterior draw variable: ", variable)
  }
  as.numeric(draws[[variable]])
}

draw_value_or_zero <- function(draws, variable) {
  if (!variable %in% names(draws)) {
    return(rep(0, nrow(draws)))
  }
  as.numeric(draws[[variable]])
}

mo_draw_score <- function(draws, simplex_prefix, step) {
  simplex_cols <- grep(
    paste0("^", gsub("([\\[\\]\\(\\)\\{\\}\\+\\*\\?\\^\\$\\.\\|])", "\\\\\\1", simplex_prefix), "\\["),
    names(draws),
    value = TRUE
  )
  n_steps <- length(simplex_cols)
  if (n_steps < 1L) {
    stop("Missing monotonic simplex draws for: ", simplex_prefix)
  }
  if (step < 0L || step > n_steps) {
    stop("Monotonic step ", step, " is outside 0:", n_steps, " for ", simplex_prefix)
  }
  if (step == 0L) {
    return(rep(0, nrow(draws)))
  }
  step_cols <- paste0(simplex_prefix, "[", seq_len(step), "]")
  n_steps * rowSums(as.matrix(draws[, step_cols, drop = FALSE]))
}

manual_monotonic_prob <- function(fit, group, terms) {
  draws <- posterior::as_draws_df(fit)
  is_sleep <- identical(group, "Sleep")
  eta <- draw_value(draws, "b_Intercept")
  if (is_sleep) {
    eta <- eta + draw_value_or_zero(draws, "b_group_f2")
  }
  for (term in terms) {
    eta <- eta + draw_value(draws, term$bsp) * mo_draw_score(draws, term$simo, term$step)
    if (is_sleep && !is.null(term$bsp_group) && !is.null(term$simo_group)) {
      eta <- eta + draw_value(draws, term$bsp_group) * mo_draw_score(draws, term$simo_group, term$step)
    }
  }
  stats::plogis(eta)
}

add_or_cri_str <- function(x) {
  x$or_cri_str <- or_cri_str(x$or, x$lo, x$hi)
  x
}

add_diff_cri_str <- function(x) {
  x$diff_cri_str <- diff_ci_str(x$est, x$lo, x$hi)
  x
}

add_pp_cri_str <- function(x) {
  x$pp_cri_str <- paste0(
    num(x$est, 1),
    " percentage points, 95% CrI [",
    num(x$lo, 1),
    ", ",
    num(x$hi, 1),
    "]"
  )
  x
}

add_b_cri_str <- function(x) {
  x$b_cri_str <- sprintf(
    "*b* = %s, 95%% CrI [%s, %s]",
    num(x$est, 2),
    num(x$lo, 2),
    num(x$hi, 2)
  )
  x
}

brms_param_diag <- function(fit, variable) {
  summ <- posterior::summarise_draws(posterior::as_draws_df(fit))
  row <- summ[summ$variable == variable, , drop = FALSE]
  if (nrow(row) != 1L) stop("Missing posterior diagnostic for ", variable)
  list(
    rhat = as.numeric(row$rhat),
    rhat_str = sprintf("%.3f", as.numeric(row$rhat)),
    ess_bulk = as.numeric(row$ess_bulk),
    ess_bulk_str = format(round(as.numeric(row$ess_bulk)), big.mark = ",", scientific = FALSE),
    ess_tail = as.numeric(row$ess_tail)
  )
}

# Indirect (AC at T2): group predicted probabilities + overall above-chance
indirect_fit_path <- file.path(fits_dir, "h2_ac_brms.rds")
if (file.exists(indirect_fit_path)) {
  fit <- readRDS(indirect_fit_path)
  gf <- levels(fit$data$group_f)
  smoke_env <- tolower(Sys.getenv("BRMS_SMOKE", unset = "0"))
  draws_n <- if (smoke_env %in% c("1","true","yes")) 500 else 2000
  nd <- function(g) data.frame(group_f = factor(g, levels = gf))
  dr_w <- epred_safe(fit, newdata = nd("Wake"),  re_formula = NA, draws = draws_n)[,1]
  dr_s <- epred_safe(fit, newdata = nd("Sleep"), re_formula = NA, draws = draws_n)[,1]
  # Combined (equal-weight average across groups per draw)
  dr_all <- (dr_w + dr_s) / 2
  sumy$brms$indirect <- list(
    pred_prob = list(
      Wake  = summ_draws(dr_w),
      Sleep = summ_draws(dr_s)
    ),
    above_chance = summ_draws(dr_all)
  )
  # Group OR (Sleep vs Wake)
  or_group <- .odds(dr_s) / .odds(dr_w)
  sumy$brms$indirect$group_OR <- summ_or(or_group)
  sumy$brms$indirect$group_diff_pp <- add_pp_cri_str(summ_est((dr_s - dr_w) * 100))

  # Manuscript-ready strings (APA: no leading zero for probabilities)
  sumy$brms$indirect$above_chance$prob_cri_str <- prob_ci_str(
    sumy$brms$indirect$above_chance$prob,
    sumy$brms$indirect$above_chance$lo,
    sumy$brms$indirect$above_chance$hi
  )
  sumy$brms$indirect$pred_prob$Wake$prob_cri_str <- prob_ci_str(
    sumy$brms$indirect$pred_prob$Wake$prob,
    sumy$brms$indirect$pred_prob$Wake$lo,
    sumy$brms$indirect$pred_prob$Wake$hi
  )
  sumy$brms$indirect$pred_prob$Sleep$prob_cri_str <- prob_ci_str(
    sumy$brms$indirect$pred_prob$Sleep$prob,
    sumy$brms$indirect$pred_prob$Sleep$lo,
    sumy$brms$indirect$pred_prob$Sleep$hi
  )
  sumy$brms$indirect$group_OR$or_cri_str <- or_cri_str(
    sumy$brms$indirect$group_OR$or,
    sumy$brms$indirect$group_OR$lo,
    sumy$brms$indirect$group_OR$hi
  )
}

# Direct (AB/BC across T1/T2): posterior predicted probabilities per cell
direct_fit_path <- file.path(fits_dir, "h1_max_brms.rds")
if (file.exists(direct_fit_path)) {
  fit <- readRDS(direct_fit_path)
  gf <- levels(fit$data$group_f)
  tf <- levels(fit$data$time_f)
  pf <- levels(fit$data$pair_f)
  smoke_env <- tolower(Sys.getenv("BRMS_SMOKE", unset = "0"))
  draws_n <- if (smoke_env %in% c("1","true","yes")) 500 else 2000
  mk_nd <- function(g, t, p) data.frame(
    group_f = factor(g, levels = gf),
    time_f  = factor(t, levels = tf),
    pair_f  = factor(p, levels = pf)
  )
  cells <- list(
    Wake  = list(T1 = list(AB = mk_nd("Wake","T1","ab"), BC = mk_nd("Wake","T1","bc")),
                 T2 = list(AB = mk_nd("Wake","T2","ab"), BC = mk_nd("Wake","T2","bc"))),
    Sleep = list(T1 = list(AB = mk_nd("Sleep","T1","ab"), BC = mk_nd("Sleep","T1","bc")),
                 T2 = list(AB = mk_nd("Sleep","T2","ab"), BC = mk_nd("Sleep","T2","bc")))
  )
  pred_block <- list()
  for (g in names(cells)) {
    pred_block[[g]] <- list()
    for (tt in names(cells[[g]])) {
      pred_block[[g]][[tt]] <- list()
      for (pp in names(cells[[g]][[tt]])) {
        nd <- cells[[g]][[tt]][[pp]]
        dr <- epred_safe(fit, newdata = nd, re_formula = NA, draws = 2000)[,1]
        pred_block[[g]][[tt]][[pp]] <- summ_draws(dr)
      }
    }
  }
  sumy$brms$direct <- list(pred_prob = pred_block)

  # Also report an odds ratio for BC vs AB from the fixed-effect term (baseline cell)
  # Uses helper from R/summarise_fits.R (already sourced above)
  draws_pair <- brms_draws_for_term(fit, "pair_fbc")
  if (length(draws_pair)) {
    or_draws <- exp(draws_pair)
    or_med <- stats::median(or_draws, na.rm = TRUE)
    or_ci  <- stats::quantile(or_draws, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)
    sumy$brms$direct$or <- list(
      bc_vs_ab = list(or = unname(or_med), lo = unname(or_ci[1]), hi = unname(or_ci[2]))
    )
  }

  # Collapse across pair for forgetting within group; and compute Group x Time OR
  get_p <- function(g, t, p) pred_block[[g]][[t]][[p]]
  # Build per-draw vectors by re-simulating so shapes align; fall back to epred_safe if needed
  # Recompute draws for derived contrast summaries.
  nd_cell <- function(g, t, p) data.frame(
    group_f = factor(g, levels = gf),
    time_f  = factor(t, levels = tf),
    pair_f  = factor(p, levels = pf)
  )
  # Draws for each cell
  dr <- list(
    Wake = list(
      T1 = list(AB = epred_safe(fit, newdata = nd_cell("Wake","T1","ab"), re_formula = NA, draws = draws_n)[,1],
                BC = epred_safe(fit, newdata = nd_cell("Wake","T1","bc"), re_formula = NA, draws = draws_n)[,1]),
      T2 = list(AB = epred_safe(fit, newdata = nd_cell("Wake","T2","ab"), re_formula = NA, draws = draws_n)[,1],
                BC = epred_safe(fit, newdata = nd_cell("Wake","T2","bc"), re_formula = NA, draws = draws_n)[,1])
    ),
    Sleep = list(
      T1 = list(AB = epred_safe(fit, newdata = nd_cell("Sleep","T1","ab"), re_formula = NA, draws = draws_n)[,1],
                BC = epred_safe(fit, newdata = nd_cell("Sleep","T1","bc"), re_formula = NA, draws = draws_n)[,1]),
      T2 = list(AB = epred_safe(fit, newdata = nd_cell("Sleep","T2","ab"), re_formula = NA, draws = draws_n)[,1],
                BC = epred_safe(fit, newdata = nd_cell("Sleep","T2","bc"), re_formula = NA, draws = draws_n)[,1])
    )
  )
  # Within-group forgetting ORs (avg across AB/BC)
  p_w_t1 <- (dr$Wake$T1$AB + dr$Wake$T1$BC) / 2
  p_w_t2 <- (dr$Wake$T2$AB + dr$Wake$T2$BC) / 2
  p_s_t1 <- (dr$Sleep$T1$AB + dr$Sleep$T1$BC) / 2
  p_s_t2 <- (dr$Sleep$T2$AB + dr$Sleep$T2$BC) / 2
  or_forget_w <- .odds(p_w_t2) / .odds(p_w_t1)
  or_forget_s <- .odds(p_s_t2) / .odds(p_s_t1)
  sumy$brms$direct$forgetting <- list(
    Wake  = add_or_cri_str(summ_or(or_forget_w)),
    Sleep = add_or_cri_str(summ_or(or_forget_s))
  )
  forget_w_pp <- (p_w_t1 - p_w_t2) * 100
  forget_s_pp <- (p_s_t1 - p_s_t2) * 100
  sumy$brms$direct$forgetting_pp <- list(
    Wake = add_pp_cri_str(summ_est(forget_w_pp)),
    Sleep = add_pp_cri_str(summ_est(forget_s_pp)),
    sleep_minus_wake = add_pp_cri_str(summ_est(forget_s_pp - forget_w_pp))
  )
  # Group x Time (difference in forgetting ORs)
  sumy$brms$direct$grp_time <- add_or_cri_str(summ_or(or_forget_s / or_forget_w))

  # AB vs BC at T1 and T2 (collapsed across groups)
  p_t1_ab <- (dr$Wake$T1$AB + dr$Sleep$T1$AB) / 2
  p_t1_bc <- (dr$Wake$T1$BC + dr$Sleep$T1$BC) / 2
  p_t2_ab <- (dr$Wake$T2$AB + dr$Sleep$T2$AB) / 2
  p_t2_bc <- (dr$Wake$T2$BC + dr$Sleep$T2$BC) / 2
  sumy$brms$direct$ab_vs_bc <- list(
    T1 = add_or_cri_str(summ_or(.odds(p_t1_ab) / .odds(p_t1_bc))),
    T2 = add_or_cri_str(summ_or(.odds(p_t2_ab) / .odds(p_t2_bc)))
  )
}

# Confidence at T1 (ordinal): expected-rating difference BC - AB
conf_fit_path <- file.path(fits_dir, "h3_confidence_cumulative.rds")
if (file.exists(conf_fit_path)) {
  fit <- readRDS(conf_fit_path)
  gf <- levels(fit$data$group_f)
  pf <- levels(fit$data$pair_f)
  # Expected rating for each condition: sum_k k * P(Y=k)
  exp_rating <- function(g, p) {
    nd <- data.frame(group_f = factor(g, levels = gf), pair_f = factor(p, levels = pf))
    dr <- epred_safe(fit, newdata = nd, re_formula = NA, draws = 2000)
    # dr dims: draws x N x K; here N=1
    K <- dim(dr)[3]
    # Category indices assumed 1..K
    idx <- matrix(rep(1:K, each = dim(dr)[1]), nrow = dim(dr)[1])
    # Multiply per-draw probs by category index and sum across K
    rowSums(apply(dr[,1,,drop=FALSE], 3, as.numeric) * idx)
  }
  # Collapse across groups by equal-weight averaging per draw
  er_ab <- (exp_rating("Wake","ab") + exp_rating("Sleep","ab")) / 2
  er_bc <- (exp_rating("Wake","bc") + exp_rating("Sleep","bc")) / 2
  diff_draws <- er_bc - er_ab
  sumy$brms$confidence <- list(t1 = list(bc_minus_ab = stats::setNames(list(
    est = stats::median(diff_draws, na.rm = TRUE),
    lo  = stats::quantile(diff_draws, 0.025, na.rm = TRUE, names = FALSE),
    hi  = stats::quantile(diff_draws, 0.975, na.rm = TRUE, names = FALSE)
  ), c("est","lo","hi"))))
  sumy$brms$confidence$t1$bc_minus_ab$diff_cri_str <- diff_ci_str(
    sumy$brms$confidence$t1$bc_minus_ab$est,
    sumy$brms$confidence$t1$bc_minus_ab$lo,
    sumy$brms$confidence$t1$bc_minus_ab$hi
  )
}

# Choice RT at T2: schedule difference in inferential RT cost on log1p RT scale
rt_choice_fit_path <- file.path(fits_dir, "h7_rt_choice_gaussian.rds")
fit <- readRDS(rt_choice_fit_path)
gf <- levels(fit$data$group_f)
tf <- levels(fit$data$type_f)
draws_n <- 2000
log_rt_at <- function(g, t) {
  nd <- data.frame(
    group_f = factor(g, levels = gf),
    type_f = factor(t, levels = tf)
  )
  epred_safe(fit, newdata = nd, re_formula = NA, draws = draws_n)[, 1]
}

ab_w <- log_rt_at("Wake", "ab")
bc_w <- log_rt_at("Wake", "bc")
ac_w <- log_rt_at("Wake", "ac")
ab_s <- log_rt_at("Sleep", "ab")
bc_s <- log_rt_at("Sleep", "bc")
ac_s <- log_rt_at("Sleep", "ac")

sumy$brms$rt <- sumy$brms$rt %||% list()
sumy$brms$rt$choice <- list(
  bc_vs_ab = add_b_cri_str(summ_est(((bc_w - ab_w) + (bc_s - ab_s)) / 2)),
  ac_vs_bc = add_b_cri_str(summ_est(((ac_w - bc_w) + (ac_s - bc_s)) / 2)),
  ac_vs_ab_x_sleep = add_b_cri_str(summ_est((ac_s - ab_s) - (ac_w - ab_w))),
  ac_vs_bc_x_sleep = add_b_cri_str(summ_est((ac_s - bc_s) - (ac_w - bc_w))),
  ac_vs_direct_mean_x_sleep = add_b_cri_str(
    summ_est((ac_s - ((ab_s + bc_s) / 2)) - (ac_w - ((ab_w + bc_w) / 2)))
  )
)

# Source (ordinal): group main difference on expected rating (Sleep - Wake), collapsed over type
src_fit_path <- file.path(fits_dir, "h4_source_cumulative.rds")
if (file.exists(src_fit_path)) {
  fit <- readRDS(src_fit_path)
  gf <- levels(fit$data$group_f)
  tf <- levels(fit$data$type_f)
  exp_rating_src <- function(g, t) {
    nd <- data.frame(group_f = factor(g, levels = gf), type_f = factor(t, levels = tf))
    dr <- epred_safe(fit, newdata = nd, re_formula = NA, draws = 2000)
    K <- dim(dr)[3]
    idx <- matrix(rep(1:K, each = dim(dr)[1]), nrow = dim(dr)[1])
    rowSums(apply(dr[,1,,drop=FALSE], 3, as.numeric) * idx)
  }
  # Average across trial types per draw
  er_w <- Reduce(`+`, lapply(tf, function(t) exp_rating_src("Wake", t))) / length(tf)
  er_s <- Reduce(`+`, lapply(tf, function(t) exp_rating_src("Sleep", t))) / length(tf)
  diff_g <- er_s - er_w
  sumy$brms$source <- list(group_main = stats::setNames(list(
    est = stats::median(diff_g, na.rm = TRUE),
    lo = stats::quantile(diff_g, 0.025, na.rm = TRUE, names = FALSE),
    hi = stats::quantile(diff_g, 0.975, na.rm = TRUE, names = FALSE)
  ), c("est", "lo", "hi")))
  sumy$brms$source$group_main <- add_diff_cri_str(sumy$brms$source$group_main)

  nd_type <- expand.grid(type_f = tf, group_f = gf)
  nd_type$type_f <- factor(nd_type$type_f, levels = tf)
  nd_type$group_f <- factor(nd_type$group_f, levels = gf)
  X <- stats::model.matrix(
    ~ group_f * type_f,
    nd_type,
    contrasts.arg = list(
      group_f = stats::contrasts(fit$data$group_f),
      type_f = stats::contrasts(fit$data$type_f)
    )
  )
  draws <- posterior::as_draws_df(fit)
  B <- matrix(0, nrow = nrow(draws), ncol = ncol(X))
  colnames(B) <- colnames(X)
  for (cn in colnames(X)) {
    if (cn == "(Intercept)") next
    bnm <- paste0("b_", cn)
    if (bnm %in% names(draws)) B[, cn] <- draws[[bnm]]
  }
  eta <- B %*% t(X)
  colnames(eta) <- paste(nd_type$type_f, nd_type$group_f, sep = ":")
  type_or <- function(t) {
    add_or_cri_str(summ_or(exp(eta[, paste0(t, ":Sleep")] - eta[, paste0(t, ":Wake")])))
  }
  sumy$brms$source$group_OR_by_type <- stats::setNames(lapply(tf, type_or), tf)
}

# H4 AC-only source model: Group effect on AC source attribution
h4_ac_fit_path <- file.path(fits_dir, "h4_source_ac_cumulative.rds")
if (file.exists(h4_ac_fit_path)) {
  h4_ac_fit <- readRDS(h4_ac_fit_path)
  fe <- brms::fixef(h4_ac_fit)
  grp_name <- if ("group_fSleep" %in% rownames(fe)) {
    "group_fSleep"
  } else if ("group_f2" %in% rownames(fe)) {
    "group_f2"
  } else {
    matches <- grep("^group_f", rownames(fe), value = TRUE)
    if (length(matches)) matches[1] else NA_character_
  }
  if (!is.na(grp_name)) {
    grp_row <- fe[grp_name, ]
    grp_diag <- brms_param_diag(h4_ac_fit, paste0("b_", grp_name))
    sumy$brms$h4_source_ac_cumulative$focal_group <- grp_diag
    sumy$h4_source_ac <- list(
      group_effect = list(
        estimate = grp_row["Estimate"],
        se = grp_row["Est.Error"],
        lo = grp_row["Q2.5"],
        hi = grp_row["Q97.5"],
        est_str_2dp = sprintf("%.2f", grp_row["Estimate"]),
        ci_str = sprintf("[%.2f, %.2f]", grp_row["Q2.5"], grp_row["Q97.5"])
      ),
      group_param = grp_name
    )
  }
}

# Inference (AC ~ direct count mo): per+1-step OR on odds scale (averaged across steps) and by-group predictions
inf_fit_path <- file.path(fits_dir, "h5_inference_brms.rds")
if (file.exists(inf_fit_path)) {
  fit <- readRDS(inf_fit_path)
  gf <- levels(fit$data$group_f)
  smoke_env <- tolower(Sys.getenv("BRMS_SMOKE", unset = "0"))
  draws_n <- if (smoke_env %in% c("1","true","yes")) 500 else 2000
  # Helper: predicted p for given (group, direct_count)
  p_at <- function(g, k) {
    manual_monotonic_prob(
      fit,
      group = g,
      terms = list(list(
        step = as.integer(k),
        bsp = "bsp_modirect_correct_count_mo",
        simo = "simo_modirect_correct_count_mo1",
        bsp_group = "bsp_modirect_correct_count_mo:group_f2",
        simo_group = "simo_modirect_correct_count_mo:group_f21"
      ))
    )
  }
  # Collapse across groups by equal averaging per draw
  p0 <- (p_at("Wake", 0) + p_at("Sleep", 0)) / 2
  p1 <- (p_at("Wake", 1) + p_at("Sleep", 1)) / 2
  p2 <- (p_at("Wake", 2) + p_at("Sleep", 2)) / 2
  p_w0 <- p_at("Wake", 0)
  p_w1 <- p_at("Wake", 1)
  p_w2 <- p_at("Wake", 2)
  p_s0 <- p_at("Sleep", 0)
  p_s1 <- p_at("Sleep", 1)
  p_s2 <- p_at("Sleep", 2)
  # Step-specific log ORs, then average per draw and exponentiate
  log_or_01 <- log(.odds(p1) / .odds(p0))
  log_or_12 <- log(.odds(p2) / .odds(p1))
  or_per_step <- exp((log_or_01 + log_or_12) / 2)
  log_or_w <- (log(.odds(p_w1) / .odds(p_w0)) + log(.odds(p_w2) / .odds(p_w1))) / 2
  log_or_s <- (log(.odds(p_s1) / .odds(p_s0)) + log(.odds(p_s2) / .odds(p_s1))) / 2
  p_w_avg <- (p_w0 + p_w1 + p_w2) / 3
  p_s_avg <- (p_s0 + p_s1 + p_s2) / 3
  sumy$brms$inference <- sumy$brms$inference %||% list()
  sumy$brms$inference$direct_count_main <- add_or_cri_str(summ_or(or_per_step))
  sumy$brms$inference$group_main <- add_or_cri_str(summ_or(.odds(p_s_avg) / .odds(p_w_avg)))
  sumy$brms$inference$direct_count_x_sleep <- add_or_cri_str(summ_or(exp(log_or_s - log_or_w)))
}

# Premise-strength gating: per-step OR for stronger weakest T1 premise strength and Sleep moderation
gate_fit_path <- file.path(fits_dir, "h6_gating_min_brms.rds")
if (file.exists(gate_fit_path)) {
  fit <- readRDS(gate_fit_path)
  gf <- levels(fit$data$group_f)
  lev <- levels(fit$data$weakest_strength_T1_ord)
  smoke_env <- tolower(Sys.getenv("BRMS_SMOKE", unset = "0"))
  draws_n <- if (smoke_env %in% c("1","true","yes")) 500 else 2000
  p_at <- function(g, k) {
    manual_monotonic_prob(
      fit,
      group = g,
      terms = list(list(
        step = match(as.character(k), lev) - 1L,
        bsp = "bsp_moweakest_strength_T1_ord",
        simo = "simo_moweakest_strength_T1_ord1",
        bsp_group = "bsp_moweakest_strength_T1_ord:group_f2",
        simo_group = "simo_moweakest_strength_T1_ord:group_f21"
      ))
    )
  }
  p_w <- lapply(lev, function(k) p_at("Wake", k))
  p_s <- lapply(lev, function(k) p_at("Sleep", k))
  step_log_or <- function(ps) {
    mat <- do.call(cbind, lapply(seq_len(length(ps) - 1L), function(i) {
      log(.odds(ps[[i + 1L]]) / .odds(ps[[i]]))
    }))
    rowMeans(mat, na.rm = TRUE)
  }
  log_or_w <- step_log_or(p_w)
  log_or_s <- step_log_or(p_s)
  p_w_avg <- Reduce(`+`, p_w) / length(p_w)
  p_s_avg <- Reduce(`+`, p_s) / length(p_s)
  sumy$brms$gating <- sumy$brms$gating %||% list()
  sumy$brms$gating$weakest_strength <- add_or_cri_str(summ_or(exp((log_or_w + log_or_s) / 2)))
  sumy$brms$gating$group_main <- add_or_cri_str(summ_or(.odds(p_s_avg) / .odds(p_w_avg)))
  sumy$brms$gating$weakest_strength_x_sleep <- add_or_cri_str(summ_or(exp(log_or_s - log_or_w)))
}

# Banino-aligned analysis: per+1-step OR for AB and BC source ordinal predictors
ban_fit_path <- file.path(fits_dir, "banino_monotonic.rds")
if (file.exists(ban_fit_path)) {
  fit <- readRDS(ban_fit_path)
  gf <- levels(fit$data$group_f)
  smoke_env <- tolower(Sys.getenv("BRMS_SMOKE", unset = "0"))
  draws_n <- if (smoke_env %in% c("1","true","yes")) 500 else 2000
  # Helper: per-step OR for raising one source by +1 while holding the other at mid (3) and averaging across groups
  per_step_or <- function(var = c("ABsrc_ord","BCsrc_ord"), group = c("Wake", "Sleep", "both")) {
    var <- match.arg(var)
    group <- match.arg(group)
    other <- if (var == "ABsrc_ord") "BCsrc_ord" else "ABsrc_ord"
    # Steps 1->2, 2->3, 3->4, 4->5
    steps <- 1:4
    # Compute log OR for each step and average across steps per draw
    los <- lapply(steps, function(k) {
      p_for_group <- function(g, val) {
        term_for <- function(x, step) {
          list(
            step = as.integer(step) - 1L,
            bsp = paste0("bsp_mo", x),
            simo = paste0("simo_mo", x, "1"),
            bsp_group = paste0("bsp_mo", x, ":group_f2"),
            simo_group = paste0("simo_mo", x, ":group_f21")
          )
        }
        manual_monotonic_prob(
          fit,
          group = g,
          terms = list(
            term_for(var, val),
            term_for(other, 3L)
          )
        )
      }
      if (group == "both") {
        p_lo <- (p_for_group("Wake", k) + p_for_group("Sleep", k)) / 2
        p_hi <- (p_for_group("Wake", k + 1L) + p_for_group("Sleep", k + 1L)) / 2
      } else {
        p_lo <- p_for_group(group, k)
        p_hi <- p_for_group(group, k + 1L)
      }
      log(.odds(p_hi) / .odds(p_lo))
    })
    los_mat <- do.call(cbind, los)
    exp(rowMeans(los_mat, na.rm = TRUE))
  }
  ab_or <- per_step_or("ABsrc_ord", "both")
  bc_or <- per_step_or("BCsrc_ord", "both")
  ab_or_w <- per_step_or("ABsrc_ord", "Wake")
  ab_or_s <- per_step_or("ABsrc_ord", "Sleep")
  bc_or_w <- per_step_or("BCsrc_ord", "Wake")
  bc_or_s <- per_step_or("BCsrc_ord", "Sleep")
  sumy$brms$banino <- list(
    ab_src_linear = add_or_cri_str(summ_or(ab_or)),
    bc_src_linear = add_or_cri_str(summ_or(bc_or)),
    ab_src_x_sleep = add_or_cri_str(summ_or(ab_or_s / ab_or_w)),
    bc_src_x_sleep = add_or_cri_str(summ_or(bc_or_s / bc_or_w))
  )
}

yaml::write_yaml(sumy, sumy_path)
cat("✓ Emitted brms assets for", length(items), "fits\n")
