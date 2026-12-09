suppressPackageStartupMessages({
  library(dplyr)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- Project-specific mini builders ----
.dedupe_t1_confidence <- function(d) {
  conflicts <- d %>%
    dplyr::group_by(id, group, item, type) %>%
    dplyr::summarise(n_conf = dplyr::n_distinct(d_learning_confidence, na.rm = FALSE), .groups = "drop") %>%
    dplyr::filter(n_conf > 1)
  if (nrow(conflicts) > 0) {
    stop("Conflicting T1 confidence rows for the same id/group/item/type key.", call. = FALSE)
  }
  d %>% dplyr::distinct(id, group, item, type, d_learning_confidence)
}

.dedupe_t1_premise <- function(d) {
  conflicts <- d %>%
    dplyr::group_by(id, group, item, type) %>%
    dplyr::summarise(
      n_correct = dplyr::n_distinct(correct, na.rm = FALSE),
      n_conf = dplyr::n_distinct(d_learning_confidence, na.rm = FALSE),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_correct > 1 | n_conf > 1)
  if (nrow(conflicts) > 0) {
    stop("Conflicting T1 premise rows for the same id/group/item/type key.", call. = FALSE)
  }
  d %>% dplyr::distinct(id, group, item, type, correct, d_learning_confidence)
}

.score_t1_premise_strength <- function(correct, confidence) {
  dplyr::case_when(
    correct == 0 ~ 0L,
    correct == 1 & confidence == 3 ~ 1L,
    correct == 1 & confidence == 2 ~ 2L,
    correct == 1 & confidence == 1 ~ 3L,
    TRUE ~ NA_integer_
  )
}

.build_inference <- function(df) {
  t2 <- df %>% dplyr::filter(time_point == "T2")
  ab <- t2 %>% dplyr::filter(type == "ab") %>% dplyr::select(id, group, item, correct) %>% dplyr::rename(ab = correct)
  bc <- t2 %>% dplyr::filter(type == "bc") %>% dplyr::select(id, group, item, correct) %>% dplyr::rename(bc = correct)
  ac <- t2 %>% dplyr::filter(type == "ac") %>% dplyr::select(id, group, item, correct) %>% dplyr::rename(ac_correct = correct)
  ab %>% dplyr::inner_join(bc, by = c("id", "group", "item")) %>%
    dplyr::inner_join(ac, by = c("id", "group", "item")) %>%
    dplyr::mutate(
      group_f = factor(group, levels = c("AM_PM", "PM_AM"), labels = c("Wake", "Sleep")),
      direct_correct_count = ab + bc,
      # Monotonic-coded count for brms::mo() (1..3)
      direct_correct_count_mo = as.integer(ab + bc) + 1L
    )
}

.build_gating_min <- function(df) {
  # Weakest-premise strength at T1 for AB/BC, predict AC correctness at T2.
  t1 <- df %>%
    dplyr::filter(time_point == "T1", type %in% c("ab", "bc"), association_type == "Direct") %>%
    dplyr::transmute(
      id,
      group,
      item,
      type,
      correct = as.integer(correct),
      d_learning_confidence = as.numeric(d_learning_confidence)
    ) %>%
    .dedupe_t1_premise() %>%
    dplyr::mutate(
      premise_strength_T1 = .score_t1_premise_strength(correct, d_learning_confidence)
    )
  ab <- t1 %>% dplyr::filter(type == "ab") %>% dplyr::transmute(id, group, item, AB_strength_T1 = premise_strength_T1)
  bc <- t1 %>% dplyr::filter(type == "bc") %>% dplyr::transmute(id, group, item, BC_strength_T1 = premise_strength_T1)
  ac <- df %>% dplyr::filter(time_point == "T2", type == "ac") %>% dplyr::transmute(id, group, item, AC_correct = correct)
  ab %>% dplyr::inner_join(bc, by = c("id","group","item")) %>%
    dplyr::inner_join(ac, by = c("id","group","item")) %>%
    dplyr::mutate(
      group_f = factor(group, levels = c("AM_PM","PM_AM"), labels = c("Wake","Sleep")),
      weakest_strength_T1 = pmin(AB_strength_T1, BC_strength_T1, na.rm = FALSE),
      # Ordered variant for brms::mo(), where higher values indicate stronger weakest premise.
      weakest_strength_T1_ord = ordered(weakest_strength_T1, levels = 0:3)
    ) %>%
    dplyr::filter(!is.na(weakest_strength_T1), !is.na(AC_correct))
}

# T2 choice RT across AB/BC/AC (log transform)
.build_rt_choice_t2 <- function(df) {
  df %>%
    dplyr::filter(time_point == "T2", type %in% c("ab", "bc", "ac")) %>%
    dplyr::mutate(
      group_f = factor(group, levels = c("AM_PM", "PM_AM"), labels = c("Wake", "Sleep")),
      type_f  = factor(type, levels = c("ab", "bc", "ac")),
      log_rt  = log1p(reaction_time)
    ) %>%
    dplyr::filter(!choice_timeout)
}

# T2 choice RT across correct AB/BC/AC responses only (log transform)
.build_rt_choice_t2_correct <- function(df) {
  df %>%
    dplyr::filter(time_point == "T2", type %in% c("ab", "bc", "ac"), correct == 1) %>%
    dplyr::mutate(
      group_f = factor(group, levels = c("AM_PM", "PM_AM"), labels = c("Wake", "Sleep")),
      type_f  = factor(type, levels = c("ab", "bc", "ac")),
      log_rt  = log1p(reaction_time)
    ) %>%
    dplyr::filter(!choice_timeout)
}

# Banino-style provenance (AB/BC source → AC accuracy), conditioned on correct choice
.build_banino_provenance <- function(df) {
  ord_from_5pt <- function(x) ifelse(x %in% 1:5, x, NA_integer_)
  t2 <- df %>% dplyr::filter(time_point == "T2")

  ab_src <- t2 %>%
    dplyr::filter(type == "ab") %>%
    dplyr::mutate(src_ord = ord_from_5pt(d_source_confidence),
                  src_ord = dplyr::if_else(correct == 1, src_ord, NA_integer_)) %>%
    dplyr::transmute(id, item, ABsrc = src_ord)

  bc_src <- t2 %>%
    dplyr::filter(type == "bc") %>%
    dplyr::mutate(src_ord = ord_from_5pt(d_source_confidence),
                  src_ord = dplyr::if_else(correct == 1, src_ord, NA_integer_)) %>%
    dplyr::transmute(id, item, BCsrc = src_ord)

  ac_t2 <- t2 %>%
    dplyr::filter(type == "ac") %>%
    dplyr::transmute(id, item, group_f = factor(group, levels = c("AM_PM","PM_AM"), labels = c("Wake","Sleep")),
                     AC_correct = correct)

  dd <- ac_t2 %>%
    dplyr::left_join(ab_src, by = c("id","item")) %>%
    dplyr::left_join(bc_src, by = c("id","item")) %>%
    dplyr::filter(!is.na(ABsrc), !is.na(BCsrc)) %>%
    dplyr::mutate(ABsrc = as.numeric(ABsrc), BCsrc = as.numeric(BCsrc))

  mu_AB <- mean(dd$ABsrc, na.rm = TRUE); sd_AB <- sd(dd$ABsrc, na.rm = TRUE)
  mu_BC <- mean(dd$BCsrc, na.rm = TRUE); sd_BC <- sd(dd$BCsrc, na.rm = TRUE)
  if (!is.finite(sd_AB) || sd_AB == 0) sd_AB <- 1
  if (!is.finite(sd_BC) || sd_BC == 0) sd_BC <- 1

  dd %>% dplyr::mutate(
    ABsrc_z = (ABsrc - mu_AB) / sd_AB,
    BCsrc_z = (BCsrc - mu_BC) / sd_BC,
    # Ordered variants for brms::mo()
    ABsrc_ord = ordered(ABsrc, levels = 1:5),
    BCsrc_ord = ordered(BCsrc, levels = 1:5)
  )
}

# ---- Generic prep per spec ----
prep_for_spec <- function(df, spec) {
  d <- df %>%
    dplyr::mutate(
      group_f = factor(group, levels = c("AM_PM", "PM_AM"), labels = c("Wake", "Sleep")),
      time_f  = factor(time_point, levels = c("T1", "T2")),
      pair_f  = factor(type, levels = c("ab", "bc", "ac")),
      # Some brms specs use 'type_f' explicitly; provide it alongside pair_f
      type_f  = factor(type, levels = c("ab", "bc", "ac")),
      # Ensure grouping variables are factors for lme4 random effects
      id      = as.factor(id),
      item    = as.factor(item)
    )
  if (!is.null(spec$subset)) {
    d <- d %>% dplyr::filter(!!rlang::parse_expr(spec$subset))
  }
  # Timeout handling:
  # - If timeout_as is provided (e.g., 0), recode timeouts explicitly
  if (!is.null(spec$timeout_as)) {
    d$correct <- ifelse(d$choice_timeout, spec$timeout_as, d$correct)
  }
  # - If timeout_omit is TRUE, set correctness to NA for timeouts (exclude from fit)
  if (isTRUE(spec$timeout_omit) && "reaction_time" %in% names(d) && "correct" %in% names(d)) {
    d$correct <- ifelse(d$choice_timeout, NA, d$correct)
  }
  if (!is.null(spec$pair_levels) && length(spec$pair_levels)) {
    d$pair_f <- factor(d$pair_f, levels = spec$pair_levels)
    d <- droplevels(d)
  }
  if (identical(spec$covariate, "session_sss")) {
    stopifnot(all(c("sss_v1jd", "sss_wxua") %in% names(d)))
    d <- d %>% dplyr::mutate(
      sss = dplyr::case_when(
        time_point == "T1" ~ as.numeric(sss_v1jd),
        time_point == "T2" ~ as.numeric(sss_wxua)
      )
    )
    ratings <- d %>% dplyr::distinct(id, time_point, sss)
    if (anyDuplicated(ratings[c("id", "time_point")]) ||
        any(!is.na(ratings$sss) & !ratings$sss %in% 1:7)) {
      stop("Session SSS must be one rating (1-7) per participant/session.", call. = FALSE)
    }
    message("SSS sensitivity: omitting ", sum(is.na(ratings$sss)),
            " participant-session ratings and ", sum(is.na(d$sss)), " trials with missing SSS.")
    d <- d %>% dplyr::filter(!is.na(sss))
    stopifnot(nrow(d) > 0L)
    d$sss_c <- d$sss - mean(ratings$sss, na.rm = TRUE)
  }
  d
}

# ---- Engines ----
.fit_brms <- function(spec, d, outdir) {
  # Ensure CmdStan toolchain and runtime paths are sane on CentOS 7
  if (exists("ensure_cmdstan_toolchain", mode = "function")) {
    ensure_cmdstan_toolchain()
  }
  if (!requireNamespace("brms", quietly = TRUE)) {
    stop("The 'brms' package is required for engine='brms'. Use environment-bayes.yml or install r-brms.")
  }
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    stop("The 'cmdstanr' package is required for brms backend. Add r-cmdstanr and run make cmdstan-setup-bayes.")
  }

  # Global contrasts comparable to lme4 path
  options(contrasts = c("contr.sum", "contr.poly"))

  dd <- d
  # For ordinal specs, construct ordered 'rating' column from rating_col
  if (!is.null(spec$rating_col)) {
    stopifnot(spec$rating_col %in% names(dd))
    lev <- sort(unique(dd[[spec$rating_col]]))
    dd$rating <- ordered(dd[[spec$rating_col]], levels = lev)
  }

  # Family parsing: accept short names or literal calls
  fam_txt <- spec$family %||% "bernoulli"
  if (!grepl("\\(", fam_txt)) fam_txt <- paste0(fam_txt, "()")
  family_obj <- eval(parse(text = fam_txt), envir = asNamespace("brms"))

  # Build priors: use defaults if none supplied
  make_default_priors <- function() {
    # Keep defaults lean and compatible across models; only include priors
    # for parameters that are almost always present. Do not force an LKJ
    # prior on correlation matrices because many specs have no correlated
    # random effects, which leads to "prior does not correspond" errors.
    c(
      brms::set_prior("normal(0, 1.5)", class = "Intercept"),
      brms::set_prior("normal(0, 0.5)", class = "b"),
      brms::set_prior("student_t(3, 0, 2.5)", class = "sd")
    )
  }

  pri <- NULL
  if (is.null(spec$priors)) {
    pri <- make_default_priors()
  } else {
    # very light aliasing; fall back to defaults if unknown
    pri_list <- list(
      intercept_logit_loose = brms::set_prior("normal(0, 1.5)", class = "Intercept"),
      slopes_logit_mod      = brms::set_prior("normal(0, 0.5)", class = "b"),
      sd_hs                 = brms::set_prior("student_t(3, 0, 2.5)", class = "sd"),
      # Note: LKJ prior is not included by default; if requested explicitly
      # via spec, it will be appended below only if a correlation parameter
      # actually exists in the model to avoid prior mismatch errors.
      lkj                   = brms::set_prior("lkj(2)", class = "cor")
    )
    acc <- list()
    for (p in spec$priors) {
      if (!is.null(p$use) && p$use %in% names(pri_list)) acc <- c(acc, pri_list[[p$use]])
    }
    if (length(acc) == 0) acc <- make_default_priors()
    pri <- acc
  }

  # Controls
  chains <- as.integer(Sys.getenv("BRMS_CHAINS", unset = as.character(spec$chains %||% 4)))
  iter <- as.integer(Sys.getenv("BRMS_ITER", unset = as.character(spec$iter %||% 2000)))
  warmup <- as.integer(Sys.getenv("BRMS_WARMUP", unset = as.character(spec$warmup %||% 1000)))
  adapt_delta <- as.numeric(Sys.getenv("BRMS_ADAPT_DELTA", unset = as.character(spec$adapt_delta %||% 0.95)))
  max_treedepth <- as.integer(Sys.getenv("BRMS_MAX_TREEDEPTH", unset = as.character(spec$max_treedepth %||% 12)))
  file_refit <- Sys.getenv("BRMS_FILE_REFIT", unset = "on_change")

  # Threading: allow within-chain parallelism when available
  n_threads <- suppressWarnings(as.integer(Sys.getenv("BRMS_THREADS", unset = Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))))
  if (is.na(n_threads) || n_threads < 1L) n_threads <- 1L
  if (n_threads > 1L) Sys.setenv(STAN_NUM_THREADS = n_threads)

  # Cache compiled model/fits for faster refits across runs
  # Use the provided output directory explicitly.
  cache_file <- file.path(outdir, paste0(spec$id, "_fit"))

  # Smoke mode: drastically reduce sampling for quick validation
  smoke_env <- tolower(Sys.getenv("BRMS_SMOKE", unset = "0"))
  smoke_opt <- isTRUE(getOption("sleepgen.bayes.smoke", FALSE))
  smoke <- smoke_env %in% c("1", "true", "yes") || smoke_opt
  if (isTRUE(smoke)) {
    chains <- min(chains, 2L)
    iter <- min(iter, 400L)
    warmup <- min(warmup, 200L)
    adapt_delta <- min(adapt_delta, 0.85)
    max_treedepth <- min(max_treedepth, 10L)
  }

  fml <- brms::bf(stats::as.formula(spec$formula))

  run_fit <- function(ad_delta, mtree) {
    brms::brm(
      formula = fml,
      data    = dd,
      family  = family_obj,
      prior   = pri,
      backend = "cmdstanr",
      threads = brms::threading(n_threads),
      chains = chains,
      iter = iter,
      warmup = warmup,
      control = list(adapt_delta = ad_delta, max_treedepth = mtree),
      save_pars = brms::save_pars(all = TRUE),
      file = cache_file,
      file_refit = file_refit,
      seed = 2025,
      refresh = as.integer(getOption("sleepgen.brms.refresh", 50)),
      silent = FALSE
    )
  }

  fit <- run_fit(adapt_delta, max_treedepth)

  # Basic diagnostics guard; auto-bump if needed
  try({
    summ <- posterior::summarise_draws(fit, default_convergence_measures = TRUE)
    rhat_bad <- any(is.finite(summ$rhat) & summ$rhat >= 1.01, na.rm = TRUE)
    # Divergences for cmdstan backend via nuts params
    div <- 0
    np <- try(brms::nuts_params(fit), silent = TRUE)
    if (!inherits(np, "try-error") && length(np)) {
      div <- sum(np$Parameter == "divergent__" & np$Value == 1L, na.rm = TRUE)
    }
    if (rhat_bad || div > 0) {
      # escalate controls
      fit <- run_fit(max(adapt_delta, 0.99), max(max_treedepth, 15L))
    }
  }, silent = TRUE)

  fit
}

# ---- Orchestrator ----
fit_model <- function(spec, df, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  start <- Sys.time()

  d <- switch(spec$special %||% "none",
    inference     = .build_inference(df),
    gating_min    = .build_gating_min(df),
    rt_choice_t2  = .build_rt_choice_t2(df),
    rt_choice_t2_correct = .build_rt_choice_t2_correct(df),
    banino_provenance  = .build_banino_provenance(df),
    none          = prep_for_spec(df, spec),
    prep_for_spec(df, spec)
  )

  # Ensure grouping variables are factors for all paths (including specials)
  if ("id" %in% names(d))   d$id   <- as.factor(d$id)
  if ("item" %in% names(d)) d$item <- as.factor(d$item)

  # Defensive diagnostics: if a factor is referenced in the formula but
  # has < 2 levels after filtering, fail fast with an informative message.
  # This avoids opaque "not enough degrees of freedom to define contrasts" errors.
  fml_txt <- as.character(spec$formula)
  # as.character returns c("~", "response", "terms") for formulas via yaml; be robust
  fml_txt <- paste(fml_txt, collapse = " ")
  check_factor_levels <- function(col, label = col) {
    if (grepl(paste0("\\b", col, "\\b"), fml_txt) && col %in% names(d)) {
      nl <- if (is.factor(d[[col]]) || is.ordered(d[[col]])) nlevels(d[[col]]) else NA_integer_
      if (!is.na(nl) && nl < 2L) {
        stop(sprintf(
          "Factor '%s' has < 2 levels after filtering; levels: [%s]. Adjust data/subset or model terms.",
          label,
          paste(levels(d[[col]]), collapse = ", ")
        ))
      }
    }
  }
  check_factor_levels("group_f", "group_f")
  check_factor_levels("time_f",  "time_f")
  check_factor_levels("pair_f",  "pair_f")

  # Factor contrasts: Time/Pair sum-coded; Group treatment-coded (Wake ref)
  # Only set contrasts when the factor has >= 2 levels to avoid contrast errors
  if ("time_f" %in% names(d)) {
    if (nlevels(d$time_f) > 1L) {
      contrasts(d$time_f) <- stats::contr.sum(nlevels(d$time_f))
    }
  }
  if ("pair_f" %in% names(d)) {
    if (nlevels(d$pair_f) > 1L) {
      contrasts(d$pair_f) <- stats::contr.sum(nlevels(d$pair_f))
    }
  }
  if ("group_f" %in% names(d)) {
    lvl <- levels(d$group_f)
    base <- which(lvl == "Wake")
    if (length(base) == 0L) {
      stop(
        "group_f is missing 'Wake' level; verify factor mapping. Levels found: ",
        paste(lvl, collapse = ", ")
      )
    }
    if (nlevels(d$group_f) > 1L) {
      contrasts(d$group_f) <- stats::contr.treatment(nlevels(d$group_f), base = base)
    }
  }

  # Optional assert for AB/BC-only specs to catch stale factor levels early
  if (!is.null(spec$pair_levels) && identical(sort(spec$pair_levels), c("ab", "bc"))) {
    stopifnot(nlevels(d$pair_f) == 2L)
  }

  fit <- switch(spec$engine,
    brms  = .fit_brms(spec, d, outdir),
    stop("Unknown engine: ", spec$engine)
  )

  rds <- file.path(outdir, paste0(spec$id, ".rds"))
  saveRDS(fit, rds)
  diag <- list()
  if (identical(spec$engine, "brms") && requireNamespace("posterior", quietly = TRUE)) {
    s <- try(posterior::summarise_draws(fit, default_convergence_measures = TRUE), silent = TRUE)
    if (!inherits(s, "try-error")) {
      diag$rhat_max <- suppressWarnings(max(s$rhat, na.rm = TRUE))
      diag$ess_bulk_min <- suppressWarnings(min(s$ess_bulk, na.rm = TRUE))
      diag$ess_tail_min <- suppressWarnings(min(s$ess_tail, na.rm = TRUE))
    }
    np <- try(brms::nuts_params(fit), silent = TRUE)
    if (!inherits(np, "try-error") && length(np)) {
      diag$n_divergent <- sum(np$Parameter == "divergent__" & np$Value == 1L, na.rm = TRUE)
    }
  }
  meta <- c(list(
    id = spec$id,
    engine = spec$engine,
    family = spec$family %||% NA_character_,
    started = as.character(start),
    ended = as.character(Sys.time()),
    elapsed_sec = as.numeric(difftime(Sys.time(), start, units = "secs"))
  ), diag)
  yaml::write_yaml(meta, file.path(outdir, paste0(spec$id, ".yml")))
  message(sprintf("[targets] DONE %s (%.1fs)", spec$id,
                  as.numeric(difftime(Sys.time(), start, units = "secs"))))
  rds
}

# Convenience helper: fit a single registry model by id
# Example CLI:
#   ./dev/run-in-env.sh Rscript -e 'source("R/fit_model.R"); fit_model_id("h2_ac_brms")'
fit_model_id <- function(id,
                         cfg_path = here::here("config", "models.yml"),
                         df_path  = here::here("data", "processed", "df_primary.rds"),
                         outdir   = here::here("outputs", "models")) {
  cfg <- yaml::read_yaml(cfg_path)
  matches <- vapply(cfg$models, function(s) identical(s$id, id), logical(1))
  if (!any(matches)) stop("Model id not found: ", id)
  spec <- cfg$models[[which(matches)[1]]]
  df <- readRDS(df_path)
  fit_model(spec, df, outdir)
}
