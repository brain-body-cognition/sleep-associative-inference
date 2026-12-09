library(targets)
library(tarchetypes)

pkg_base <- c("yaml", "here", "dplyr", "lme4", "ordinal", "rlang")
bayes_enabled <- identical(Sys.getenv("ENABLE_BAYES"), "1")
if (bayes_enabled) {
  pkg_base <- c(pkg_base, "brms", "posterior", "tidybayes")
}
tar_option_set(packages = pkg_base)

source("R/fit_model.R")
source("R/summarise_fits.R")
source("R/bayes_diagnostics.R")

filter_specs <- function(specs, keep_bayes) {
  Filter(function(spec) {
    is_bayes <- identical(spec$controller, "bayes") || identical(spec$engine, "brms")
    identical(is_bayes, keep_bayes)
  }, specs)
}

pipeline <- list(
  tar_target(cfg_path, here::here("config", "models.yml"), format = "file"),
  tar_target(specs_list, yaml::read_yaml(cfg_path)$models),
  tar_target(specs_non_bayes, filter_specs(specs_list, keep_bayes = FALSE), iteration = "list"),
  tar_target(df_path, here::here("data", "processed", "df_primary.rds"), format = "file"),
  tar_target(df, readRDS(df_path)),
  tar_target(
    fit_path_non_bayes,
    fit_model(spec = specs_non_bayes, df = df, outdir = here::here("outputs", "models")),
    format = "file",
    pattern = map(specs_non_bayes),
    iteration = "list"
  )
)

if (bayes_enabled) {
  pipeline <- c(
    pipeline,
    list(
      tar_target(specs_bayes, filter_specs(specs_list, keep_bayes = TRUE), iteration = "list"),
      tar_target(
        fit_path_bayes,
        fit_model(spec = specs_bayes, df = df, outdir = here::here("outputs", "models")),
        format = "file",
        pattern = map(specs_bayes),
        iteration = "list"
      ),
      tar_target(
        brms_summaries,
        save_brms_summary(
          fit_rds_path = fit_path_bayes,
          outdir = here::here("outputs", "models", "brms_summary")
        ),
        format = "file",
        pattern = map(fit_path_bayes),
        iteration = "list",
        cue = tar_cue(mode = "always")
      ),
      tar_target(
        brms_preds,
        save_brms_preds(
          fit_rds_path = fit_path_bayes,
          outdir = here::here("outputs", "models", "brms_preds")
        ),
        format = "file",
        pattern = map(fit_path_bayes),
        iteration = "list",
        cue = tar_cue(mode = "always")
      ),
      tar_target(
        brms_loos,
        save_loo(
          fit_rds_path = fit_path_bayes,
          outdir = here::here("outputs", "models", "loo")
        ),
        format = "file",
        pattern = map(fit_path_bayes),
        iteration = "list"
      )
    )
  )
}

pipeline
