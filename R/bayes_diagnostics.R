compute_loo <- function(fit) {
  stopifnot(inherits(fit, "brmsfit"))
  # brms::loo returns a 'loo' object with useful slots
  lo <- try(brms::loo(fit), silent = TRUE)
  if (inherits(lo, "try-error")) return(NULL)
  out <- list(
    elpd_loo = unname(lo$estimates["elpd_loo", "Estimate"]),
    se_elpd_loo = unname(lo$estimates["elpd_loo", "SE"]),
    looic = unname(lo$estimates["looic", "Estimate"]),
    p_loo = unname(lo$estimates["p_loo", "Estimate"]),
    n = attr(lo, "nobs"),
    k_hat_summary = tryCatch(summary(lo)$diagnostics$`Pareto k`, error = function(e) NA)
  )
  out
}

save_loo <- function(fit_rds_path, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  fit <- readRDS(fit_rds_path)
  if (!inherits(fit, "brmsfit")) stop("Expected a brmsfit at ", fit_rds_path)
  lo <- compute_loo(fit)
  id <- tools::file_path_sans_ext(basename(fit_rds_path))
  out <- file.path(outdir, paste0(id, "_loo.rds"))
  saveRDS(lo, out)
  out
}

