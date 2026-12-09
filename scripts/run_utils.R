#!/usr/bin/env Rscript
# Lightweight run utilities
# - Uses RUN_DIR when set; otherwise writes a local run directory under outputs/runs.

suppressWarnings(suppressPackageStartupMessages({
  have_jsonlite <- requireNamespace("jsonlite", quietly = TRUE)
  have_fs <- requireNamespace("fs", quietly = TRUE)
}))

.now_iso <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")

run_dir <- function(create = TRUE) {
  rd <- Sys.getenv("RUN_DIR", unset = "")
  if (rd == "") {
    stamp <- format(Sys.time(), "%Y%m%d-%H%M%S")
    rd <- file.path("outputs", "runs", paste0("local-", stamp, "-", Sys.getpid()))
  }
  if (create && !dir.exists(rd)) dir.create(rd, recursive = TRUE, showWarnings = FALSE)
  rd
}

touch_heartbeat <- function() {
  rd <- run_dir(TRUE)
  fn <- file.path(rd, ".heartbeat")
  cat(.now_iso(), file = fn)
  invisible(normalizePath(fn, mustWork = FALSE))
}

mark_success <- function() {
  rd <- run_dir(TRUE)
  file.create(file.path(rd, "_SUCCESS"))
  invisible(rd)
}

mark_failed <- function() {
  rd <- run_dir(TRUE)
  file.create(file.path(rd, "_FAILED"))
  invisible(rd)
}

.read_diag_json <- function(path) {
  if (!have_jsonlite || !file.exists(path)) return(list())
  tryCatch(jsonlite::read_json(path, simplifyVector = TRUE), error = function(e) list())
}

.write_diag_json <- function(path, x) {
  if (!have_jsonlite) return(invisible(FALSE))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(x, path, auto_unbox = TRUE)
  invisible(TRUE)
}

.write_diag_txt <- function(path, x) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  kv <- vapply(names(x), function(k) paste0(k, "=", x[[k]]), character(1))
  writeLines(kv, path)
  invisible(TRUE)
}

# Merge and write extra diagnostics into RUN_DIR/diagnostics.(json|txt)
# Usage: write_diagnostics(rhat_max = 1.05, n_divergent = 0)
write_diagnostics <- function(..., .list = NULL) {
  rd <- run_dir(TRUE)
  add <- list(...)
  if (!is.null(.list)) add <- utils::modifyList(add, .list)
  # Coerce values to character for the text diagnostics file.
  add_txt <- lapply(add, function(v) paste(v, collapse = ","))
  dj <- file.path(rd, "diagnostics.json")
  cur <- .read_diag_json(dj)
  merged <- utils::modifyList(cur, add)
  ok_json <- try(.write_diag_json(dj, merged), silent = TRUE)
  dt <- file.path(rd, "diagnostics.txt")
  .write_diag_txt(dt, lapply(merged, as.character))
  invisible(isTRUE(ok_json))
}

# Example helper to log progress ticks from long loops
log_tick <- function(step = NULL, total = NULL) {
  rd <- run_dir(TRUE)
  msg <- paste0(.now_iso(), " step=", step %||% "?", "/", total %||% "?")
  cat(msg, file = file.path(rd, ".heartbeat"))
  invisible(msg)
}

`%||%` <- function(a, b) if (!is.null(a) && length(a) && !is.na(a)) a else b

