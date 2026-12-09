# Minimal helpers for emitting compact YAML summaries used by analysis reports

`%||%` <- function(x, y) if (is.null(x)) y else x

# Format numeric with fixed decimals (max 3 decimal places)
num <- function(x, digits = 2) {
  if (is.null(x) || length(x) == 0L || all(is.na(x))) return(NA_character_)
  # Enforce maximum of 3 decimal places
  digits <- min(digits, 3)
  formatC(as.numeric(x), format = "f", digits = digits)
}

# Strip leading zero for values in (0, 1)
.strip_leading_zero <- function(x_chr) sub("^0\\.", ".", x_chr)

# Format a proportion in [0, 1] with fixed decimals, no leading zero
prop_str <- function(x, digits = 2) {
  if (is.null(x) || length(x) == 0L || is.na(x)) return(NA_character_)
  xx <- as.numeric(x)
  if (!is.finite(xx)) return(NA_character_)
  .strip_leading_zero(sprintf(paste0("%.", digits, "f"), xx))
}

# Compact APA-style p label as string
# Rules: p < .001 → "< .001"; else "= .xxx" (3 d.p., no leading zero)
p_str <- function(p) {
  if (is.null(p) || length(p) == 0L || is.na(p)) return(NA_character_)
  pp <- as.numeric(p)
  if (!is.finite(pp)) return(NA_character_)
  if (pp < 0.001) {
    "< .001"
  } else {
    .strip_leading_zero(sprintf("%.3f", pp))
  }
}

# APA-style odds ratio string helper
# Example: OR = 1.23, 95% CI [1.01, 1.50], p = .042
apa_or <- function(or, low, high, p) {
  if (any(is.null(c(or, low, high, p))) || anyNA(c(or, low, high, p))) return(NA_character_)
  pp <- p_str(p)
  paste0(
    "OR = ", num(or, 2), ", 95% CI [", num(low, 2), ", ", num(high, 2), "], p ",
    if (startsWith(pp, "<")) pp else paste0("= ", pp)
  )
}

# Bayesian-style OR summary without p-values (e.g., for CrI)
or_cri_str <- function(or, low, high, digits = 2, label = "CrI") {
  if (any(is.null(c(or, low, high))) || anyNA(c(or, low, high))) return(NA_character_)
  sprintf(
    "*OR* = %s, 95%% %s [%s, %s]",
    num(or, digits),
    label,
    num(low, digits),
    num(high, digits)
  )
}

# Probability with 95% interval, no leading zero for values in [0,1]
prob_ci_str <- function(p, low, high, digits = 2) {
  if (any(is.null(c(p, low, high))) || anyNA(c(p, low, high))) return(NA_character_)
  paste0(
    prop_str(p, digits),
    " [",
    prop_str(low, digits),
    ", ",
    prop_str(high, digits),
    "]"
  )
}

# Generic estimate with interval (no special leading-zero rules)
diff_ci_str <- function(est, low, high, digits = 2) {
  if (any(is.null(c(est, low, high))) || anyNA(c(est, low, high))) return(NA_character_)
  paste0(num(est, digits), " [", num(low, digits), ", ", num(high, digits), "]")
}

# Format percentage with 1 decimal place and % sign
pct1 <- function(x) {
  if (is.null(x) || length(x) == 0L || is.na(x)) return(NA_character_)
  paste0(num(x, 1), "%")
}

# APA-style t string helper (df optional)
apa_t <- function(df = NA_real_, t = NA_real_, p = NA_real_, d = NA_real_) {
  parts <- list()
  if (!is.na(df) && !is.na(t)) {
    parts <- c(parts, sprintf("t(%s) = %s", num(df, 1), num(t, 2)))
  } else if (!is.na(t)) {
    parts <- c(parts, sprintf("t = %s", num(t, 2)))
  }
  if (!is.na(p)) {
    pp <- p_str(p)
    parts <- c(parts, paste0("p ", if (startsWith(pp, "<")) pp else paste0("= ", pp)))
  }
  if (!is.na(d)) parts <- c(parts, paste0("d = ", num(d, 2)))
  paste(parts, collapse = ", ")
}

# APA-style F string helper
apa_f <- function(df1 = NA_integer_, df2 = NA_integer_, f = NA_real_, p = NA_real_, eta_p2 = NA_real_) {
  parts <- list()
  if (!is.na(df1) && !is.na(df2) && !is.na(f)) {
    parts <- c(parts, sprintf("F(%s, %s) = %s", as.integer(df1), as.integer(df2), num(f, 2)))
  } else if (!is.na(f)) {
    parts <- c(parts, sprintf("F = %s", num(f, 2)))
  }
  if (!is.na(p)) {
    pp <- p_str(p)
    parts <- c(parts, paste0("p ", if (startsWith(pp, "<")) pp else paste0("= ", pp)))
  }
  if (!is.na(eta_p2)) parts <- c(parts, paste0("ηₚ² = ", num(eta_p2, 2)))
  paste(parts, collapse = ", ")
}

# --- Bayesian reporting helpers ---
# Note: OR values keep leading zeros (can exceed 1); probabilities strip them (bounded 0-1)

# Format odds ratio with 95% credible interval
# Example: *OR* = 1.23, 95% CrI [0.91, 1.58]
fmt_or_cri <- function(or, lo, hi, digits = 2) {
  sprintf("*OR* = %0.*f, 95%% CrI [%0.*f, %0.*f]", digits, or, digits, lo, digits, hi)
}

# Format probability with credible interval (no leading zeros)
# Example: .52 [.45, .58]
fmt_prob_cri <- function(p, lo, hi, digits = 2) {
  fmt <- paste0("%.", digits, "f")
  paste0(
    .strip_leading_zero(sprintf(fmt, p)), " [",
    .strip_leading_zero(sprintf(fmt, lo)), ", ",
    .strip_leading_zero(sprintf(fmt, hi)), "]"
  )
}

# Format difference estimate with credible interval (no leading zeros for bounded values)
# Example: .12 [.03, .21]
fmt_diff_cri <- function(est, lo, hi, digits = 2) {
  fmt <- paste0("%.", digits, "f")
  paste0(
    .strip_leading_zero(sprintf(fmt, est)), " [",
    .strip_leading_zero(sprintf(fmt, lo)), ", ",
    .strip_leading_zero(sprintf(fmt, hi)), "]"
  )
}

# Format a single probability value (no leading zero)
# Example: .52
fmt_prob <- function(p, digits = 2) {
  .strip_leading_zero(sprintf(paste0("%.", digits, "f"), p))
}

# Recursively merge lists (b overrides a)
list_merge <- function(a, b) {
  if (is.null(a)) return(b)
  if (is.null(b)) return(a)
  for (nm in names(b)) {
    if (!is.null(a[[nm]]) && is.list(a[[nm]]) && is.list(b[[nm]])) {
      a[[nm]] <- list_merge(a[[nm]], b[[nm]])
    } else {
      a[[nm]] <- b[[nm]]
    }
  }
  a
}

# Format raw numeric values to prevent scientific notation and limit decimals
format_numeric_values <- function(obj, max_decimals = 3) {
  if (is.null(obj)) return(obj)
  if (is.numeric(obj)) {
    # Handle very small p-values that should be formatted to avoid scientific notation
    if (length(obj) == 1 && is.finite(obj) && obj > 0) {
      # For very small values that would show as scientific notation, format as fixed decimal
      if (obj < 1e-10) {
        return(0)  # Round extremely small values to 0
      } else if (obj < 0.001) {
        # Format small p-values with more decimals to avoid scientific notation
        return(round(obj, 10))  # Will be handled by p_str() properly
      }
    }
    # Format other numeric values
    if (length(obj) == 1 && is.finite(obj)) {
      # Use up to max_decimals but avoid scientific notation
      formatted <- sprintf(paste0("%.", max_decimals, "f"), obj)
      # Remove trailing zeros after the decimal point
      formatted <- gsub("0+$", "", formatted)
      formatted <- gsub("\\.$", "", formatted)
      # If it's an integer value, return as integer
      if (obj == round(obj)) {
        return(as.integer(round(obj)))
      }
      return(as.numeric(formatted))
    }
    return(obj)
  }
  if (is.list(obj)) {
    return(lapply(obj, format_numeric_values, max_decimals = max_decimals))
  }
  return(obj)
}

# Write/merge a namespace under outputs/summary.yml
# If replace = TRUE, the namespace is overwritten instead of merged.
write_summary <- function(ns, values, path = here::here("outputs", "summary.yml"), replace = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  
  # Format numeric values to prevent scientific notation and limit decimals
  values <- format_numeric_values(values)
  
  cur <- if (file.exists(path)) yaml::read_yaml(path) else list()
  if (isTRUE(replace)) {
    cur[[ns]] <- values
  } else {
    cur[[ns]] <- list_merge(cur[[ns]], values)
  }
  yaml::write_yaml(cur, path)
  invisible(path)
}
