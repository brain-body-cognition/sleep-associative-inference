#' Axon ggplot2 theme & palettes (APA-lean, legend-in-panel)
#'
#' Usage:
#'   source(here::here("scripts/assets/theme_axon.R"))
#'   p + theme_axon() + scale_colour_axon("vomit3")
#'   ggsave_journal("fig1.tif", p, layout = "single")
#'
#' Defaults:
#'   - Legend inside top-right of panel
#'   - Plot titles disabled (APA style: titles in captions)
#'   - Optional boxed panels (boxed = TRUE)
#'   - Colour-friendly but print-safe (shapes/linetypes helpers)

# -------------------------------------------------
# Palettes (Okabe–Ito family)
# -------------------------------------------------
axon_palette_core <- c(
  "#3B4CCA",  # dark blue
  "#FD8D3C",  # orange
  "#6BA292",  # teal/green
  "#E31A1C",  # red
  "#756BB1",  # purple
  "#17BECF"   # cyan
)

# "Vomit 3": green / yellow / orange (colour-blind safe)
axon_palette_vomit3 <- c(
  "#009E73",  # bluish green
  "#F0E442",  # yellow
  "#E69F00"   # orange
)

axon_palette_group <- c(
  "AM–PM" = axon_palette_core[[1]],
  "PM–AM" = axon_palette_core[[2]]
)

axon_fill_alpha <- 0.18
axon_raw_point_alpha <- 0.22
axon_group_linewidth <- 0.95
axon_group_point_size <- 2.6
axon_group_errorbar_width <- 0.12
axon_group_errorbar_linewidth <- 0.95

.axon_pal <- function(type = c("core", "vomit3")) {
  type <- match.arg(type)
  vals <- if (type == "core") axon_palette_core else axon_palette_vomit3
  scales::manual_pal(vals)
}

recode_group_publication <- function(x, allow_na = FALSE) {
  x_chr <- as.character(x)
  recoded <- dplyr::recode(
    x_chr,
    AM_PM = "AM–PM",
    PM_AM = "PM–AM",
    Wake = "AM–PM",
    Sleep = "PM–AM",
    `AM–PM` = "AM–PM",
    `PM–AM` = "PM–AM",
    .default = NA_character_,
    .missing = NA_character_
  )

  unmatched <- sort(unique(x_chr[!is.na(x_chr) & is.na(recoded)]))
  if (length(unmatched) > 0 && !allow_na) {
    stop(
      sprintf(
        "Unmatched group labels in publication figure data: %s",
        paste(unmatched, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  factor(recoded, levels = names(axon_palette_group))
}

scale_colour_group_axon <- function(...) {
  ggplot2::scale_colour_manual(
    values = axon_palette_group,
    limits = names(axon_palette_group),
    breaks = names(axon_palette_group),
    ...
  )
}

scale_color_group_axon <- scale_colour_group_axon

scale_fill_group_axon <- function(...) {
  ggplot2::scale_fill_manual(
    values = axon_palette_group,
    limits = names(axon_palette_group),
    breaks = names(axon_palette_group),
    ...
  )
}

assert_plot_data <- function(data, cols = NULL, label = "Plot data") {
  if (!is.data.frame(data) || nrow(data) == 0) {
    stop(sprintf("%s is empty.", label), call. = FALSE)
  }

  if (!is.null(cols)) {
    missing_cols <- setdiff(cols, names(data))
    if (length(missing_cols) > 0) {
      stop(
        sprintf(
          "%s is missing required columns: %s",
          label,
          paste(missing_cols, collapse = ", ")
        ),
        call. = FALSE
      )
    }

    if (all(vapply(cols, function(col) all(is.na(data[[col]])), logical(1)))) {
      stop(
        sprintf(
          "%s only contains missing values for: %s",
          label,
          paste(cols, collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }

  invisible(data)
}

# -------------------------------------------------
# Theme: APA-lean with legend inside; boxed optional
# -------------------------------------------------
theme_axon <- function(base_size = 9,
                       base_family = "",
                       boxed = FALSE,
                       legend_pos = c(0.98, 0.98)) {
  # Use minimal + manual tweaks so axes/legend are consistent across ggplot versions
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) %+replace%
    ggplot2::theme(
      # Panel & grid (APA: no gridlines by default)
      panel.border        = if (boxed) ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.6) else ggplot2::element_blank(),
      panel.grid.major.y  = ggplot2::element_blank(),
      panel.grid.major.x  = ggplot2::element_blank(),
      panel.grid.minor    = ggplot2::element_blank(),
      plot.background     = ggplot2::element_rect(fill = "white", colour = NA),
      # Axes & ticks (ensure visible x/y axis lines and titles)
      axis.line           = ggplot2::element_line(colour = "black", linewidth = 0.5),
      axis.line.x         = ggplot2::element_line(colour = "black", linewidth = 0.5),
      axis.line.y         = ggplot2::element_line(colour = "black", linewidth = 0.5),
      axis.ticks          = ggplot2::element_line(colour = "black", linewidth = 0.4),
      axis.ticks.length   = grid::unit(2, "mm"),
      axis.title          = ggplot2::element_text(face = "plain"),
      axis.title.x        = ggplot2::element_text(face = "plain", margin = ggplot2::margin(t = 8)),
      # Ensure y-axis title is vertical (not horizontal)
      axis.title.y        = ggplot2::element_text(face = "plain", angle = 90, margin = ggplot2::margin(r = 10)),
      axis.text           = ggplot2::element_text(colour = "black"),
      # Titles (APA: disabled on figure)
      plot.title.position = "plot",
      plot.title          = ggplot2::element_blank(),
      plot.subtitle       = ggplot2::element_blank(),
      # Legend: inside panel, compact, no background box
      legend.position      = legend_pos,
      legend.position.inside = legend_pos, # ggplot >=3.5 uses this
      legend.justification = c("right", "top"),
      legend.direction     = "vertical",
      legend.title         = ggplot2::element_blank(),
      legend.background    = ggplot2::element_blank(),
      legend.key           = ggplot2::element_blank(),
      legend.key.height    = grid::unit(9, "pt"),
      legend.key.width     = grid::unit(12, "pt"),
      legend.text          = ggplot2::element_text(size = base_size - 0.5),
      # Facets with thin strip boxes
      strip.background   = ggplot2::element_rect(fill = "white", colour = "black", linewidth = 0.6),
      strip.text         = ggplot2::element_text(face = "bold"),
      # Margins
      plot.margin = ggplot2::margin(6, 6, 6, 6)
    )
}

# A grayscale-flavoured variant (keeps theme; pair with scale_*_grey if desired)
theme_axon_bw <- function(base_size = 9, base_family = "Arial", boxed = FALSE, legend_pos = c(0.98, 0.98)) {
  theme_axon(base_size = base_size, base_family = base_family, boxed = boxed, legend_pos = legend_pos) %+replace%
    ggplot2::theme()
}

# -------------------------------------------------
# Unified scale helpers (type = "core" or "vomit3")
# -------------------------------------------------
scale_colour_axon <- function(type = c("core", "vomit3"), ...) {
  t <- match.arg(type)
  # Use modern signature (ggplot2 >= 3.5): drop deprecated scale_name argument
  ggplot2::discrete_scale(aesthetics = "colour", palette = .axon_pal(t), ...)
}
scale_color_axon <- scale_colour_axon

scale_fill_axon <- function(type = c("core", "vomit3"), ...) {
  t <- match.arg(type)
  # Use modern signature (ggplot2 >= 3.5): drop deprecated scale_name argument
  ggplot2::discrete_scale(aesthetics = "fill", palette = .axon_pal(t), ...)
}

# Shapes & linetypes for print/b&w accessibility
scale_shape_axon <- function(...) {
  ggplot2::scale_shape_manual(values = c(16, 17, 15, 3, 7, 8), ...)
}
scale_linetype_axon <- function(...) {
  ggplot2::scale_linetype_manual(values = c("solid","dashed","dotted","dotdash","longdash","twodash"), ...)
}

# -------------------------------------------------
# Optional: sensible geom defaults (call once per session)
# -------------------------------------------------
axon_apply_defaults <- function() {
  ggplot2::update_geom_defaults("line",       list(linewidth = 0.6))
  ggplot2::update_geom_defaults("path",       list(linewidth = 0.6))
  ggplot2::update_geom_defaults("abline",     list(linewidth = 0.6))
  ggplot2::update_geom_defaults("hline",      list(linewidth = 0.6))
  ggplot2::update_geom_defaults("vline",      list(linewidth = 0.6))
  ggplot2::update_geom_defaults("segment",    list(linewidth = 0.6))
  ggplot2::update_geom_defaults("errorbar",   list(linewidth = axon_group_errorbar_linewidth, width = axon_group_errorbar_width))
  ggplot2::update_geom_defaults("pointrange", list(linewidth = 0.6))
  ggplot2::update_geom_defaults("point",      list(size = axon_group_point_size))
  ggplot2::update_geom_defaults("bar",        list(linewidth = 0.6, colour = "black"))
  ggplot2::update_geom_defaults("col",        list(linewidth = 0.6, colour = "black"))
  ggplot2::update_geom_defaults("boxplot",    list(linewidth = 0.6, outlier.size = 1.6))
  invisible(TRUE)
}

# -------------------------------------------------
# Publication saver: PNG only (journal-friendly sizes)
# widths: single (85mm), one-half (114mm), double (174mm)
# -------------------------------------------------
ggsave_journal <- function(filename, plot, layout = c("single","onehalf","double"),
                           height_ratio = 0.70, dpi = 600, bg = "white", ...) {
  layout <- match.arg(layout)
  mm <- switch(layout,
               single  = 85,   # ~3.35 in
               onehalf = 114,  # ~4.49 in
               double  = 174)  # ~6.85 in
  width_in  <- mm / 25.4
  height_in <- width_in * height_ratio
  out_dir <- here::here("outputs/figures/publication")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  base <- file.path(out_dir, tools::file_path_sans_ext(filename))
  ggplot2::ggsave(paste0(base, ".png"), plot, width = width_in, height = height_in,
                  units = "in", dpi = dpi, device = "png", bg = bg, ...)
  message("Saved (PNG, ", layout, "): ", paste0(base, ".png"))
}

# -------------------------------------------------
# Back-compat: ggsave_publication wrapper (PNG-only)
# -------------------------------------------------
ggsave_publication <- function(filename, plot, width = 8, height = 6, dpi = 300, bg = "white", ...) {
  # Approximate layout by width in inches
  layout <- if (is.null(width)) {
    "double"
  } else if (width <= 3.6) {
    "single"
  } else if (width <= 4.6) {
    "onehalf"
  } else {
    "double"
  }
  hr <- if (!is.null(width) && !is.null(height) && width > 0) height / width else 0.70
  ggsave_journal(paste0(tools::file_path_sans_ext(filename), ".png"), plot,
                 layout = layout, height_ratio = hr, dpi = max(300, dpi), bg = bg, ...)
}
