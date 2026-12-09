# 05 Publication Figures and Tables


# Overview

Generates publication-quality figures and tables from packaged model
outputs. Also saves previewable images and lists generated artefacts for
quick verification.

## Outputs

- Figures: `outputs/figures/publication/*.png`
- Tables: `outputs/tables/publication/tbl_core_descriptives.ft.rds` (+
  `tbl_core_descriptives.md`)
- Model specs: `outputs/tables/publication/tbl_models.ft.rds` (+
  `tbl_models.md`)

## Code

    ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ✔ dplyr     1.1.4     ✔ readr     2.1.6
    ✔ forcats   1.0.1     ✔ stringr   1.6.0
    ✔ ggplot2   4.0.1     ✔ tibble    3.3.1
    ✔ lubridate 1.9.4     ✔ tidyr     1.3.2
    ✔ purrr     1.2.1     
    ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ✖ dplyr::filter() masks stats::filter()
    ✖ dplyr::lag()    masks stats::lag()
    ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors
    here() starts at /tmp/osf_render

    here() starts at /tmp/osf_render


    Attaching package: 'flextable'


    The following object is masked from 'package:purrr':

        compose


    Welcome to emmeans.
    Caution: You lose important information if you filter this package's results.
    See '? untidy'

    [1] "# Helper to write a lightweight Markdown (pipe) table with optional caption + id"

    Saved (PNG, double): /tmp/osf_render/outputs/figures/publication/fig_three_way_interaction.png
    Saved (PNG, double): /tmp/osf_render/outputs/figures/publication/fig_confidence_ratings.png

    Warning: Removed 149 rows containing missing values or values outside the scale range
    (`geom_point()`).

    Saved (PNG, double): /tmp/osf_render/outputs/figures/publication/fig_ac_source_calibration.png
    Saved (PNG, double): /tmp/osf_render/outputs/figures/publication/fig_indirect_inference_t2.png

    [1] "# (Removed duplicate three_way_tbl write block; consolidated above)"

    Loading required namespace: rstan
    Saved (PNG, double): /tmp/osf_render/outputs/figures/publication/fig_source_sleep_interaction.png
    Saved (PNG, double): /tmp/osf_render/outputs/figures/publication/fig_premise_strength_sleep_interaction.png
    Saved (PNG, double): /tmp/osf_render/outputs/figures/publication/fig_rt_by_group.png

## Summary and Checks

| Figures                                    |
|:-------------------------------------------|
| fig_three_way_interaction.png              |
| fig_indirect_inference_t2.png              |
| fig_rt_by_group.png                        |
| fig_ac_source_calibration.png              |
| fig_source_sleep_interaction.png           |
| fig_confidence_ratings.png                 |
| fig_premise_strength_sleep_interaction.png |

Reported data figures (7)

| Tables                       |
|:-----------------------------|
| tbl_core_descriptives.ft.rds |
| tbl_core_descriptives.md     |
| tbl_models.ft.rds            |
| tbl_models.md                |
| tbl_s1_fixed_effects.ft.rds  |
| tbl_s1_fixed_effects.md      |

Tables (6)

### Figure Thumbnails

Below are embedded previews of any generated PNG figures for a quick
visual check.

    ![](../../figures/publication/fig_three_way_interaction.png)
    ![](../../figures/publication/fig_indirect_inference_t2.png)
    ![](../../figures/publication/fig_rt_by_group.png)
    ![](../../figures/publication/fig_ac_source_calibration.png)
    ![](../../figures/publication/fig_source_sleep_interaction.png)
    ![](../../figures/publication/fig_confidence_ratings.png)
    ![](../../figures/publication/fig_premise_strength_sleep_interaction.png)
