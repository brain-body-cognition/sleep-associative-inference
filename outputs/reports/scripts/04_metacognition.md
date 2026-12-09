# Metacognition descriptives (T1 confidence and T2 source classification)
Shane Lindsay

- [T1 confidence](#t1-confidence)
- [T2 source-classification
  accuracy](#t2-source-classification-accuracy)

Descriptive summaries reported in the manuscript: participant-level T1
confidence for A–B and B–C pairs, and T2 source-classification accuracy
by schedule and trial type. Inferential models of these measures are
fitted with brms (see `config/models.yml`).

``` r
df <- readr::read_rds(here("data/processed/df_primary.rds")) %>%
  mutate(d_learning_confidence = as.numeric(d_learning_confidence))
```

## T1 confidence

Ratings range from 1 = definitely correct to 3 = just guessing. Ratings
recorded after an omitted choice are excluded upstream.

``` r
t1_conf <- df %>%
  filter(time_point == "T1", type %in% c("ab", "bc"), !is.na(d_learning_confidence)) %>%
  group_by(id, type) %>%
  summarise(mean_confidence = mean(d_learning_confidence), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = mean_confidence) %>%
  filter(!is.na(ab), !is.na(bc))

conf_summary <- function(x) {
  list(mean = mean(x), sd = sd(x), mean_str_2dp = num(mean(x), 2), sd_str_2dp = num(sd(x), 2))
}
confidence <- list(t1 = list(ab = conf_summary(t1_conf$ab), bc = conf_summary(t1_conf$bc)))
str(confidence)
```

    List of 1
     $ t1:List of 2
      ..$ ab:List of 4
      .. ..$ mean        : num 1.4
      .. ..$ sd          : num 0.354
      .. ..$ mean_str_2dp: chr "1.40"
      .. ..$ sd_str_2dp  : chr "0.35"
      ..$ bc:List of 4
      .. ..$ mean        : num 1.51
      .. ..$ sd          : num 0.386
      .. ..$ mean_str_2dp: chr "1.51"
      .. ..$ sd_str_2dp  : chr "0.39"

## T2 source-classification accuracy

Participant-level percentage of correct source classifications
(direct-source responses on A–B and B–C trials; indirect-source
responses on A–C trials).

``` r
source_acc <- df %>%
  filter(time_point == "T2", !is.na(d_correct)) %>%
  group_by(id, group, type) %>%
  summarise(pct = 100 * mean(d_correct), .groups = "drop") %>%
  group_by(group, type) %>%
  summarise(n = n(), mean_pct = mean(pct), se_pct = sd(pct) / sqrt(n), .groups = "drop")
source_acc
```

    # A tibble: 6 × 5
      group type      n mean_pct se_pct
      <chr> <chr> <int>    <dbl>  <dbl>
    1 AM_PM ab       75     65.3   2.39
    2 AM_PM ac       75     59.4   2.84
    3 AM_PM bc       75     61.7   2.45
    4 PM_AM ab       92     67.6   2.44
    5 PM_AM ac       92     54.7   2.69
    6 PM_AM bc       92     63.9   2.37

``` r
acc <- list()
for (tp in c("ab", "bc", "ac")) {
  for (g in c("AM_PM", "PM_AM")) {
    row <- filter(source_acc, type == tp, group == g)
    key <- if (g == "AM_PM") "wake" else "sleep"
    acc[[tp]][[key]] <- list(
      mean_pct = row$mean_pct, se_pct = row$se_pct,
      mean_pct_str = pct1(row$mean_pct), se_pct_str = num(row$se_pct, 1),
      mean_pct_str_1dp = num(row$mean_pct, 1), se_pct_str_1dp = num(row$se_pct, 1)
    )
  }
}
```

``` r
write_summary("confidence", confidence, replace = TRUE)
write_summary("source", list(acc = list(t2 = acc)), replace = TRUE)
```

``` r
sessionInfo()
```

    R version 4.5.3 (2026-03-11)
    Platform: x86_64-conda-linux-gnu
    Running under: CachyOS

    Matrix products: default
    BLAS/LAPACK: /home/sl/.local/share/mamba/envs/r-bayes/lib/libopenblasp-r0.3.30.so;  LAPACK version 3.12.0

    locale:
     [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
     [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
     [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   

    time zone: Europe/London
    tzcode source: system (glibc)

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
     [1] yaml_2.3.12     here_1.0.2      lubridate_1.9.4 forcats_1.0.1  
     [5] stringr_1.6.0   dplyr_1.1.4     purrr_1.2.1     readr_2.1.6    
     [9] tidyr_1.3.2     tibble_3.3.1    ggplot2_4.0.1   tidyverse_2.0.0

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6       jsonlite_2.0.0     compiler_4.5.3     tidyselect_1.2.1  
     [5] scales_1.4.0       fastmap_1.2.0      R6_2.6.1           generics_0.1.4    
     [9] knitr_1.51         rprojroot_2.1.1    pillar_1.11.1      RColorBrewer_1.1-3
    [13] tzdb_0.5.0         rlang_1.1.7        utf8_1.2.6         stringi_1.8.9     
    [17] xfun_0.56          S7_0.2.1           otel_0.2.0         timechange_0.3.0  
    [21] cli_3.6.5          withr_3.0.2        magrittr_2.0.4     digest_0.6.39     
    [25] grid_4.5.3         hms_1.1.4          lifecycle_1.0.5    vctrs_0.6.5       
    [29] evaluate_1.0.5     glue_1.8.0         farver_2.1.2       rmarkdown_2.30    
    [33] tools_4.5.3        pkgconfig_2.0.3    htmltools_0.5.9   
