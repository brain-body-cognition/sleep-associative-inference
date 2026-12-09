# Bayesian Models (brms)


``` r
here::i_am("scripts/06_bayesian_models.qmd")
```

    here() starts at /tmp/osf_render

``` r
source("scripts/run_utils.R")
smoke_flag <- tolower(Sys.getenv("BRMS_SMOKE", "0")) %in% c("1","true","yes")
print(tibble::tibble(smoke_mode = smoke_flag))
```

    # A tibble: 1 × 1
      smoke_mode
      <lgl>     
    1 FALSE     

``` r
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
library(readr)
library(tidyr)
library(ggplot2)
library(yaml)
source("R/summarise_fits.R")
source("scripts/run_utils.R")
```

## Fits discovered

``` r
fits_dir <- here::here("outputs","models")
ymls <- list.files(fits_dir, pattern = "\\.yml$", full.names = TRUE)
rds  <- list.files(fits_dir, pattern = "\\.rds$", full.names = TRUE)
length(ymls); length(rds)
```

    [1] 12

    [1] 14

``` r
# Identify brms fits by peeking at RDS class
is_brms <- function(path) {
  ok <- FALSE
  try({
    obj <- readRDS(path)
    ok <- inherits(obj, "brmsfit")
  }, silent = TRUE)
  ok
}

brms_rds <- Filter(is_brms, rds)
brms_ids <- tools::file_path_sans_ext(basename(brms_rds))
# Use tibble printing to allow n = Inf without error
tibble::tibble(id = brms_ids) %>% print(n = Inf)
```

    # A tibble: 14 × 1
       id                           
       <chr>                        
     1 banino_monotonic             
     2 h1_max_brms                  
     3 h1_sss_brms                  
     4 h2_ac_brms                   
     5 h2_sss_brms                  
     6 h3_confidence_cumulative     
     7 h4_source_ac_cumulative      
     8 h4_source_cumulative         
     9 h5_inference_brms            
    10 h6_gating_min_brms           
    11 h7_rt_choice_correct_gaussian
    12 h7_rt_choice_gaussian        
    13 high_perf_bayes_ac_hi        
    14 review_response_t1_both      

## Diagnostics table (from summary.yml)

``` r
sumy_path <- here::here("outputs","summary.yml")
stopifnot(file.exists(sumy_path))
sumy <- yaml::read_yaml(sumy_path)
if (is.null(sumy$brms) || !length(sumy$brms)) {
  stop("No brms diagnostics found in outputs/summary.yml. Run: make brms-assets")
}
model_ids <- vapply(yaml::read_yaml(here::here("config", "models.yml"))$models, function(m) m$id, "")
stopifnot(all(model_ids %in% names(sumy$brms)))
diags <- dplyr::bind_rows(lapply(model_ids, function(id) {
  d <- sumy$brms[[id]]
  tibble::tibble(id = id,
                 rhat_max = d$rhat_max %||% NA_real_,
                 ess_bulk_min = d$ess_bulk_min %||% NA_real_,
                 ess_tail_min = d$ess_tail_min %||% NA_real_,
                 n_divergent = d$n_divergent %||% NA_integer_)
})) %>% dplyr::arrange(id)
knitr::kable(diags, digits = 3, caption = "Convergence diagnostics for brms fits (from summary.yml)")
```

| id                            | rhat_max | ess_bulk_min | ess_tail_min | n_divergent |
|:------------------------------|---------:|-------------:|-------------:|------------:|
| banino_monotonic              |    1.011 |      977.556 |     1588.827 |           0 |
| h1_max_brms                   |    1.011 |      516.533 |     1080.868 |           0 |
| h1_sss_brms                   |    1.010 |      517.267 |      655.687 |           0 |
| h2_ac_brms                    |    1.008 |      647.232 |     1070.529 |           0 |
| h2_sss_brms                   |    1.009 |      672.617 |     1272.018 |           0 |
| h3_confidence_cumulative      |    1.009 |      380.319 |      430.274 |           0 |
| h4_source_ac_cumulative       |    1.003 |     1860.122 |     3989.921 |           0 |
| h4_source_cumulative          |    1.006 |      495.374 |      937.914 |           0 |
| h5_inference_brms             |    1.006 |      583.814 |     1315.130 |           0 |
| h6_gating_min_brms            |    1.011 |      653.636 |     1110.947 |           0 |
| h7_rt_choice_correct_gaussian |    1.009 |      421.598 |      533.481 |           0 |
| h7_rt_choice_gaussian         |    1.008 |      603.932 |     1188.817 |           0 |

Convergence diagnostics for brms fits (from summary.yml)

## Diagnostics summary

``` r
# Pull quick diagnostics from YAML sidecars where available
read_meta <- function(f) tryCatch(yaml::read_yaml(f), error = function(e) NULL)
meta <- lapply(ymls, read_meta)
meta <- meta[!vapply(meta, is.null, logical(1))]
mdf <- bind_rows(lapply(meta, as.data.frame))
if (nrow(mdf)) {
  cols <- c("id","engine","started","ended","elapsed_sec","n_divergent","rhat_max","ess_bulk_min","ess_tail_min")
  mdf %>% 
    dplyr::filter(engine == "brms") %>%
    dplyr::select(dplyr::any_of(cols)) %>%
    dplyr::arrange(id) %>%
    knitr::kable(digits = 3, caption = "Run metadata for brms fits (with any available diagnostics)")
} else {
  cat("No YAML diagnostics found. Have you run models-bayes?")
}
```

| id | engine | started | ended | elapsed_sec | n_divergent | rhat_max | ess_bulk_min | ess_tail_min |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|
| banino_monotonic | brms | 2026-06-30 12:12:42.587943 | 2026-06-30 12:26:23.465222 | 820.877 | 0 | NA | NA | NA |
| h1_max_brms | brms | 2026-06-30 12:12:34.259768 | 2026-06-30 12:53:14.390551 | 2440.131 | 0 | NA | NA | NA |
| h1_sss_brms | brms | 2026-10-24 23:48:37.179728 | 2026-10-25 00:00:01.303368 | 684.124 | 0 | 1.010 | 517.267 | 655.687 |
| h2_ac_brms | brms | 2026-06-30 12:12:34.124863 | 2026-06-30 12:15:55.596399 | 201.472 | 0 | NA | NA | NA |
| h2_sss_brms | brms | 2026-10-25 00:00:09.893216 | 2026-10-25 00:01:51.942983 | 102.050 | 0 | 1.009 | 672.617 | 1272.018 |
| h3_confidence_cumulative | brms | 2026-11-07 07:26:14.84028 | 2026-11-07 07:35:13.521857 | 538.682 | 0 | NA | NA | NA |
| h4_source_ac_cumulative | brms | 2026-11-07 07:26:17.391057 | 2026-11-07 07:53:37.658735 | 1640.268 | 0 | NA | NA | NA |
| h4_source_cumulative | brms | 2026-11-07 07:26:19.248557 | 2026-11-07 07:38:02.804143 | 703.556 | 0 | NA | NA | NA |
| h5_inference_brms | brms | 2026-06-30 12:12:42.141927 | 2026-06-30 12:21:04.942484 | 502.801 | 0 | NA | NA | NA |
| h6_gating_min_brms | brms | 2026-06-30 12:12:41.838175 | 2026-06-30 12:20:56.186605 | 494.349 | 0 | NA | NA | NA |
| h7_rt_choice_correct_gaussian | brms | 2026-10-24 23:41:01.032471 | 2026-10-24 23:48:28.261194 | 447.229 | 0 | 1.009 | 421.598 | 533.481 |
| h7_rt_choice_gaussian | brms | 2026-11-07 08:42:56.269262 | 2026-11-07 08:57:19.819464 | 863.550 | 0 | NA | NA | NA |

Run metadata for brms fits (with any available diagnostics)

## Posterior predictive checks (selected)

``` r
set.seed(20260608)
pp_subset <- head(brms_rds, 2)
for (p in pp_subset) {
  fit <- readRDS(p)
  cat("\n### pp_check: ", tools::file_path_sans_ext(basename(p)), "\n", sep = "")
  # Use a light pp_check in smoke mode to avoid heavy draws
  print(try(brms::pp_check(fit, ndraws = 50), silent = TRUE))
}
```

    ### pp_check: banino_monotonic

    Loading required namespace: rstan

![](06_bayesian_models_files/figure-commonmark/unnamed-chunk-5-1.png)

    ### pp_check: h1_max_brms

![](06_bayesian_models_files/figure-commonmark/unnamed-chunk-5-2.png)

## Predicted summaries (selected)

``` r
summarise_one <- function(rds_path) {
  fit <- readRDS(rds_path)
  sm <- summarise_brms_fit(fit)
  list(id = tools::file_path_sans_ext(basename(rds_path)), diag = sm$diag, preds = sm$preds)
}

set.seed(20260608)
sel <- head(brms_rds, 6)
summ <- lapply(sel, summarise_one)

# Show predictions where available
for (s in summ) {
  cat("\n### ", s$id, "\n", sep = "")
  if (!is.null(s$preds)) {
    print(knitr::kable(s$preds, digits = 3, caption = paste0("Predicted means: ", s$id)))
  } else {
    cat("(no predictions available)\n")
  }
}
```

    ### banino_monotonic


    Table: Predicted means: banino_monotonic

    |group_f |  mean|  q025|  q975|
    |:-------|-----:|-----:|-----:|
    |Sleep   | 0.473| 0.299| 0.659|
    |Wake    | 0.477| 0.321| 0.631|

    ### h1_max_brms


    Table: Predicted means: h1_max_brms

    |group_f |time_f |pair_f |  mean|  q025|  q975|
    |:-------|:------|:------|-----:|-----:|-----:|
    |Sleep   |T1     |ab     | 0.917| 0.884| 0.943|
    |Sleep   |T1     |bc     | 0.907| 0.870| 0.936|
    |Sleep   |T2     |ab     | 0.835| 0.782| 0.878|
    |Sleep   |T2     |bc     | 0.788| 0.732| 0.838|
    |Wake    |T1     |ab     | 0.930| 0.898| 0.954|
    |Wake    |T1     |bc     | 0.913| 0.879| 0.941|
    |Wake    |T2     |ab     | 0.831| 0.774| 0.881|
    |Wake    |T2     |bc     | 0.793| 0.735| 0.848|

    ### h1_sss_brms


    Table: Predicted means: h1_sss_brms

    |group_f |time_f |pair_f |  mean|  q025|  q975|
    |:-------|:------|:------|-----:|-----:|-----:|
    |Sleep   |T1     |ab     | 0.918| 0.883| 0.945|
    |Sleep   |T1     |bc     | 0.909| 0.874| 0.938|
    |Sleep   |T2     |ab     | 0.818| 0.758| 0.868|
    |Sleep   |T2     |bc     | 0.768| 0.703| 0.828|
    |Wake    |T1     |ab     | 0.931| 0.900| 0.955|
    |Wake    |T1     |bc     | 0.916| 0.881| 0.945|
    |Wake    |T2     |ab     | 0.826| 0.767| 0.876|
    |Wake    |T2     |bc     | 0.787| 0.723| 0.845|

    ### h2_ac_brms


    Table: Predicted means: h2_ac_brms

    |group_f |  mean|  q025|  q975|
    |:-------|-----:|-----:|-----:|
    |Sleep   | 0.512| 0.415| 0.600|
    |Wake    | 0.538| 0.437| 0.631|

    ### h2_sss_brms


    Table: Predicted means: h2_sss_brms

    |group_f |  mean|  q025|  q975|
    |:-------|-----:|-----:|-----:|
    |Sleep   | 0.520| 0.411| 0.626|
    |Wake    | 0.541| 0.437| 0.642|

    ### h3_confidence_cumulative


    Table: Predicted means: h3_confidence_cumulative

    |group_f |pair_f |  mean|  q025|  q975|
    |:-------|:------|-----:|-----:|-----:|
    |Sleep   |ab     | 0.333| 0.041| 0.816|
    |Sleep   |bc     | 0.333| 0.064| 0.734|
    |Wake    |ab     | 0.333| 0.037| 0.834|
    |Wake    |bc     | 0.333| 0.061| 0.747|

## Notes

- This report summarises brms fits saved under `outputs/models/` and
  provides quick diagnostics and selected predictions.
- Full model regeneration is documented in `README.md`; this report
  inspects the packaged saved fits.
