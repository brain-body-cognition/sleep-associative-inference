# High performers (Bayesian follow-up)
Shane Lindsay

- [Subgroup](#subgroup)
- [Model](#model)
- [Summaries](#summaries)
- [Session info](#session-info)

Exploratory follow-up reported in the manuscript Results. High
performers are participants in the primary sample whose delayed (T2)
direct accuracy, averaged across A–B and B–C trials, is at least .75.
Their T2 A–C accuracy is modelled with the same Bernoulli model, priors
and sampler settings as the primary H2 model (`h2_ac_brms`).

``` r
library(dplyr)
library(here)
library(brms)
library(posterior)
library(yaml)
source(here("R", "utils_summaries.R"))

options(mc.cores = 4, contrasts = c("contr.sum", "contr.poly"))
smoke <- tolower(Sys.getenv("BRMS_SMOKE", "FALSE")) %in% c("1", "true", "yes")
chains <- if (smoke) 2L else 4L
iter <- if (smoke) 400L else 2000L
warmup <- iter / 2
```

## Subgroup

``` r
df <- readRDS(here("data/processed/df_primary.rds"))
hi_cutoff <- 0.75

direct_t2 <- df %>%
  filter(time_point == "T2", type %in% c("ab", "bc")) %>%
  group_by(id) %>%
  summarise(acc = mean(correct), .groups = "drop")
hi_ids <- direct_t2$id[direct_t2$acc >= hi_cutoff]

d_hi <- df %>%
  filter(time_point == "T2", type == "ac", id %in% hi_ids) %>%
  mutate(
    group_f = factor(group, levels = c("AM_PM", "PM_AM"), labels = c("Wake", "Sleep")),
    id = factor(id),
    item = factor(item)
  )
contrasts(d_hi$group_f) <- contr.treatment(2, base = 1)

n_by_group <- d_hi %>% distinct(id, group_f) %>% count(group_f)
n_by_group
```

    # A tibble: 2 × 2
      group_f     n
      <fct>   <int>
    1 Wake       44
    2 Sleep      53

``` r
c(participants = length(hi_ids), trials = nrow(d_hi))
```

    participants       trials 
              97         1927 

## Model

``` r
priors <- c(
  set_prior("normal(0, 1.5)", class = "Intercept"),
  set_prior("normal(0, 0.5)", class = "b"),
  set_prior("student_t(3, 0, 2.5)", class = "sd")
)

fit <- brm(
  correct ~ group_f + (1 | id) + (1 | item),
  data = d_hi,
  family = bernoulli(),
  prior = priors,
  backend = "cmdstanr",
  threads = threading(1),
  chains = chains, iter = iter, warmup = warmup,
  control = list(adapt_delta = 0.95, max_treedepth = 12),
  seed = 2025,
  file = if (smoke) NULL else here("outputs/models/high_perf_bayes_ac_hi"),
  file_refit = "never",
  refresh = 0
)
summary(fit)
```

     Family: bernoulli 
      Links: mu = logit 
    Formula: correct ~ group_f + (1 | id) + (1 | item) 
       Data: d_hi (Number of observations: 1927) 
      Draws: 4 chains, each with iter = 2000; warmup = 1000; thin = 1;
             total post-warmup draws = 4000

    Multilevel Hyperparameters:
    ~id (Number of levels: 97) 
                  Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    sd(Intercept)     0.67      0.08     0.52     0.86 1.00     1922     2680

    ~item (Number of levels: 20) 
                  Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    sd(Intercept)     1.00      0.19     0.69     1.43 1.00     1223     2096

    Regression Coefficients:
              Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    Intercept     0.40      0.26    -0.11     0.91 1.00      826     1412
    group_f2     -0.15      0.16    -0.48     0.17 1.00     2680     2822

    Draws were sampled using sample(hmc). For each parameter, Bulk_ESS
    and Tail_ESS are effective sample size measures, and Rhat is the potential
    scale reduction factor on split chains (at convergence, Rhat = 1).

## Summaries

The overall estimate is the equal-weight average of the two schedule
predictions, computed within each posterior draw.

``` r
nd <- data.frame(group_f = factor(c("Wake", "Sleep"), levels = levels(d_hi$group_f)))
ep <- posterior_epred(fit, newdata = nd, re_formula = NA)
overall <- rowMeans(ep)

prob_summary <- function(x) {
  q <- unname(quantile(x, c(0.025, 0.975)))
  list(median = median(x), low = q[1], high = q[2], prob_cri_str = prob_ci_str(median(x), q[1], q[2]))
}

draws <- summarise_draws(fit, default_convergence_measures())
np <- nuts_params(fit)
diagnostics <- list(
  rhat_max = max(draws$rhat, na.rm = TRUE),
  ess_bulk_min = min(draws$ess_bulk, na.rm = TRUE),
  ess_tail_min = min(draws$ess_tail, na.rm = TRUE),
  n_divergent = sum(np$Parameter == "divergent__" & np$Value == 1)
)

grp_par <- grep("^b_group_f", variables(fit), value = TRUE)
stopifnot(length(grp_par) == 1)
b_grp <- as_draws_df(fit)[[grp_par]]
high_perf <- list(
  hi_cutoff = hi_cutoff,
  n_high = length(hi_ids),
  n_high_wake = n_by_group$n[n_by_group$group_f == "Wake"],
  n_high_sleep = n_by_group$n[n_by_group$group_f == "Sleep"],
  n_trials = nrow(d_hi),
  ac_high_prob = list(Wake = prob_summary(ep[, 1]), Sleep = prob_summary(ep[, 2])),
  ac_high_overall = c(prob_summary(overall), list(prob_above_50 = mean(overall > 0.5))),
  group_or = list(
    or = exp(median(b_grp)),
    or_cri_str = or_cri_str(exp(median(b_grp)), exp(quantile(b_grp, 0.025)), exp(quantile(b_grp, 0.975)))
  ),
  diagnostics = diagnostics,
  sampling = list(chains = chains, iter = iter, warmup = warmup, smoke = smoke)
)
str(high_perf)
```

    List of 10
     $ hi_cutoff      : num 0.75
     $ n_high         : int 97
     $ n_high_wake    : int 44
     $ n_high_sleep   : int 53
     $ n_trials       : int 1927
     $ ac_high_prob   :List of 2
      ..$ Wake :List of 4
      .. ..$ median      : num 0.598
      .. ..$ low         : num 0.472
      .. ..$ high        : num 0.712
      .. ..$ prob_cri_str: chr ".60 [.47, .71]"
      ..$ Sleep:List of 4
      .. ..$ median      : num 0.56
      .. ..$ low         : num 0.435
      .. ..$ high        : num 0.677
      .. ..$ prob_cri_str: chr ".56 [.44, .68]"
     $ ac_high_overall:List of 5
      ..$ median       : num 0.579
      ..$ low          : num 0.461
      ..$ high         : num 0.689
      ..$ prob_cri_str : chr ".58 [.46, .69]"
      ..$ prob_above_50: num 0.918
     $ group_or       :List of 2
      ..$ or        : num 0.858
      ..$ or_cri_str: chr "*OR* = 0.86, 95% CrI [0.62, 1.18]"
     $ diagnostics    :List of 4
      ..$ rhat_max    : num 1.01
      ..$ ess_bulk_min: num 739
      ..$ ess_tail_min: num 1265
      ..$ n_divergent : int 0
     $ sampling       :List of 4
      ..$ chains: int 4
      ..$ iter  : int 2000
      ..$ warmup: num 1000
      ..$ smoke : logi FALSE

``` r
if (!smoke) {
  dir.create(here("outputs/summaries"), recursive = TRUE, showWarnings = FALSE)
  write_yaml(high_perf, here("outputs/summaries/high_perf_bayes.yml"))
  write_summary("high_perf", high_perf, replace = TRUE)
}
```

## Session info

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
    [1] yaml_2.3.12     posterior_1.6.1 brms_2.23.0     Rcpp_1.1.1     
    [5] here_1.0.2      dplyr_1.1.4    

    loaded via a namespace (and not attached):
     [1] bridgesampling_1.2-1  tensorA_0.36.2.1      utf8_1.2.6           
     [4] generics_0.1.4        stringi_1.8.9         lattice_0.22-7       
     [7] digest_0.6.39         magrittr_2.0.4        estimability_1.5.1   
    [10] evaluate_1.0.5        grid_4.5.3            RColorBrewer_1.1-3   
    [13] mvtnorm_1.3-3         fastmap_1.2.0         plyr_1.8.9           
    [16] rprojroot_2.1.1       jsonlite_2.0.0        Matrix_1.7-4         
    [19] pkgbuild_1.4.8        backports_1.5.0       gridExtra_2.3        
    [22] Brobdingnag_1.2-9     QuickJSR_1.8.1        scales_1.4.0         
    [25] codetools_0.2-20      abind_1.4-8           cli_3.6.5            
    [28] rlang_1.1.7           otel_0.2.0            StanHeaders_2.32.10  
    [31] inline_0.3.21         rstan_2.32.7          tools_4.5.3          
    [34] parallel_4.5.3        reshape2_1.4.5        rstantools_2.6.0     
    [37] checkmate_2.3.3       coda_0.19-4.1         ggplot2_4.0.1        
    [40] vctrs_0.6.5           R6_2.6.1              stats4_4.5.3         
    [43] emmeans_2.0.1         matrixStats_1.5.0     lifecycle_1.0.5      
    [46] stringr_1.6.0         pkgconfig_2.0.3       RcppParallel_5.1.11-1
    [49] pillar_1.11.1         gtable_0.3.6          loo_2.9.0            
    [52] glue_1.8.0            xfun_0.56             tibble_3.3.1         
    [55] tidyselect_1.2.1      knitr_1.51            xtable_1.8-4         
    [58] farver_2.1.2          bayesplot_1.15.0      htmltools_0.5.9      
    [61] nlme_3.1-168          rmarkdown_2.30        compiler_4.5.3       
    [64] S7_0.2.1              distributional_0.6.0 
