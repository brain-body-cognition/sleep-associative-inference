# Premise-conditional, sleepiness and retention-interval summaries reported in the manuscript.
# Run from the repository root with dev/run-in-env.sh Rscript scripts/run_review_response.R.
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(brms)
  library(posterior)
  library(yaml)
})
options(mc.cores = 4)
set.seed(20261023)
out <- here("outputs", "review_response")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_table <- function(x, name) write_csv(x, file.path(out, paste0(name, ".csv")))
interval <- function(x) {
  tibble(estimate = median(x), lower = unname(quantile(x, .025)),
         upper = unname(quantile(x, .975)))
}
probability_text <- function(x) sub("^0", "", sprintf("%.2f", x))
probability_interval <- function(x) {
  paste0(probability_text(x$estimate), ", 95% CrI [", probability_text(x$lower),
         ", ", probability_text(x$upper), "]")
}
number_interval <- function(x, label = "95% CrI", scale = 1, digits = 2) {
  f <- function(z) sprintf(paste0("%.", digits, "f"), z * scale)
  paste0(f(x$estimate), ", ", label, " [", f(x$lower), ", ", f(x$upper), "]")
}
fit_diagnostics <- function(fit, label) {
  draws <- as_draws_array(fit)
  pars <- summarise_draws(draws)
  pars <- filter(pars, variable != "lp__", is.finite(rhat))
  nuts <- nuts_params(fit)
  tibble(model = label, observations = nrow(fit$data), draws = ndraws(draws),
         rhat_max = max(pars$rhat), ess_bulk_min = min(pars$ess_bulk),
         ess_tail_min = min(pars$ess_tail),
         divergences = sum(nuts$Value[nuts$Parameter == "divergent__"]),
         max_treedepth_hits = sum(nuts$Value[nuts$Parameter == "treedepth__"] >= 12))
}

# Link each recorded A–C decision to its own two premises at each occasion.
d <- readRDS(here("data", "processed", "df_primary.rds"))
stopifnot(!anyDuplicated(d[c("id", "group", "item", "time_point", "type")]))
ac <- d |> filter(time_point == "T2", type == "ac") |>
  select(id, group, item, correct)
premises <- d |> filter(type %in% c("ab", "bc")) |>
  select(id, group, item, time_point, type, correct) |>
  pivot_wider(names_from = c(time_point, type), values_from = correct)
linked <- left_join(ac, premises, by = c("id", "group", "item")) |>
  mutate(T1 = T1_ab + T1_bc, T2 = T2_ab + T2_bc,
         group_f = factor(group, levels = c("AM_PM", "PM_AM"), labels = c("Wake", "Sleep")))
stopifnot(nrow(linked) == nrow(ac), !anyNA(linked))
long <- linked |> pivot_longer(c(T1, T2), names_to = "premise_test", values_to = "premise_count")
participant_means <- long |> group_by(premise_test, group, premise_count, id) |>
  summarise(accuracy = mean(correct), .groups = "drop") |>
  group_by(premise_test, group, premise_count) |>
  summarise(participant_mean = mean(accuracy), .groups = "drop")
counts <- long |> group_by(premise_test, group, premise_count) |>
  summarise(participants = n_distinct(id), trials = n(), trial_accuracy = mean(correct),
            correct = sum(correct), .groups = "drop") |>
  left_join(participant_means, by = c("premise_test", "group", "premise_count"))
stopifnot(all(counts$trial_accuracy >= 0 & counts$trial_accuracy <= 1))
write_table(counts, "premise_descriptives")

# Reuse the submitted T2 premise-count fit and verify its observations against the data.
t2_fit <- readRDS(here("outputs", "models", "h5_inference_brms.rds"))
key <- function(x) paste(as.character(x$id), as.character(x$item), sep = "/")
match_rows <- match(key(linked), key(t2_fit$data))
stopifnot(!anyNA(match_rows), nrow(linked) == nrow(t2_fit$data),
          all(linked$correct == t2_fit$data$ac_correct[match_rows]),
          all(linked$T2 + 1L == t2_fit$data$direct_correct_count_mo[match_rows]),
          all(as.character(linked$group_f) == as.character(t2_fit$data$group_f[match_rows])))
nd2 <- expand.grid(group_f = c("Wake", "Sleep"), direct_correct_count_mo = 1:3)
p2 <- posterior_epred(t2_fit, newdata = nd2, re_formula = NA)
t2_predictions <- bind_rows(lapply(seq_len(ncol(p2)), function(i) {
  bind_cols(tibble(premise_test = "T2", group = c("AM_PM", "PM_AM")[(i - 1) %% 2 + 1],
                   premise_count = nd2$direct_correct_count_mo[i] - 1L),
            interval(p2[, i]), tibble(pr_above_chance = mean(p2[, i] > .5)))
}))

# The complementary T1 analysis uses only triads with both premises correct at T1.
# It is an exploratory selection on responses, not a pretreatment sleep adjustment.
t1_data <- linked |> filter(T1 == 2) |> select(correct, group_f, id, item)
contrasts(t1_data$group_f) <- contr.treatment(2)
message("Fitting T1 both-premises-correct model")
t1_fit <- brm(
  correct ~ group_f + (1 | id) + (1 | item), data = t1_data,
  family = bernoulli(), backend = "cmdstanr",
  prior = c(set_prior("normal(0, 1.5)", class = "Intercept"),
            set_prior("normal(0, 0.5)", class = "b"),
            set_prior("student_t(3, 0, 2.5)", class = "sd")),
  chains = 4, cores = 4, iter = 2000, warmup = 1000, seed = 20261023,
  control = list(adapt_delta = .95, max_treedepth = 12), refresh = 100,
  file = here("outputs", "models", "review_response_t1_both"), file_refit = "never"
)
nd1 <- data.frame(group_f = factor(c("Wake", "Sleep"), levels = c("Wake", "Sleep")))
p1 <- posterior_epred(t1_fit, newdata = nd1, re_formula = NA)
t1_predictions <- bind_rows(lapply(1:2, function(i) {
  bind_cols(tibble(premise_test = "T1", group = c("AM_PM", "PM_AM")[i], premise_count = 2L),
            interval(p1[, i]), tibble(pr_above_chance = mean(p1[, i] > .5)))
}))
predictions <- bind_rows(t1_predictions, t2_predictions)
write_table(predictions, "premise_predictions")
contrasts_p <- bind_rows(
  bind_cols(tibble(premise_test = "T1", contrast = "PM_AM minus AM_PM"), interval(p1[, 2] - p1[, 1])),
  bind_cols(tibble(premise_test = "T2", contrast = "PM_AM minus AM_PM"), interval(p2[, 6] - p2[, 5]))
)
write_table(contrasts_p, "premise_contrasts")

# Participant-level inputs: session sleepiness and the retention interval (hours) between
# the first retained choice trials of the two sessions.
participants <- readRDS(here("data", "processed", "participants.rds"))
stopifnot(nrow(participants) == n_distinct(d$id), !anyNA(participants$sss_wxua), !anyNA(participants$gap_hours))

# Sleepiness summaries use exactly the primary analysis sample.
sss_long <- participants |> select(id, group, T1 = sss_v1jd, T2 = sss_wxua) |>
  pivot_longer(c(T1, T2), names_to = "session", values_to = "sss")
sss_means <- sss_long |> group_by(session, group) |>
  summarise(n = sum(!is.na(sss)), missing = sum(is.na(sss)), mean = mean(sss, na.rm = TRUE),
            sd = sd(sss, na.rm = TRUE), .groups = "drop")
write_table(sss_means, "sleepiness_descriptives")

# Retention interval summaries.
gap_summary <- participants |> group_by(group) |>
  summarise(n = n(), mean = mean(gap_hours), sd = sd(gap_hours), median = median(gap_hours),
            q1 = quantile(gap_hours, .25), q3 = quantile(gap_hours, .75),
            minimum = min(gap_hours), maximum = max(gap_hours), .groups = "drop")
write_table(gap_summary, "retention_intervals")

# Full diagnostics for the two premise-conditional fits.
diagnostics <- bind_rows(fit_diagnostics(t1_fit, "T1 both premises correct"),
  fit_diagnostics(t2_fit, "T2 premise-count model"))
write_table(diagnostics, "bayesian_diagnostics")
stopifnot(all(diagnostics$divergences == 0), all(diagnostics$rhat_max < 1.02))

# Ready-to-use manuscript strings. These files contain summaries, not interpretation.
pred <- function(s, g) filter(predictions, premise_test == s, group == g, premise_count == 2)
mean_row <- function(s, g) filter(sss_means, session == s, group == g)
fmt2 <- function(x) sprintf("%.2f", x)
gap_am <- filter(gap_summary, group == "AM_PM")
gap_pm <- filter(gap_summary, group == "PM_AM")
summary <- list(review_response = list(
  t1 = list(am_pm = probability_interval(pred("T1", "AM_PM")), pm_am = probability_interval(pred("T1", "PM_AM")),
            difference_pp = number_interval(filter(contrasts_p, premise_test == "T1"), scale = 100, digits = 1)),
  t2 = list(am_pm = probability_interval(pred("T2", "AM_PM")), pm_am = probability_interval(pred("T2", "PM_AM")),
            difference_pp = number_interval(filter(contrasts_p, premise_test == "T2"), scale = 100, digits = 1)),
  sss = list(t2_difference = fmt2(mean_row("T2", "PM_AM")$mean - mean_row("T2", "AM_PM")$mean),
    t1_am_mean = fmt2(mean_row("T1", "AM_PM")$mean), t1_am_sd = fmt2(mean_row("T1", "AM_PM")$sd),
    t1_pm_mean = fmt2(mean_row("T1", "PM_AM")$mean), t1_pm_sd = fmt2(mean_row("T1", "PM_AM")$sd),
    t2_am_mean = fmt2(mean_row("T2", "AM_PM")$mean), t2_am_sd = fmt2(mean_row("T2", "AM_PM")$sd),
    t2_pm_mean = fmt2(mean_row("T2", "PM_AM")$mean), t2_pm_sd = fmt2(mean_row("T2", "PM_AM")$sd)),
  timing = list(am_mean = fmt2(gap_am$mean), am_sd = fmt2(gap_am$sd),
    am_range = paste(fmt2(c(gap_am$minimum, gap_am$maximum)), collapse = "–"),
    pm_mean = fmt2(gap_pm$mean), pm_sd = fmt2(gap_pm$sd),
    pm_range = paste(fmt2(c(gap_pm$minimum, gap_pm$maximum)), collapse = "–"))
))
publication_table <- predictions |> filter(premise_count == 2) |>
  left_join(counts, by = c("premise_test", "group", "premise_count")) |>
  transmute(`Premise test` = premise_test, Schedule = recode(group, AM_PM = "AM–PM", PM_AM = "PM–AM"),
            `A–C trials` = trials, `Observed accuracy (%)` = round(100 * trial_accuracy, 1),
            `Estimated accuracy [95% CrI]` = paste0(probability_text(estimate), " [", probability_text(lower),
                                                    ", ", probability_text(upper), "]"))
write_table(publication_table, "conditional_table")
write_yaml(summary, file.path(out, "manuscript.yml"))
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
message("Review follow-up complete. Tables and manuscript summaries written to outputs/review_response.")

