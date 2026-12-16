###############################################################################
# 11_leave_one_year_out.R
#
# Leave-one-year-out cross-validation of the ten models compared by PSIS-LOO in
# step 10 (no spill; fall, spring and joint models for hours, days and volume).
#
# PSIS-LOO leaves out one fish, but spill varies only by year, so the year
# intercept (informed by the other fish) can stand in for spill. Here each model
# is refit without one whole spill year and then predicts that year.
#
# Score for a year: log predictive density of all its fish jointly, integrating
# over an unknown year intercept ~ Normal(0, sigma_year). A fish-by-fish version
# (elpd_fish) is also saved to check that the choice of score does not matter.
#
# Fish are grouped by year and harvest exposure (binomial counts). This has the
# same likelihood as the fish-level Bernoulli model but samples much faster.
# Covariates are centered on the training-fish means and the intercept is written
# out, so the priors match step 10. The full-data fits are checked against step 10.
#
# Run after step 10.
# Usage: Rscript revised_analysis/R/11_leave_one_year_out.R
###############################################################################
suppressMessages({library(brms); library(tidyverse); library(posterior)})
setwd(Sys.getenv("OVERSHOOT_ROOT", "."))
out_dir <- "revised_analysis/results"
ck_dir <- file.path(out_dir, "checkpoints_loyo"); dir.create(ck_dir, showWarnings = FALSE)

# ---------------------------------------------------------------- data ------
metrics <- c("FallHours", "FallDays", "FallVolume", "SpringHours", "SpringDays", "SpringVolume")
fish <- read_csv("revised_analysis/data/analysis_fish_corrected.csv", show_col_types = FALSE) %>%
  select(SpillYear, HarvestExposure, ReturnedDownstream) %>%
  left_join(read_csv(file.path(out_dir, "spill_metrics_by_year_manuscript.csv"), show_col_types = FALSE),
            by = "SpillYear") %>%
  mutate(across(all_of(metrics), ~ (.x - mean(.x)) / sd(.x)))   # across all fish, as in step 10
stopifnot(nrow(fish) == 1653, !anyNA(fish))
cells <- fish %>% group_by(SpillYear, HarvestExposure, across(all_of(metrics))) %>%
  summarise(n = n(), y = sum(ReturnedDownstream), .groups = "drop")
years <- sort(unique(cells$SpillYear))
print(cells %>% select(SpillYear, HarvestExposure, n, y), n = 60)

# ---------------------------------------------------------------- models ----
models <- list("No spill" = character())
for (m in c("Hours", "Days", "Volume")) {
  models[[paste0("Fall", m)]] <- paste0("Fall", m)
  models[[paste0("Spring", m)]] <- paste0("Spring", m)
  models[[paste("Joint", m)]] <- paste0(c("Fall", "Spring"), m)
}
pri <- c(prior(normal(0, 2), class = "b", coef = "Intercept"),
         prior(normal(0, 1), class = "b"),
         prior(normal(0, 1), class = "sd"))
xs <- c("fall", "spring", "harvest")
design <- function(spill) {
  covariate <- function(s) { v <- grep(s, spill, value = TRUE); if (length(v)) cells[[v]] else 0 }
  cells %>% transmute(SpillYear, n, y, fall = covariate("Fall"), spring = covariate("Spring"), harvest = HarvestExposure)
}
template <- NULL
fit_model <- function(d) {
  a <- list(iter = 4500, warmup = 1500, chains = 4, cores = 2, seed = 42,
            control = list(adapt_delta = 0.95), silent = 2, refresh = 0)
  if (is.null(template)) template <<- do.call(brm, c(list(
    y | trials(n) ~ 0 + Intercept + fall + spring + harvest + (1 | SpillYear),
    data = d, family = binomial(), prior = pri), a))
  f <- do.call(update, c(list(template, newdata = d, recompile = FALSE), a))
  f
}

# Standard normal grid for the unknown year intercept
z <- seq(-6, 6, length.out = 121); w <- dnorm(z); w <- w / sum(w)

run <- function(model, year) {            # year = NA: full-data fit
  p <- file.path(ck_dir, paste0(gsub("[^A-Za-z]+", "_", model), "_", ifelse(is.na(year), "full", year), ".rds"))
  if (file.exists(p)) return(readRDS(p))
  all <- design(models[[model]])
  train <- if (is.na(year)) all else filter(all, SpillYear != year)
  ctr <- sapply(xs, function(v) weighted.mean(train[[v]], train$n))
  for (v in xs) { all[[v]] <- all[[v]] - ctr[[v]]; train[[v]] <- train[[v]] - ctr[[v]] }
  f <- fit_model(train)
  d <- as_draws_array(f); np <- nuts_params(f)
  par <- c(paste0("b_", c("Intercept", xs)), "sd_SpillYear__Intercept")
  s <- summarise_draws(subset_draws(d, variable = par), mean, ~ quantile(.x, c(.025, .975)), rhat)
  r <- tibble(model, year, fall = s$mean[2], spring = s$mean[3], harvest = s$mean[4], sigma = s$mean[5],
              max_rhat = max(s$rhat[c(TRUE, length(grep("Fall", models[[model]])) > 0,
                                      length(grep("Spring", models[[model]])) > 0, TRUE, TRUE)]),
              divergent = sum(np$Value[np$Parameter == "divergent__"]))
  if (!is.na(year)) {
    B <- as_draws_matrix(d)[, par]; B <- matrix(B, ncol = 5)
    test <- filter(all, SpillYear == year)
    joint <- matrix(0, nrow(B), length(z)); fishwise <- mcse_f <- 0
    for (i in seq_len(nrow(test))) {
      eta <- B[, 1] + drop(B[, 2:4] %*% unlist(test[i, xs])) + outer(B[, 5], z)
      joint <- joint + test$y[i] * plogis(eta, log.p = TRUE) + (test$n[i] - test$y[i]) * plogis(-eta, log.p = TRUE)
      p1 <- mean(plogis(eta) %*% w)
      fishwise <- fishwise + test$y[i] * log(p1) + (test$n[i] - test$y[i]) * log1p(-p1)
    }
    top <- max(joint); lik <- drop(exp(joint - top) %*% w)
    r <- mutate(r, n_fish = sum(test$n), elpd_year = top + log(mean(lik)),
                mcse = mcse_mean(matrix(lik, ncol = nchains(d))) / mean(lik), elpd_fish = fishwise)
  }
  saveRDS(r, p); rm(f, d); invisible(gc()); r
}

# ------------------------------------------- check against step 10 ----------
full <- bind_rows(lapply(names(models), run, year = NA))
step10 <- read_csv(file.path(out_dir, "manuscript_followup_results.csv"), show_col_types = FALSE) %>%
  filter(grepl("^A |^C ", Model)) %>%
  mutate(model = sub("^[AC] ", "", Model),
         par = case_when(Term == "HarvestExposure" ~ "harvest", Term == "sigma_year" ~ "sigma",
                         grepl("^Fall", Term) ~ "fall", TRUE ~ "spring")) %>%
  select(model, par, step10 = Mean)
chk <- full %>% select(model, fall, spring, harvest, sigma) %>%
  pivot_longer(-model, names_to = "par", values_to = "grouped") %>% inner_join(step10, by = c("model", "par"))
print(chk, n = 50)
cat("Largest difference from step 10:", max(abs(chk$grouped - chk$step10)), "\n")
stopifnot(nrow(chk) == 32, max(abs(chk$grouped - chk$step10)) < 0.03)
if ("check" %in% commandArgs(TRUE)) quit(save = "no")

# --------------------------------------------------- leave one year out ------
res <- bind_rows(lapply(names(models), function(m) {
  cat(format(Sys.time(), "%H:%M:%S"), m, "\n"); bind_rows(lapply(years, function(y) run(m, y)))
}))
write_csv(mutate(res, across(where(is.double) & !year, ~ round(.x, 5))),
          file.path(out_dir, "leave_one_year_out_by_year.csv"))
se <- function(x) sqrt(length(x)) * sd(x)
base <- res %>% filter(model == "No spill") %>% select(year, b = elpd_year, bf = elpd_fish)
tab <- res %>% left_join(base, by = "year") %>% group_by(model) %>%
  summarise(elpd = sum(elpd_year), diff_vs_no_spill = sum(elpd_year - b), se_diff = se(elpd_year - b),
            years_better = sum(elpd_year > b), mcse_elpd = sqrt(sum(mcse^2)),
            diff_fish = sum(elpd_fish - bf), se_diff_fish = se(elpd_fish - bf),
            max_rhat = max(max_rhat), divergent = sum(divergent)) %>% arrange(desc(elpd))
write_csv(mutate(tab, across(where(is.double), ~ round(.x, 3))), file.path(out_dir, "leave_one_year_out_comparison.csv"))
print(tab, n = 20, width = 200)
cat("\nDONE\n")
