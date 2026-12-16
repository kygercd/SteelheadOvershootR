###############################################################################
# Step 10. Follow-up models for the revised manuscript
#   A. Six manuscript models (spill + harvest exposure + year intercepts),
#      saving sigma_year and the year intercepts, which step 4 does not save.
#   B. Wild-only models with a population term (Entiat vs. Wenatchee).
#   C. Joint fall + spring models, compared by PSIS-LOO with fall-only,
#      spring-only and no-spill models.
#   D. September-November spill volume with spill year 2005 removed.
#   E. August-November spill days for 2010-2024 and for wild fish (see below).
#
# Spill days are recounted here from the hourly data. The original data
# preparation counted hours with missing spill as one extra "day", so
# FallSpillDays and SpringSpillDays in the fish file are one too high in most years.
#
# Priors and MCMC settings are the same as in step 4. All models share one
# formula and one compile; unused terms are columns of zeros (see step 4).
# Usage: Rscript revised_analysis/R/10_manuscript_followup_models.R
###############################################################################
suppressMessages({library(brms); library(tidyverse); library(posterior); library(loo)})
set.seed(42)
setwd(Sys.getenv("OVERSHOOT_ROOT", "."))
out_dir <- "revised_analysis/results"
ck_dir <- file.path(out_dir, "checkpoints_followup"); dir.create(ck_dir, showWarnings = FALSE)

# ---------------------------------------------------------------- data ------
spill <- read_csv("revised_analysis/data/merged_spill_corrected.csv.gz", show_col_types = FALSE,
                  col_types = cols(.default = col_guess(), DateTime = col_character()),
                  col_select = c(DateTime, `SPILL (KCFS)`)) %>%
  transmute(date = as.Date(substr(DateTime, 1, 10)), spill = `SPILL (KCFS)`) %>%
  mutate(yr = as.integer(format(date, "%Y")), mo = as.integer(format(date, "%m")))
days <- function(d) n_distinct(d$date[which(d$spill > 0)])
fall_days <- spill %>% filter(mo %in% 8:11) %>% group_by(SpillYear = yr + 1) %>%
  group_modify(~ tibble(FallDays = days(.x))) %>% ungroup()
spring_days <- spill %>% filter(mo %in% 1:3) %>% group_by(SpillYear = yr) %>%
  group_modify(~ tibble(SpringDays = days(.x))) %>% ungroup()
rm(spill); invisible(gc())

windows <- read_csv(file.path(out_dir, "spill_window_metrics_by_year_corrected.csv"),
                    show_col_types = FALSE) %>% select(SpillYear, SepNovTotalSpill)
fish <- read_csv("revised_analysis/data/analysis_fish_corrected.csv", show_col_types = FALSE) %>%
  left_join(fall_days, by = "SpillYear") %>% left_join(spring_days, by = "SpillYear") %>%
  left_join(windows, by = "SpillYear") %>%
  mutate(SpillYearFactor = factor(SpillYear), Entiat = as.integer(Basin == "Entiat"),
         FallHours = FallSpillHours, FallVolume = FallTotalSpill,
         SpringHours = SpringSpillHours, SpringVolume = SpringTotalSpill)
wild <- filter(fish, `Rear Type Code` != "H")
cat("Fish:", nrow(fish), " wild:", nrow(wild), " wild Entiat:", sum(wild$Entiat), "\n")
stopifnot(nrow(fish) == 1653, nrow(wild) == 185, sum(wild$Entiat) == 164,
          !anyNA(fish[c("FallDays", "SpringDays", "SepNovTotalSpill")]))

yr <- distinct(fish, SpillYear, FallHours, FallDays, FallVolume, SpringHours, SpringDays, SpringVolume,
               SepNovTotalSpill) %>% arrange(SpillYear)
write_csv(yr, file.path(out_dir, "spill_metrics_by_year_manuscript.csv"))
write_csv(as_tibble(round(cor(yr[c("FallHours", "FallDays", "FallVolume",
                                   "SpringHours", "SpringDays", "SpringVolume")]), 2), rownames = "Metric"),
          file.path(out_dir, "spill_metric_correlations.csv"))

# ---------------------------------------------------------------- models ----
pri <- c(prior(normal(0, 2), class = "Intercept"),
         prior(normal(0, 1), class = "b"),
         prior(normal(0, 1), class = "sd"))
terms_all <- c("fall_std", "spring_std", "HarvestExposure", "Entiat")
std <- function(x) (x - mean(x)) / sd(x)   # across fish rows, as in the manuscript

template <- NULL
fit_model <- function(data, fall = NULL, spring = NULL, other = NULL) {
  data$fall_std   <- if (is.null(fall))   0 else std(data[[fall]])
  data$spring_std <- if (is.null(spring)) 0 else std(data[[spring]])
  for (t in setdiff(c("HarvestExposure", "Entiat"), other)) data[[t]] <- 0
  a <- list(iter = 4500, warmup = 1500, chains = 4, cores = 2, seed = 42,
            control = list(adapt_delta = 0.95), silent = 2, refresh = 0)
  if (is.null(template)) {
    template <<- do.call(brm, c(list(
      ReturnedDownstream ~ fall_std + spring_std + HarvestExposure + Entiat + (1 | SpillYearFactor),
      data = data, family = bernoulli(), prior = pri), a))
    template
  } else do.call(update, c(list(template, newdata = data, recompile = FALSE), a))
}

run <- function(model, data, fall = NULL, spring = NULL, other = NULL, want_loo = FALSE) {
  p <- file.path(ck_dir, paste0(gsub("[^A-Za-z0-9]+", "_", model), ".rds"))
  if (file.exists(p)) { cat("Skipping", model, "(checkpoint)\n"); return(readRDS(p)) }
  cat(format(Sys.time(), "%H:%M:%S"), "Fitting", model, "\n")
  f <- fit_model(data, fall, spring, other)
  used <- c(if (!is.null(fall)) "fall_std", if (!is.null(spring)) "spring_std", other)
  d <- as_draws_df(f); np <- nuts_params(f)
  one <- function(par, term) tibble(
    Model = model, Term = term, N = nrow(data), Mean = mean(d[[par]]),
    Lower95 = quantile(d[[par]], .025), Upper95 = quantile(d[[par]], .975), P_gt0 = mean(d[[par]] > 0),
    Rhat = rhat(f)[[par]], Divergent = sum(np$Value[np$Parameter == "divergent__"]))
  label <- c(fall_std = fall, spring_std = spring, HarvestExposure = "HarvestExposure", Entiat = "Entiat")
  r <- list(
    coef = bind_rows(lapply(used, function(u) one(paste0("b_", u), label[[u]])),
                     one("sd_SpillYearFactor__Intercept", "sigma_year")),
    year = as_tibble(ranef(f)$SpillYearFactor[, , "Intercept"], rownames = "SpillYear") %>% mutate(Model = model),
    loo  = if (want_loo) loo(f, cores = 1))
  saveRDS(r, p); rm(f, d); invisible(gc()); r
}

res <- list()
add <- function(model, ...) res[[model]] <<- run(model, ...)
H <- "HarvestExposure"
for (m in c("Hours", "Days", "Volume")) {
  fa <- paste0("Fall", m); sp <- paste0("Spring", m)
  add(paste("A", fa), fish, fall = fa, other = H, want_loo = TRUE)
  add(paste("A", sp), fish, spring = sp, other = H, want_loo = TRUE)
  add(paste("C Joint", m), fish, fall = fa, spring = sp, other = H, want_loo = TRUE)
}
add("C No spill", fish, other = H, want_loo = TRUE)
add("B Wild population only", wild, other = "Entiat")
for (m in c("Hours", "Days", "Volume")) {
  add(paste0("B Wild Fall", m),   wild, fall = paste0("Fall", m), other = "Entiat")
  add(paste0("B Wild Spring", m), wild, spring = paste0("Spring", m), other = "Entiat")
}
add("D SepNov volume without 2005", filter(fish, SpillYear != 2005), fall = "SepNovTotalSpill", other = H)
add("E FallDays 2010-2024", filter(fish, SpillYear >= 2010), fall = "FallDays", other = H)
add("E Wild FallDays no population term", wild, fall = "FallDays")

# --------------------------------------------------------------- output -----
coefs <- bind_rows(lapply(res, `[[`, "coef")) %>% mutate(across(c(Mean:Rhat), ~ round(.x, 5)))
write_csv(coefs, file.path(out_dir, "manuscript_followup_results.csv"))
write_csv(bind_rows(lapply(res, `[[`, "year")), file.path(out_dir, "manuscript_year_intercepts.csv"))
loos <- compact(lapply(res, `[[`, "loo"))
k_max <- sapply(loos, function(l) max(l$diagnostics$pareto_k))
loo_tab <- as_tibble(as.data.frame(loo_compare(loos))) %>%
  select(Model = model, elpd_diff, se_diff, elpd_loo, se_elpd_loo, p_loo) %>%
  mutate(max_pareto_k = k_max[Model])
write_csv(mutate(loo_tab, across(-Model, ~ round(.x, 2))), file.path(out_dir, "manuscript_loo_comparison.csv"))
print(coefs, n = 100, width = 200); print(loo_tab, n = 20, width = 200)
cat("\nDONE\n")
