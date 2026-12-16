###############################################################################
# Revised analysis: alternative fall spill windows (proposed in agency review) + hatchery trend check
#
# Part A. Refit the manuscript model (spill_std + HarvestExposure + (1|year))
#         with three alternative fall spill windows proposed by WDFW:
#           AfterSummer : day after summer spill block ends -> Nov 30
#           AfterMaxT   : day after annual max water temp  -> Nov 30
#           SepNov      : Sep 1 -> Nov 30
#         Each with 3 metrics (Hours, Days, TotalSpill kcfs-hr), all fish and
#         wild fish only (wild-only drops HarvestExposure; it is 0 for all wild).
# Part B. Hatchery trend check: is the harvest effect confounded with a
#         secular improvement in hatchery fallback over time?
#
# Priors and MCMC settings identical to run_full_hierarchical_analysis_with_harvest.R
###############################################################################
suppressMessages({library(brms); library(tidyverse); library(lubridate); library(posterior)})
set.seed(42)
setwd(Sys.getenv("OVERSHOOT_ROOT", "."))  # run from the repository root
# Usage: Rscript revised_analysis/R/04_spill_windows_and_trend.R [analysis_csv] [label] [first_spill_year]
#   Default: corrected data set, label "corrected", all spill years.
#   Years with full downstream array coverage (step 8):
#     ... revised_analysis/data/analysis_fish_corrected.csv corrected_from2010 2010
#   Original data set: ... analysis_fish_with_harvest_R.csv original
#   (the committed "original" results were run before the January-March spring
#   models were added to the script, so they hold the fall windows and B1-B4 only).
# Compile memory: run with R_MAKEVARS_USER=revised_analysis/R/Makevars.lowmem on
# machines with ~8 GB RAM; it drops debug symbols and does not change results.
args <- commandArgs(trailingOnly = TRUE)
in_csv <- if (length(args) >= 1) args[1] else "revised_analysis/data/analysis_fish_corrected.csv"
label  <- paste0("_", if (length(args) >= 2) args[2] else "corrected")
first_year <- if (length(args) >= 3) as.integer(args[3]) else -Inf
out_dir <- "revised_analysis/results"; dir.create(out_dir, showWarnings = FALSE)

# ---------------------------------------------------------------- data ------
fish <- read_csv(in_csv, show_col_types = FALSE) %>%
  filter(SpillYear >= first_year) %>%
  mutate(SpillYearFactor = factor(SpillYear),
         Hatchery    = as.integer(`Rear Type Code` == "H"),
         HarvestOpen = as.integer(Harvest_Status == "Open"))

# corrected spill file (step 0), except for the run on the original data set
hourly <- read_csv(if (grepl("corrected", in_csv)) "revised_analysis/data/merged_spill_corrected.csv.gz" else "merged_spill_2000_2024.csv", show_col_types = FALSE,
                   col_select = c(DateTime, `SPILL (KCFS)`, `TEMP AT SENSOR (C)`)) %>%
  rename(spill = `SPILL (KCFS)`, temp = `TEMP AT SENSOR (C)`) %>%
  mutate(DateTime = parse_date_time(DateTime, c("ymd HMS", "ymd")),
         date = as_date(DateTime), yr = year(date)) %>%
  filter(yr >= 2004, yr <= 2023, month(date) %in% 6:11)

daily <- hourly %>%
  group_by(yr, date) %>%
  summarise(hrs = sum(spill > 0, na.rm = TRUE),
            kcfsh = sum(spill[spill > 0], na.rm = TRUE),
            temp_wel = if (any(!is.na(temp))) mean(temp, na.rm = TRUE) else NA_real_,
            .groups = "drop")
rm(hourly); invisible(gc())   # RAM: hourly table no longer needed

# Temperature: Wells tailwater sensor (WELW); gaps filled with gap-filled Rocky Reach
# forebay series from the Entiat temperature analysis (WEL vs RRH R2 = 0.97).
rrh <- read_csv("Entiat Wild Temperature/rrh_temperature_daily.csv", show_col_types = FALSE) %>%
  select(date, temp_rrh = temp_c)
daily <- daily %>% left_join(rrh, by = "date") %>%
  mutate(temp = coalesce(temp_wel, temp_rrh))

# Window start dates per fall year
starts <- daily %>%
  group_by(yr) %>%
  summarise(
    # summer spill block = continuous >=12 h/day spill; ends the day before the
    # first day on/after Aug 1 with <12 h of spill
    summer_end = min(date[date >= make_date(first(yr), 8, 1) & hrs < 12]) - 1,
    tmax_date  = { ok <- month(date) %in% 7:10 & !is.na(temp)
                   date[ok][which.max(temp[ok])] },
    tmax       = max(temp[month(date) %in% 7:10], na.rm = TRUE),
    temp_days  = sum(!is.na(temp[month(date) %in% 7:10])),
    .groups = "drop")
print(starts, n = 25)

win_metrics <- function(start_col, label) {
  daily %>% left_join(starts, by = "yr") %>%
    filter(date > .data[[start_col]], month(date) <= 11) %>%
    group_by(yr) %>%
    summarise(!!paste0(label, "Hours") := sum(hrs),
              !!paste0(label, "Days")  := sum(hrs > 0),
              !!paste0(label, "TotalSpill") := sum(kcfsh), .groups = "drop")
}
starts$sep1 <- make_date(starts$yr, 8, 31)   # "after" Aug 31 -> Sep 1 onward
yr_metrics <- starts %>% select(yr) %>%
  left_join(win_metrics("summer_end", "AfterSummer"), by = "yr") %>%
  left_join(win_metrics("tmax_date",  "AfterMaxT"),   by = "yr") %>%
  left_join(win_metrics("sep1",       "SepNov"),      by = "yr") %>%
  mutate(across(-yr, ~ replace_na(.x, 0)))

# Check: reproduce manuscript Aug-Nov FallTotalSpill (fall of Y-1 -> SpillYear Y)
chk <- daily %>% filter(month(date) %in% 8:11) %>% group_by(yr) %>%
  summarise(aug_nov = sum(kcfsh)) %>% mutate(SpillYear = yr + 1) %>%
  inner_join(distinct(fish, SpillYear, FallTotalSpill), by = "SpillYear")
cat(sprintf("\nCHECK Aug-Nov reproduction: max abs diff = %.2f kcfs-hr\n",
            max(abs(chk$aug_nov - chk$FallTotalSpill))))

yr_metrics <- yr_metrics %>% mutate(SpillYear = yr + 1)
write_csv(left_join(yr_metrics, starts, by = "yr"), file.path(out_dir, paste0("spill_window_metrics_by_year", label, ".csv")))
cat("\nWindow means (per fall):\n")
print(yr_metrics %>% summarise(across(-c(yr, SpillYear), ~ round(mean(.x)))))

fish <- fish %>% left_join(yr_metrics %>% select(-yr), by = "SpillYear")

# ---------------------------------------------------------------- models ----
pri <- c(prior(normal(0, 2), class = "Intercept"),
         prior(normal(0, 1), class = "b"),
         prior(normal(0, 1), class = "sd"))
# RAM (8 GB machine): Stan compilation is the memory peak, so EVERY model uses
# one shared formula and is compiled once. Terms not in a given model are set
# to a column of zeros: a zero column contributes nothing to the likelihood and
# its coefficient simply returns its N(0,1) prior, so the posterior for the
# remaining terms is identical to fitting the reduced model. 2 chains run at a
# time; each fit is summarised then discarded (only the template is kept).
N_CORES <- 2
terms_all <- c("spill_std", "HarvestExposure", "Hatchery", "HarvestOpen", "HxOpen", "year_c", "Hxyr")
F_ALL <- ReturnedDownstream ~ spill_std + HarvestExposure + Hatchery + HarvestOpen + HxOpen +
  year_c + Hxyr + (1 | SpillYearFactor)
fish <- fish %>% mutate(year_c = (SpillYear - 2014) / 10,      # per decade, centred
                        HxOpen = Hatchery * HarvestOpen, Hxyr = Hatchery * year_c,
                        spill_std = 0)
template <- NULL
fit_model <- function(data, use) {
  for (t in setdiff(terms_all, use)) data[[t]] <- 0
  if (is.null(template)) {
    template <<- brm(F_ALL, data = data, family = bernoulli(), prior = pri,
                     iter = 4500, warmup = 1500, chains = 4, cores = N_CORES, seed = 42,
                     control = list(adapt_delta = 0.95), silent = 2, refresh = 0)
    template
  } else {
    update(template, newdata = data, recompile = FALSE,
           iter = 4500, warmup = 1500, chains = 4, cores = N_CORES, seed = 42,
           control = list(adapt_delta = 0.95), silent = 2, refresh = 0)
  }
}
summ <- function(fit, par, label, model) {
  d <- as_draws_df(fit)[[paste0("b_", par)]]
  ci <- quantile(d, c(0.025, 0.975))
  rs <- rhat(fit)[paste0("b_", par)]
  tibble(Model = model, Term = label, Mean = mean(d), Lower95 = ci[1], Upper95 = ci[2],
         P_gt0 = mean(d > 0), OR = exp(mean(d)), Rhat = rs,
         Divergent = sum(nuts_params(fit) %>% filter(Parameter == "divergent__") %>% pull(Value)))
}
# Checkpoint: each step's summary is saved; a rerun skips completed steps.
ck_dir <- file.path(out_dir, paste0("checkpoints", label)); dir.create(ck_dir, showWarnings = FALSE)
step <- function(name, fn) {
  p <- file.path(ck_dir, paste0(name, ".rds"))
  if (file.exists(p)) { cat("Skipping", name, "(checkpoint)\n"); return(readRDS(p)) }
  cat("Fitting", name, "\n")
  r <- fn(); saveRDS(r, p); invisible(gc()); r
}

res <- list()
std <- function(x) (x - mean(x)) / sd(x)

# Part A: spill_std + HarvestExposure (+ year RE); wild-only drops HarvestExposure
metrics <- c(paste0("AfterSummer", c("Hours", "Days", "TotalSpill")),
             paste0("AfterMaxT",   c("Hours", "Days", "TotalSpill")),
             paste0("SepNov",      c("Hours", "Days", "TotalSpill")),
             "FallSpillHours", "FallSpillDays", "FallTotalSpill",       # Aug-Nov baseline
             c("SpringSpillHours", "SpringSpillDays", "SpringTotalSpill"))  # manuscript spring models
wild <- filter(fish, Hatchery == 0)
for (m in metrics) {
  res[[length(res) + 1]] <- step(paste0("A_all_", m), function() {
    f <- fit_model(fish %>% mutate(spill_std = std(.data[[m]])),   # standardized across fish rows, as in manuscript
                   c("spill_std", "HarvestExposure"))
    bind_rows(summ(f, "spill_std", m, "All fish"),
              summ(f, "HarvestExposure", paste0(m, " | Harvest"), "All fish"))
  })
  res[[length(res) + 1]] <- step(paste0("A_wild_", m), function() {
    f <- fit_model(wild %>% mutate(spill_std = std(.data[[m]])), "spill_std")
    summ(f, "spill_std", m, "Wild only")
  })
}

# Part B: hatchery trend
hat <- filter(fish, Hatchery == 1)
hatch_contrast <- function(f, model) {   # harvest effect for hatchery fish = HarvestOpen + interaction
  d <- as_draws_df(f); h <- d$b_HarvestOpen + d$b_HxOpen
  tibble(Model = model, Term = "Harvest effect, hatchery fish", Mean = mean(h),
         Lower95 = quantile(h, .025), Upper95 = quantile(h, .975), P_gt0 = mean(h > 0),
         OR = exp(mean(h)), Rhat = NA, Divergent = NA)
}
res[[length(res) + 1]] <- step("B1", function() {
  f <- fit_model(fish, c("Hatchery", "HarvestOpen", "HxOpen"))
  m <- "B1 origin x harvest"
  bind_rows(lapply(c("Hatchery", "HarvestOpen", "HxOpen"), function(p) summ(f, p, p, m)),
            hatch_contrast(f, m))
})
res[[length(res) + 1]] <- step("B2", function() {
  f <- fit_model(fish, c("Hatchery", "HarvestOpen", "HxOpen", "year_c", "Hxyr"))
  m <- "B2 origin x harvest + origin-specific trend"
  bind_rows(lapply(c("Hatchery", "HarvestOpen", "HxOpen", "year_c", "Hxyr"), function(p) summ(f, p, p, m)),
            hatch_contrast(f, m))
})
res[[length(res) + 1]] <- step("B3", function() {
  f <- fit_model(hat, c("HarvestOpen", "year_c"))
  bind_rows(lapply(c("HarvestOpen", "year_c"), function(p) summ(f, p, p, "B3 hatchery only: harvest + trend")))
})
# B4: trend fitted to open-year hatchery fish only, extrapolated to closed-year fish
closed_h <- filter(hat, HarvestOpen == 0)
res[[length(res) + 1]] <- step("B4", function() {
  f <- fit_model(filter(hat, HarvestOpen == 1), "year_c")
  nd <- closed_h; for (t in setdiff(terms_all, "year_c")) nd[[t]] <- 0
  e <- rowMeans(posterior_epred(f, newdata = nd, re_formula = NA))   # population-level trend
  obs <- mean(closed_h$ReturnedDownstream)
  bind_rows(summ(f, "year_c", "year_c", "B4 hatchery open years: trend"),
            tibble(Model = "B4 hatchery open years: trend",
                   Term = sprintf("Predicted closed-yr hatchery return (observed %.3f, n=%d)", obs, nrow(closed_h)),
                   Mean = mean(e), Lower95 = quantile(e, .025), Upper95 = quantile(e, .975),
                   P_gt0 = mean(e < obs), OR = NA, Rhat = NA, Divergent = NA))   # P_gt0 here = P(observed > predicted)
})

out <- bind_rows(res) %>% mutate(across(c(Mean, Lower95, Upper95, OR), ~ round(.x, 3)),
                                 P_gt0 = round(P_gt0, 3), Rhat = round(Rhat, 3))
write_csv(out, file.path(out_dir, paste0("spill_windows_and_trend_results", label, ".csv")))
print(out, n = 100, width = 200)
cat("\nDONE\n")
