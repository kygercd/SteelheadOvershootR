###############################################################################
# Step 7. Year-level temperature and Wells Dam steelhead count covariates
# (agency review, manuscript lines 449-451).
#
# Each covariate is added to the manuscript model
#   ReturnedDownstream ~ FallSpillHours(std) + HarvestExposure + (1 | SpillYear)
# (all fish), the wild-only version (spill only), and the origin x harvest +
# origin-specific trend model (B2 in wdfw_spill_windows_and_trend.R).
#
# Covariates, by fall year (fall of SpillYear - 1, when overshoot fish arrive):
#   TempAugSep : mean daily tailwater temperature Aug 1 - Sep 30 (Wells sensor,
#                gaps filled with the gap-filled Rocky Reach series)
#   TempMax    : maximum daily mean temperature Jul-Oct (same series)
#   WellsCount : log of steelhead counted at Wells Dam Jun 1 - Nov 15 (DART
#                adult daily counts, data/raw/revised/dart_wells_adult_daily_2003_2024.csv.gz)
# Each is standardized across fish rows, as the spill covariates are.
#
# Priors, MCMC settings, and the shared-formula / checkpoint scheme are the
# same as step 4. Compiling this formula needs ~4.2 GB; on an 8 GB machine run
# with R_MAKEVARS_USER=revised_analysis/R/Makevars.lowmem_O1 under
# systemd-run --user --scope -p MemoryMax=4400M -p MemorySwapMax=512M.
#
# Usage (from the repository root):
#   Rscript revised_analysis/R/07_temperature_and_count_covariates.R [analysis_csv] [label] [first_spill_year]
#   Default: corrected data set, label "corrected", all spill years.
#   Years with full downstream array coverage: ... revised_analysis/data/analysis_fish_corrected.csv corrected_from2010 2010
# Outputs: revised_analysis/results/temp_count_results_<label>.csv,
#          temp_count_by_year_<label>.csv; checkpoints in results/checkpoints_tempcount_<label>/
###############################################################################
suppressMessages({library(brms); library(tidyverse); library(lubridate); library(posterior)})
set.seed(42)
setwd(Sys.getenv("OVERSHOOT_ROOT", "."))  # run from the repository root
args <- commandArgs(trailingOnly = TRUE)
in_csv <- if (length(args) >= 1) args[1] else "revised_analysis/data/analysis_fish_corrected.csv"
label  <- paste0("_", if (length(args) >= 2) args[2] else "corrected")
first_year <- if (length(args) >= 3) as.integer(args[3]) else -Inf
out_dir <- "revised_analysis/results"; dir.create(out_dir, showWarnings = FALSE)

fish <- read_csv(in_csv, show_col_types = FALSE) %>%
  filter(SpillYear >= first_year) %>%
  mutate(SpillYearFactor = factor(SpillYear),
         Hatchery    = as.integer(`Rear Type Code` == "H"),
         HarvestOpen = as.integer(Harvest_Status == "Open"))

# ----------------------------------------------------------- temperature ----
daily <- read_csv("merged_spill_2000_2024.csv", show_col_types = FALSE,
                  col_select = c(DateTime, `TEMP AT SENSOR (C)`)) %>%
  rename(temp = `TEMP AT SENSOR (C)`) %>%
  mutate(date = as_date(parse_date_time(DateTime, c("ymd HMS", "ymd")))) %>%
  filter(year(date) >= 2004, year(date) <= 2023, month(date) %in% 7:10) %>%
  group_by(date) %>%
  summarise(temp_wel = if (any(!is.na(temp))) mean(temp, na.rm = TRUE) else NA_real_,
            .groups = "drop")
rrh <- read_csv("Entiat Wild Temperature/rrh_temperature_daily.csv", show_col_types = FALSE) %>%
  select(date, temp_rrh = temp_c)
temp_yr <- daily %>% left_join(rrh, by = "date") %>%
  mutate(temp = coalesce(temp_wel, temp_rrh), yr = year(date)) %>%
  group_by(yr) %>%
  summarise(TempAugSep = mean(temp[month(date) %in% 8:9], na.rm = TRUE),
            n_augsep   = sum(!is.na(temp[month(date) %in% 8:9])),   # of 61 days
            n_wel_augsep = sum(!is.na(temp_wel[month(date) %in% 8:9])),
            TempMax    = max(temp, na.rm = TRUE),
            .groups = "drop")

# --------------------------------------------------------- Wells counts -----
cnt_yr <- read_csv("data/raw/revised/dart_wells_adult_daily_2003_2024.csv.gz",
                   show_col_types = FALSE, col_types = cols(.default = "c")) %>%
  mutate(date = suppressWarnings(as_date(Date)), Stlhd = as.numeric(Stlhd),
         WStlhd = as.numeric(WStlhd)) %>%
  filter(!is.na(date), month(date) >= 6, date <= make_date(year(date), 11, 15)) %>%
  group_by(yr = year(date)) %>%
  summarise(WellsCount = sum(Stlhd, na.rm = TRUE), WellsWildCount = sum(WStlhd, na.rm = TRUE),
            .groups = "drop")

yr_cov <- temp_yr %>% inner_join(cnt_yr, by = "yr") %>% mutate(SpillYear = yr + 1)
stopifnot(all(unique(fish$SpillYear) %in% yr_cov$SpillYear))

# Year-level context: fallback rates and correlations with existing covariates
yr_fish <- fish %>% group_by(SpillYear) %>%
  summarise(n = n(), n_wild = sum(Hatchery == 0), down = mean(ReturnedDownstream),
            HarvestOpen = first(HarvestOpen), FallSpillHours = first(FallSpillHours))
yr_tab <- yr_cov %>% inner_join(yr_fish, by = "SpillYear")
write_csv(yr_tab, file.path(out_dir, paste0("temp_count_by_year", label, ".csv")))
print(yr_tab, n = 25, width = 200)
cat(sprintf("\nYear-level correlations (n = %d years):\n", nrow(yr_tab)))
print(round(cor(yr_tab %>% transmute(TempAugSep, TempMax, logCount = log(WellsCount),
                                     FallSpillHours, HarvestOpen, SpillYear)), 2))

fish <- fish %>% left_join(yr_cov %>% select(SpillYear, TempAugSep, TempMax, WellsCount),
                           by = "SpillYear")
rm(daily, rrh); invisible(gc())   # RAM: free the hourly temperature read before Stan compiles

# ---------------------------------------------------------------- models ----
pri <- c(prior(normal(0, 2), class = "Intercept"),
         prior(normal(0, 1), class = "b"),
         prior(normal(0, 1), class = "sd"))
# One shared formula, compiled once; terms not in a model are zero columns
# (their coefficients return the prior; other posteriors are unaffected).
N_CORES <- 1   # 1 chain at a time: OOM-killed at the 4 GB cap with 2 (other apps holding swap)
terms_all <- c("spill_std", "HarvestExposure", "Hatchery", "HarvestOpen", "HxOpen",
               "year_c", "Hxyr", "temp_std", "count_std")
F_ALL <- ReturnedDownstream ~ spill_std + HarvestExposure + Hatchery + HarvestOpen + HxOpen +
  year_c + Hxyr + temp_std + count_std + (1 | SpillYearFactor)
std <- function(x) (x - mean(x)) / sd(x)
fish <- fish %>% mutate(year_c = (SpillYear - 2014) / 10,
                        HxOpen = Hatchery * HarvestOpen, Hxyr = Hatchery * year_c,
                        spill_std = std(FallSpillHours), temp_std = 0, count_std = 0)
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
summ <- function(fit, par, model) {
  d <- as_draws_df(fit)[[paste0("b_", par)]]
  ci <- quantile(d, c(0.025, 0.975))
  tibble(Model = model, Term = par, Mean = mean(d), Lower95 = ci[1], Upper95 = ci[2],
         P_gt0 = mean(d > 0), OR = exp(mean(d)), Rhat = rhat(fit)[paste0("b_", par)],
         Divergent = sum(nuts_params(fit) %>% filter(Parameter == "divergent__") %>% pull(Value)),
         sd_year = mean(as_draws_df(fit)$sd_SpillYearFactor__Intercept))
}
hatch_contrast <- function(f, model) {
  d <- as_draws_df(f); h <- d$b_HarvestOpen + d$b_HxOpen
  tibble(Model = model, Term = "Harvest effect, hatchery fish", Mean = mean(h),
         Lower95 = quantile(h, .025), Upper95 = quantile(h, .975), P_gt0 = mean(h > 0),
         OR = exp(mean(h)), Rhat = NA, Divergent = NA, sd_year = NA)
}
ck_dir <- file.path(out_dir, paste0("checkpoints_tempcount", label)); dir.create(ck_dir, showWarnings = FALSE)
step <- function(name, fn) {
  p <- file.path(ck_dir, paste0(name, ".rds"))
  if (file.exists(p)) { cat("Skipping", name, "(checkpoint)\n"); return(readRDS(p)) }
  cat("Fitting", name, "\n")
  r <- fn(); saveRDS(r, p); invisible(gc()); r
}

# Covariate sets: (name, temperature column or NA, include count)
sets <- list(Base = c(NA, FALSE), TempAugSep = c("TempAugSep", FALSE),
             TempMax = c("TempMax", FALSE), Count = c(NA, TRUE),
             TempAugSep_Count = c("TempAugSep", TRUE))
add_cov <- function(d, s) {
  d$temp_std  <- if (!is.na(s[1])) std(d[[s[1]]]) else 0
  d$count_std <- if (as.logical(s[2])) std(log(d$WellsCount)) else 0
  d
}
cov_terms <- function(s) c(if (!is.na(s[1])) "temp_std", if (as.logical(s[2])) "count_std")

res <- list()
wild <- filter(fish, Hatchery == 0) %>% mutate(spill_std = std(FallSpillHours))
for (nm in names(sets)) {
  s <- sets[[nm]]
  res[[length(res) + 1]] <- step(paste0("All_", nm), function() {
    use <- c("spill_std", "HarvestExposure", cov_terms(s))
    f <- fit_model(add_cov(fish, s), use)
    bind_rows(lapply(use, function(p) summ(f, p, paste("All fish:", nm))))
  })
  res[[length(res) + 1]] <- step(paste0("Wild_", nm), function() {
    use <- c("spill_std", cov_terms(s))
    f <- fit_model(add_cov(wild, s), use)
    bind_rows(lapply(use, function(p) summ(f, p, paste("Wild only:", nm))))
  })
}
b2 <- c("Hatchery", "HarvestOpen", "HxOpen", "year_c", "Hxyr")
for (nm in c("Base", "TempAugSep_Count")) {
  s <- sets[[nm]]
  res[[length(res) + 1]] <- step(paste0("B2_", nm), function() {
    use <- c(b2, cov_terms(s))
    f <- fit_model(add_cov(fish, s), use)
    m <- paste("B2 origin x harvest + origin trend:", nm)
    bind_rows(lapply(use, function(p) summ(f, p, m)), hatch_contrast(f, m))
  })
}

out <- bind_rows(res) %>% mutate(across(c(Mean, Lower95, Upper95, OR, sd_year), ~ round(.x, 3)),
                                 P_gt0 = round(P_gt0, 3), Rhat = round(Rhat, 3))
write_csv(out, file.path(out_dir, paste0("temp_count_results", label, ".csv")))
print(out, n = 100, width = 200)
cat("\nDONE\n")
