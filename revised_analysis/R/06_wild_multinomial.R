# Step 6. Wild-fish multinomial fate model (Wells Dam / Below / Above) on the corrected
# data set. Model, priors and MCMC settings are copied from
# Wild/multinomial_wild_fish_analysis.R; three data-handling differences:
#   1. corrected fish list (revised_analysis/data/all_overshoot_fish_corrected.csv) with tag-history fates;
#   2. censored tags are removed (the original script applied no censoring), using
#      censored_tags_corrected.csv (see 02_apply_tag_history_fates.R);
#   3. SpillYear uses the June 1 cutoff from the main analysis (the original used
#      calendar year + 1), limited to 2005-2024.
# RAM: cores = 2, one fit at a time, each fit summarised then dropped.
suppressMessages({library(tidyverse); library(lubridate); library(brms)})
setwd(Sys.getenv("OVERSHOOT_ROOT", "."))  # run from the repository root
RB <- "revised_analysis/data"

fish <- read_csv(file.path(RB, "all_overshoot_fish_corrected.csv"), show_col_types = FALSE) %>%
  mutate(FirstWellsDate = as_datetime(FirstWellsDate), WellsYear = year(FirstWellsDate))
cens <- read_csv(file.path(RB, "censored_tags_corrected.csv"), col_names = "TagCode",
                 show_col_types = FALSE)$TagCode
rear <- read_csv(file.path(RB, "OvershootRearType_corrected.csv"), show_col_types = FALSE) %>%
  rename(TagCode = `Tag Code`) %>% select(TagCode, `Rear Type Code`) %>% distinct()
harvest <- read_csv("Harvest_Open_Closed.csv", show_col_types = FALSE)
sc <- read_csv(file.path(RB, "site_classifications_corrected.csv"), show_col_types = FALSE)
site_to_zone <- setNames(sc$Zone, sc$Site)
classify <- function(s) {
  for (k in names(site_to_zone)) if (grepl(k, s, fixed = TRUE)) return(site_to_zone[[k]])
  if (grepl("Wells|WEA|WEL|WEJ", s)) return("Wells Dam")
  "Unknown"
}

spill <- read_csv("revised_analysis/data/merged_spill_corrected.csv.gz", show_col_types = FALSE) %>%
  mutate(DateTime = parse_date_time(DateTime, c("ymd HMS", "ymd")),
         Year = year(DateTime), Month = month(DateTime), Day = day(DateTime))
metrics <- function(d) d %>% group_by(Year) %>%
  summarise(TotalSpill = sum(`SPILL (KCFS)`, na.rm = TRUE), .groups = "drop")
spill_metrics <- full_join(
  metrics(filter(spill, Month %in% 8:11)) %>% transmute(SpillYear = Year + 1, FallTotalSpill = TotalSpill),
  metrics(filter(spill, Month %in% 1:3)) %>% transmute(SpillYear = Year, SpringTotalSpill = TotalSpill),
  by = "SpillYear") %>%
  # Alternative fall windows, built by 04_spill_windows_and_trend.R (yr = SpillYear)
  left_join(read_csv("revised_analysis/results/spill_window_metrics_by_year_corrected.csv", show_col_types = FALSE) %>%
              select(SpillYear = yr, starts_with("AfterSummer"), starts_with("AfterMaxT"), starts_with("SepNov")),
            by = "SpillYear")

d <- fish %>%
  filter(!TagCode %in% cens, SpillYear >= 2005, SpillYear <= 2024) %>%
  left_join(rear, by = "TagCode") %>% filter(`Rear Type Code` == "W") %>%
  left_join(harvest, by = c("WellsYear" = "Year")) %>%
  mutate(Zone = sapply(LastDetectionSite, classify)) %>%
  filter(Zone %in% c("Below", "Above", "Wells Dam")) %>%
  left_join(spill_metrics, by = "SpillYear") %>%
  filter(!is.na(FallTotalSpill), !is.na(SpringTotalSpill)) %>%
  mutate(Fate = factor(Zone, levels = c("Wells Dam", "Below", "Above")),
         HarvestOpen = as.integer(Harvest_Status == "Open"),
         SpillYearFactor = factor(SpillYear))
cat(sprintf("Wild fish: %d\n", nrow(d)))
print(table(d$Fate)); print(table(d$Basin, d$Fate))
write_csv(d, file.path(RB, "wild_multinomial_data.csv"))

pri <- c(prior(normal(0, 2), class = "Intercept", dpar = "muBelow"),
         prior(normal(0, 2), class = "Intercept", dpar = "muAbove"),
         prior(normal(0, 1), class = "b", dpar = "muBelow"),
         prior(normal(0, 1), class = "b", dpar = "muAbove"),
         prior(normal(0, 1), class = "sd", dpar = "muBelow"),
         prior(normal(0, 1), class = "sd", dpar = "muAbove"))
hdi <- function(x) { r <- bayestestR::hdi(x, ci = 0.95); c(r$CI_low, r$CI_high) }

fit_one <- function(metric, fit0 = NULL) {
  cat("Fitting", metric, "\n")
  dd <- d %>% mutate(spill_std = (.data[[metric]] - mean(.data[[metric]])) / sd(.data[[metric]]))
  args <- list(formula = Fate ~ spill_std + HarvestOpen + (1 | SpillYearFactor), data = dd,
               family = categorical(link = "logit", refcat = "Wells Dam"), prior = pri,
               iter = 4500, warmup = 1500, chains = 4, cores = 2, seed = 42,
               control = list(adapt_delta = 0.95), silent = 2, refresh = 0)
  fit <- if (is.null(fit0)) do.call(brm, args) else update(fit0, newdata = dd, recompile = FALSE,
                                                           cores = 2, seed = 42, refresh = 0, silent = 2)
  p <- as_draws_df(fit)
  s <- summary(fit)$fixed
  out <- map_dfr(c(Downstream = "muBelow", Above = "muAbove"), function(k) {
    map_dfr(c(Spill = "spill_std", Harvest = "HarvestOpen"), function(t) {
      x <- p[[paste0("b_", k, "_", t)]]
      h <- hdi(x)
      tibble(Mean = mean(x), HDI_lo = h[1], HDI_hi = h[2], P_gt0 = mean(x > 0))
    }, .id = "Effect")
  }, .id = "Outcome") %>%
    mutate(Window = metric, n = nrow(dd), max_Rhat = max(s$Rhat, na.rm = TRUE),
           divergent = sum(nuts_params(fit)$Value[nuts_params(fit)$Parameter == "divergent__"]))
  list(out = out, fit = fit)
}
# Usage: Rscript revised_analysis/R/06_wild_multinomial.R [windows]  -- "windows" fits the 9 alternative-window
# metrics; default fits the original Aug-Nov and Jan-Mar total-spill models
windows <- length(commandArgs(trailingOnly = TRUE)) > 0 && commandArgs(trailingOnly = TRUE)[1] == "windows"
mets <- if (windows) paste0(rep(c("AfterSummer", "AfterMaxT", "SepNov"), each = 3),
                            c("Hours", "Days", "TotalSpill")) else c("FallTotalSpill", "SpringTotalSpill")
stopifnot(all(mets %in% names(d)), !anyNA(d[mets]))
res <- list(); f0 <- NULL
for (m in mets) {
  r <- fit_one(m, f0); f0 <- r$fit; res[[m]] <- r$out
  rm(r); gc()
}
res <- bind_rows(res)
write_csv(res, if (windows) "revised_analysis/results/wild_multinomial_windows_results.csv"
               else "revised_analysis/results/wild_multinomial_results.csv")
print(as.data.frame(res), digits = 3)
cat("DONE\n")
