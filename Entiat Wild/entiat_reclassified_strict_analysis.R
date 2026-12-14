###############################################################################
# Reclassified strict-outcome analysis
#
# Extends the cleaned strict analysis by reclassifying ALL fish based on
# their ACTUAL Entiat entry season rather than their RRF anchor season.
# Both Group A and Group B fish have fall RRF anchors, but many first enter
# the Entiat in spring after overwintering. Those fish are reclassified as
# spring returners and scored with the spring criterion (ENL within 18 months
# is sufficient), and their p_ENL is recomputed at the actual spring entry
# date's flow rather than the fall anchor date's flow (spring flows are
# typically higher → lower detection efficiency).
#
# Fall-entry fish of both groups retain the strict fall criterion
# (ENL + ≥1 upstream site within 18 months).
#
# Models fit:
#   S1r: EntiatSpawned_r ~ wells + harvest + (1|year)         [standard]
#   S2r: detection-corrected compound likelihood               [det-corr]
#   S3r: wells * spring_return_r interaction                  [season]
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(brms)
})

setwd(file.path(Sys.getenv("OVERSHOOT_ROOT", "."), "Entiat Wild"))

MCMC_ITER   <- 4500
MCMC_WARMUP <- 1500
MCMC_CHAINS <- 4
MCMC_CORES  <- 4
ADAPT_DELTA <- 0.95

# ---- Load data ---------------------------------------------------------------
raw_main <- read_csv("EntiatWildSteel.csv", show_col_types = FALSE) %>%
  rename(tag = `Tag Code`, site = `Site Name`) %>%
  mutate(first_dt     = mdy_hm(`First Time Value`),
         release_date = mdy(`Release Date MMDDYYYY`))

load("entiat_cleaned_strict_models.RData")   # fish_clean, bad_tags, season_means
load("gateway_bayesian_models.RData")        # fit_enl, flow_enl, entiat

# season_means (yr x season mean p_enl) loaded from entiat_cleaned_strict_models.RData
overall_spring_p <- mean(season_means$mean_p_enl[season_means$season == "spring"])
overall_fall_p   <- mean(season_means$mean_p_enl[season_means$season == "fall"])

get_seasonal_p_enl <- function(return_year, season) {
  val <- season_means %>%
    filter(yr == return_year, season == !!season) %>%
    pull(mean_p_enl)
  if (length(val) == 0 || is.na(val))
    return(if (season == "spring") overall_spring_p else overall_fall_p)
  val
}

entiat_sites <- c("ENL - Lower Entiat River","ENM - Middle Entiat River",
                  "ENA - Upper Entiat River at rkm 17.1",
                  "ENF - Upper Entiat River at rkm 40.6",
                  "ENS - Upper Entiat River at rkm 35.7",
                  "EHL - Entiat NFH Adult Ladder",
                  "MAD - Mad River, Entiat River Basin",
                  "UMR - Upper Mad Rv. Temporary Array",
                  "SR1 - Top of Entiat R side channel",
                  "SR2 - Bot of Entiat R side channel",
                  "HS1 - Top of side channel near ENFH",
                  "HS2 - Bottom side channel near ENFH",
                  "HN1 - Top of Harrison side channel",
                  "HN2 - Middle Harrison Side Channel",
                  "HN3 - Bottom Harrison Side Channel",
                  "TLT - Tillicum Creek Temporary Array",
                  "RCT - Roaring Creek Temporary Array",
                  "URT - Upper Roaring Temporary Array")
entiat_upstream <- setdiff(entiat_sites, "ENL - Lower Entiat River")

# ---- ENL detection efficiency scaling parameters ----------------------------
enl_logq_mean <- mean(entiat$log_q)
enl_logq_sd   <- sd(entiat$log_q)
enl_base_year <- min(entiat$year)
flow_enl      <- flow_enl %>% mutate(date = as.Date(date))

predict_p_enl_at_date <- function(entry_date, return_year) {
  q <- flow_enl %>% filter(date == as.Date(entry_date)) %>% pull(discharge)
  if (length(q) == 0 || is.na(q)) return(NA_real_)
  lq_s <- (log(q) - enl_logq_mean) / enl_logq_sd
  yr   <- return_year - enl_base_year
  nd   <- data.frame(log_q_s = lq_s, log_q2_s = lq_s^2, year = yr)
  mean(posterior_epred(fit_enl, newdata = nd,
                       allow_new_levels = TRUE, sample_new_levels = "gaussian"))
}

# =============================================================================
# RECLASSIFY ALL FISH BY ACTUAL ENTIAT ENTRY SEASON
# =============================================================================
cat("Reclassifying all fish by actual Entiat entry season...\n")

reclassify_results <- map_dfr(fish_clean$TagCode, function(tc) {
  fm      <- fish_clean %>% filter(TagCode == tc)
  dets    <- raw_main  %>% filter(tag == tc) %>% arrange(first_dt)
  anchor  <- as_datetime(fm$rrf_anchor)
  win_end <- anchor %m+% months(18)

  # All Entiat detections within the 18-month window
  enl_in <- dets %>% filter(site == "ENL - Lower Entiat River",
                              first_dt > anchor, first_dt <= win_end)
  up_in  <- dets %>% filter(site %in% entiat_upstream,
                              first_dt > anchor, first_dt <= win_end)

  has_enl      <- nrow(enl_in) > 0
  has_upstream <- nrow(up_in)  > 0

  # Never detected in Entiat
  if (!has_enl && !has_upstream) {
    return(tibble(TagCode = tc,
                  spring_return_r   = 0L,
                  EntiatSpawned_r   = 0L,
                  p_enl_r           = fm$p_enl_corrected,
                  entiat_entry_date = as.Date(NA),
                  reclassified      = FALSE))
  }

  # Spring ENL: detected at ENL in Jan–Jun
  spring_enl <- has_enl && any(month(enl_in$first_dt) %in% 1:6)
  # Spring upstream: detected upstream in Jan–Jun
  spring_up  <- has_upstream && any(month(up_in$first_dt) %in% 1:6)

  # A fish is a SPRING MIGRANT if it has ANY spring Entiat detection (ENL or
  # upstream). Most fish enter ENL in fall, overwinter, and spawn in spring.
  # Only fish with exclusively fall detections and no upstream confirmation
  # are treated as fall fish.
  is_spring_migrant <- spring_enl || spring_up

  # Success criterion:
  # Group A: upstream detection (any season) OR spring ENL = success.
  #          Fall ENL only (no upstream, no spring return) = failure.
  # Group B: any Entiat detection = success (these fish already navigated
  #          back past Wells Dam to reach the Entiat).
  if (fm$group == "B") {
    spawned_r <- 1L
  } else {
    spawned_r <- as.integer(has_upstream | spring_enl)
  }

  # p_enl: use spring ENL date when available (best estimate of efficiency
  # during actual spawning migration); otherwise fall ENL; otherwise first
  # upstream date as a proxy for when the fish crossed ENL undetected.
  if (spring_enl) {
    spring_enl_dts <- enl_in$first_dt[month(enl_in$first_dt) %in% 1:6]
    ref_date <- as.Date(min(spring_enl_dts))
  } else if (has_enl) {
    ref_date <- as.Date(min(enl_in$first_dt))
  } else {
    ref_date <- as.Date(min(up_in$first_dt))
  }

  # Compound detection: fish with both fall and spring ENL crossings made two
  # separate entry attempts → p_detect = 1 - (1-p_fall)(1-p_spring)
  enl_fall_dts <- enl_in$first_dt[month(enl_in$first_dt) %in% 7:12]
  has_fall_enl <- length(enl_fall_dts) > 0

  if (spring_enl && has_fall_enl) {
    p_fall   <- predict_p_enl_at_date(as.Date(min(enl_fall_dts)), fm$ReturnYear)
    p_spring <- predict_p_enl_at_date(ref_date, fm$ReturnYear)
    if (is.na(p_fall))   p_fall   <- get_seasonal_p_enl(fm$ReturnYear, "fall")
    if (is.na(p_spring)) p_spring <- get_seasonal_p_enl(fm$ReturnYear, "spring")
    p_enl_new <- 1 - (1 - p_fall) * (1 - p_spring)
  } else {
    p_enl_new <- predict_p_enl_at_date(ref_date, fm$ReturnYear)
    if (is.na(p_enl_new)) p_enl_new <- fm$p_enl_corrected
  }

  tibble(TagCode = tc,
         spring_return_r   = as.integer(is_spring_migrant),
         EntiatSpawned_r   = spawned_r,
         p_enl_r           = p_enl_new,
         entiat_entry_date = ref_date,
         reclassified      = is_spring_migrant)
})

cat(sprintf("Fish reclassified as spring entry: %d total (Group A: %d, Group B: %d)\n",
            sum(reclassify_results$reclassified),
            sum(reclassify_results$reclassified &
                  fish_clean$group[match(reclassify_results$TagCode, fish_clean$TagCode)] == "A"),
            sum(reclassify_results$reclassified &
                  fish_clean$group[match(reclassify_results$TagCode, fish_clean$TagCode)] == "B")))

# Summarise outcome change by group
cat("\nOutcome change from reclassification:\n")
fish_clean %>%
  left_join(reclassify_results %>% select(TagCode, EntiatSpawned_r, reclassified),
            by = "TagCode") %>%
  count(group, EntiatSpawned, EntiatSpawned_r) %>%
  mutate(change = case_when(
    EntiatSpawned == EntiatSpawned_r ~ "unchanged",
    EntiatSpawned == 0 & EntiatSpawned_r == 1 ~ "0 -> 1 (gained)",
    TRUE ~ "1 -> 0 (lost)")) %>%
  print()

# Merge reclassified columns into fish_clean
fish_r <- fish_clean %>%
  left_join(reclassify_results %>%
              select(TagCode, spring_return_r, EntiatSpawned_r, p_enl_r,
                     reclassified),
            by = "TagCode") %>%
  mutate(
    p_enl_r_safe      = pmax(0.01, pmin(0.99, p_enl_r)),
    ReturnYearFactor  = factor(ReturnYear)
  )

# ---- Descriptive summary -----------------------------------------------------
cat("\n======================================================================\n")
cat("RECLASSIFIED STRICT OUTCOME\n")
cat(sprintf("n = %d fish\n", nrow(fish_r)))
cat("======================================================================\n\n")

cat("Group × reclassified season breakdown:\n")
fish_r %>%
  mutate(SeasonR = if_else(spring_return_r == 1, "Spring", "Fall")) %>%
  group_by(group, SeasonR) %>%
  summarise(n = n(), spawned = sum(EntiatSpawned_r),
            pct = round(mean(EntiatSpawned_r) * 100, 1), .groups = "drop") %>%
  print()

cat("\nOverall by group:\n")
fish_r %>%
  group_by(group) %>%
  summarise(n = n(), spawned = sum(EntiatSpawned_r),
            pct = round(mean(EntiatSpawned_r) * 100, 1), .groups = "drop") %>%
  print()

cat("\np_enl comparison for reclassified Group B fish:\n")
fish_r %>% filter(group == "B", reclassified) %>%
  summarise(mean_p_enl_orig  = round(mean(p_enl,   na.rm = TRUE), 3),
            mean_p_enl_spring = round(mean(p_enl_r, na.rm = TRUE), 3)) %>%
  print()

# ---- MCMC priors -------------------------------------------------------------
model_priors <- c(
  prior(normal(0, 1.5), class = "b"),
  prior(normal(0, 1.5), class = "Intercept"),
  prior(exponential(1), class = "sd")
)

# ---- Model S1r: Standard -----------------------------------------------------
cat("\n======================================================================\n")
cat("MODEL S1r: EntiatSpawned_r ~ wells + harvest + (1|year)\n")
cat("======================================================================\n")

fit_s1r <- brm(
  EntiatSpawned_r ~ wells_interaction + harvest_open + (1 | ReturnYearFactor),
  data    = fish_r, family = bernoulli(link = "logit"),
  prior   = model_priors,
  iter    = MCMC_ITER, warmup = MCMC_WARMUP,
  chains  = MCMC_CHAINS, cores  = MCMC_CORES,
  seed    = 42, control = list(adapt_delta = ADAPT_DELTA),
  silent  = 2, refresh = 500
)

post_s1r <- as_draws_df(fit_s1r)
b_s1r    <- post_s1r$b_wells_interaction
ci_s1r   <- quantile(b_s1r, c(0.025, 0.975))
cat(sprintf("\nWells: beta=%.3f, OR=%.3f, 95%% CI [%.3f, %.3f], P(<0)=%.4f\n",
            mean(b_s1r), exp(mean(b_s1r)), ci_s1r[1], ci_s1r[2], mean(b_s1r < 0)))

# ---- Model S2r: Detection-corrected ------------------------------------------
cat("\n======================================================================\n")
cat("MODEL S2r: detection-corrected, p_enl at actual entry date\n")
cat("======================================================================\n")

det_corrected_family <- custom_family(
  "det_corrected", dpars = "mu", links = "logit", type = "int",
  vars = "vreal1[n]")
stan_functions <- "
  real det_corrected_lpmf(int y, real mu, real vreal1) {
    real pi_obs = mu * vreal1;
    pi_obs = fmax(1e-10, fmin(1 - 1e-10, pi_obs));
    return bernoulli_lpmf(y | pi_obs);
  }
"
sv <- stanvar(scode = stan_functions, block = "functions")

fit_s2r <- brm(
  bf(EntiatSpawned_r | vreal(p_enl_r_safe) ~
       wells_interaction + harvest_open + (1 | ReturnYearFactor)),
  data    = fish_r %>% filter(!is.na(p_enl_r_safe)),
  family  = det_corrected_family, stanvars = sv,
  prior   = model_priors,
  iter    = MCMC_ITER, warmup = MCMC_WARMUP,
  chains  = MCMC_CHAINS, cores  = MCMC_CORES,
  seed    = 42, control = list(adapt_delta = ADAPT_DELTA),
  silent  = 2, refresh = 500
)

post_s2r <- as_draws_df(fit_s2r)
b_s2r    <- post_s2r$b_wells_interaction
ci_s2r   <- quantile(b_s2r, c(0.025, 0.975))
cat(sprintf("\nWells: beta=%.3f, OR=%.3f, 95%% CI [%.3f, %.3f], P(<0)=%.4f  n=%d\n",
            mean(b_s2r), exp(mean(b_s2r)), ci_s2r[1], ci_s2r[2], mean(b_s2r < 0),
            nrow(fit_s2r$data)))

# ---- Model S3r: Season interaction -------------------------------------------
cat("\n======================================================================\n")
cat("MODEL S3r: wells * spring_return_r interaction\n")
cat("======================================================================\n")

fit_s3r <- brm(
  EntiatSpawned_r ~ wells_interaction * spring_return_r + harvest_open
                  + (1 | ReturnYearFactor),
  data    = fish_r, family = bernoulli(link = "logit"),
  prior   = model_priors,
  iter    = MCMC_ITER, warmup = MCMC_WARMUP,
  chains  = MCMC_CHAINS, cores  = MCMC_CORES,
  seed    = 42, control = list(adapt_delta = ADAPT_DELTA),
  silent  = 2, refresh = 500
)

post_s3r    <- as_draws_df(fit_s3r)
b_fall_s3r  <- post_s3r$b_wells_interaction
b_inter_s3r <- post_s3r$`b_wells_interaction:spring_return_r`
b_spr_s3r   <- b_fall_s3r + b_inter_s3r
ci_fall_r   <- quantile(b_fall_s3r, c(0.025, 0.975))
ci_spr_r    <- quantile(b_spr_s3r,  c(0.025, 0.975))
ci_inter_r  <- quantile(b_inter_s3r, c(0.025, 0.975))

cat(sprintf("\nWells FALL:   beta=%.3f, OR=%.3f, CI [%.3f, %.3f], P(<0)=%.4f\n",
            mean(b_fall_s3r),  exp(mean(b_fall_s3r)),  ci_fall_r[1],  ci_fall_r[2],
            mean(b_fall_s3r < 0)))
cat(sprintf("Wells SPRING: beta=%.3f, OR=%.3f, CI [%.3f, %.3f], P(<0)=%.4f\n",
            mean(b_spr_s3r),   exp(mean(b_spr_s3r)),   ci_spr_r[1],   ci_spr_r[2],
            mean(b_spr_s3r < 0)))
cat(sprintf("Interaction:  beta=%.3f, CI [%.3f, %.3f], P(>0)=%.4f\n",
            mean(b_inter_s3r), ci_inter_r[1], ci_inter_r[2],
            mean(b_inter_s3r > 0)))

# ---- Comparison table --------------------------------------------------------
cat("\n======================================================================\n")
cat("COMPARISON: Original strict vs. Reclassified strict\n")
cat("======================================================================\n")

load("entiat_cleaned_strict_models.RData")

make_row <- function(label, b_vec, n = NULL) {
  ci <- quantile(b_vec, c(0.025, 0.975))
  tibble(Model = label, n = n, Beta = mean(b_vec), OR = exp(mean(b_vec)),
         CI_low = ci[1], CI_high = ci[2], P_neg = mean(b_vec < 0))
}

comparison_r <- bind_rows(
  make_row("Strict (original) — standard",    as_draws_df(fit_s1c)$b_wells_interaction, nrow(fit_s1c$data)),
  make_row("Strict (original) — det-corr",    as_draws_df(fit_s2c)$b_wells_interaction, nrow(fit_s2c$data)),
  make_row("Strict (reclassified) — standard", b_s1r, nrow(fit_s1r$data)),
  make_row("Strict (reclassified) — det-corr", b_s2r, nrow(fit_s2r$data))
) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))

print(comparison_r)

# ---- Save --------------------------------------------------------------------
save(fit_s1r, fit_s2r, fit_s3r, fish_r, reclassify_results, comparison_r,
     file = "entiat_reclassified_strict_models.RData")
cat("\nSaved: entiat_reclassified_strict_models.RData\n")

write_csv(comparison_r, "entiat_reclassified_strict_comparison.csv")
cat("Saved: entiat_reclassified_strict_comparison.csv\n")

cat("\n======================================================================\n")
cat("ANALYSIS COMPLETE\n")
cat("======================================================================\n")
