###############################################################################
# Step 9. Sensitivity of the fallback models to detection efficiency of the
# downstream arrays (agency review, manuscript lines 399-400).
#
# Downstream arrays were built out over the study: RRJ detected no adults before
# 2010, LWE none before 2011, ENL/TUF none before 2008, and non-overshoot
# Wenatchee hatchery fish were detected in the Wenatchee basin 0% of the time in
# 2005-2007 (step 8). So:
#   (1) restrict to years with the main arrays operating (>= 2010, >= 2012);
#   (2) within those years, correct for detection:
#         P(detected downstream) = pdet_i * inv_logit(eta_i)
#       with pdet_i from downstream_pdet_by_fish.csv (a conservative, low estimate,
#       so the correction is an upper bound).
# Models: manuscript (spill + HarvestExposure), B1 (origin x harvest), B2 (B1 +
# origin-specific trend), wild only (spill). Uncorrected fits use pdet = 1 in the
# same formula, so corrected and uncorrected fits differ only in pdet.
#
# RAM: one shared formula, compiled once (zero columns for unused terms).
# Compiling needs ~4.2 GB; on an 8 GB machine run with
# R_MAKEVARS_USER=revised_analysis/R/Makevars.lowmem_O1 under
# systemd-run --user --scope -p MemoryMax=4400M -p MemorySwapMax=512M.
#
# Usage (from the repository root):
#   Rscript revised_analysis/R/09_detection_sensitivity.R [analysis_csv] [label]
# Inputs : analysis data set (default revised_analysis/data/analysis_fish_corrected.csv),
#          revised_analysis/results/downstream_pdet_by_fish.csv (step 8)
# Outputs: revised_analysis/results/detection_sensitivity_results_<label>.csv,
#          detection_sensitivity_samples_<label>.csv; checkpoints in
#          results/checkpoints_detsens_<label>/
###############################################################################
suppressMessages({library(brms); library(tidyverse); library(posterior)})
set.seed(42)
setwd(Sys.getenv("OVERSHOOT_ROOT", "."))  # run from the repository root
args <- commandArgs(trailingOnly = TRUE)
in_csv <- if (length(args) >= 1) args[1] else "revised_analysis/data/analysis_fish_corrected.csv"
label  <- paste0("_", if (length(args) >= 2) args[2] else "corrected")
out_dir <- "revised_analysis/results"; dir.create(out_dir, showWarnings = FALSE)

pd <- read_csv(file.path(out_dir, "downstream_pdet_by_fish.csv"), show_col_types = FALSE) %>%
  select(TagCode, pdet_est = pdet)
fish <- read_csv(in_csv, show_col_types = FALSE) %>%
  left_join(pd, by = "TagCode") %>%
  mutate(SpillYearFactor = factor(SpillYear),
         Hatchery    = as.integer(`Rear Type Code` == "H"),
         HarvestOpen = as.integer(Harvest_Status == "Open"),
         year_c = (SpillYear - 2014) / 10,
         HxOpen = Hatchery * HarvestOpen, Hxyr = Hatchery * year_c)
stopifnot(!anyNA(fish$pdet_est))

# ---------------------------------------------------------------- models ----
N_CORES <- 1
terms_all <- c("spill_std", "HarvestExposure", "Hatchery", "HarvestOpen", "HxOpen", "year_c", "Hxyr")
F_ALL <- bf(ReturnedDownstream ~ pdet * inv_logit(eta),
            eta ~ 1 + spill_std + HarvestExposure + Hatchery + HarvestOpen + HxOpen +
              year_c + Hxyr + (1 | SpillYearFactor),
            nl = TRUE)
pri <- c(prior(normal(0, 1), nlpar = "eta", class = "b"),
         prior(normal(0, 2), nlpar = "eta", coef = "Intercept"),
         prior(normal(0, 1), nlpar = "eta", class = "sd"))
std <- function(x) (x - mean(x)) / sd(x)
template <- NULL
fit_model <- function(data, use) {
  for (t in setdiff(terms_all, use)) data[[t]] <- 0
  if (is.null(template)) {
    template <<- brm(F_ALL, data = data, family = bernoulli(link = "identity"), prior = pri,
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
  d <- as_draws_df(fit)[[paste0("b_eta_", par)]]
  ci <- quantile(d, c(0.025, 0.975))
  tibble(Model = model, Term = par, Mean = mean(d), Lower95 = ci[1], Upper95 = ci[2],
         P_gt0 = mean(d > 0), OR = exp(mean(d)), Rhat = rhat(fit)[paste0("b_eta_", par)],
         Divergent = sum(nuts_params(fit) %>% filter(Parameter == "divergent__") %>% pull(Value)))
}
hatch_contrast <- function(f, model) {
  d <- as_draws_df(f); h <- d$b_eta_HarvestOpen + d$b_eta_HxOpen
  tibble(Model = model, Term = "Harvest effect, hatchery fish", Mean = mean(h),
         Lower95 = quantile(h, .025), Upper95 = quantile(h, .975), P_gt0 = mean(h > 0),
         OR = exp(mean(h)), Rhat = NA, Divergent = NA)
}
ck_dir <- file.path(out_dir, paste0("checkpoints_detsens", label)); dir.create(ck_dir, showWarnings = FALSE)
step <- function(name, fn) {
  p <- file.path(ck_dir, paste0(name, ".rds"))
  if (file.exists(p)) { cat("Skipping", name, "(checkpoint)\n"); return(readRDS(p)) }
  cat("Fitting", name, "\n")
  r <- fn(); saveRDS(r, p); invisible(gc()); r
}

specs <- list(
  M  = list(use = c("spill_std", "HarvestExposure"), wild = FALSE),
  B1 = list(use = c("Hatchery", "HarvestOpen", "HxOpen"), wild = FALSE),
  B2 = list(use = c("Hatchery", "HarvestOpen", "HxOpen", "year_c", "Hxyr"), wild = FALSE),
  Wild = list(use = "spill_std", wild = TRUE))
runs <- list(list(yr = 2005, corr = FALSE, models = c("M", "B1", "B2", "Wild")))
for (y in c(2010, 2012)) for (cr in c(FALSE, TRUE))
  runs[[length(runs) + 1]] <- list(yr = y, corr = cr, models = names(specs))

res <- list(); sizes <- list()
for (r in runs) {
  for (m in r$models) {
    s <- specs[[m]]
    nm <- sprintf("%s_from%d_%s", m, r$yr, if (r$corr) "corrected" else "uncorrected")
    dat <- fish %>% filter(SpillYear >= r$yr, if (s$wild) Hatchery == 0 else TRUE) %>%
      mutate(spill_std = std(FallSpillHours), pdet = if (r$corr) pdet_est else 1)
    sizes[[nm]] <- tibble(Fit = nm, n = nrow(dat), n_down = sum(dat$ReturnedDownstream),
                          n_hatch_closed = sum(dat$Hatchery == 1 & dat$HarvestOpen == 0),
                          mean_pdet = mean(dat$pdet))
    res[[nm]] <- step(nm, function() {
      f <- fit_model(dat, s$use)
      lab <- sprintf("%s | SpillYear >= %d | %s", m, r$yr, if (r$corr) "detection-corrected" else "uncorrected")
      out <- bind_rows(lapply(s$use, function(p) summ(f, p, lab)))
      if (m %in% c("B1", "B2")) out <- bind_rows(out, hatch_contrast(f, lab))
      out
    })
  }
}
print(bind_rows(sizes), n = 30)
out <- bind_rows(res) %>% mutate(across(c(Mean, Lower95, Upper95, OR), ~ round(.x, 3)),
                                 P_gt0 = round(P_gt0, 3), Rhat = round(Rhat, 3))
write_csv(out, file.path(out_dir, paste0("detection_sensitivity_results", label, ".csv")))
write_csv(bind_rows(sizes), file.path(out_dir, paste0("detection_sensitivity_samples", label, ".csv")))
print(out, n = 100, width = 200)
cat("\nDONE\n")
