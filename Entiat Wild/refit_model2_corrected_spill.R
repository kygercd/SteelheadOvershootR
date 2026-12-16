# Refit Model 2 only, with corrected spill (entiat_groupB_spill.R), and update the saved
# model file, Group B data and results table. Models 1 and 1b do not use spill and are
# left as fitted. Same code as Model 2 in entiat_return_bayesian_analysis.R.
suppressMessages({library(tidyverse); library(lubridate); library(brms)})
setwd(file.path(Sys.getenv("OVERSHOOT_ROOT", "."), "Entiat Wild"))
load("entiat_bayesian_models.RData")
source("entiat_groupB_spill.R")
group_b_df <- add_groupB_spill(filter(fish_AB, group == "B"))
write_csv(group_b_df, "entiat_analysis_groupB.csv")
group_b_spill <- group_b_df %>% filter(!is.na(FallSpillHours), !is.na(SpringSpillHours)) %>%
  mutate(ReturnYearFactor = factor(ReturnYear), across(c(FallSpillHours, FallTotalSpill, SpringSpillHours, SpringTotalSpill),
                                                       ~ scale(.x)[, 1], .names = "{.col}_z"))
print(count(group_b_spill, ReturnYear, SpillYear, FallSpillHours, SpringSpillHours), n = 40)
fit_model2 <- brm(EntiatDetected ~ SpringSpillHours_z + FallSpillHours_z + harvest_open + (1 | ReturnYearFactor),
  data = group_b_spill, family = bernoulli(link = "logit"),
  prior = c(prior(normal(0, 2), class = "Intercept"), prior(normal(0, 1), class = "b"), prior(normal(0, 1), class = "sd")),
  iter = 4500, warmup = 1500, chains = 4, cores = 2, seed = 42, control = list(adapt_delta = 0.95), silent = 2, refresh = 0)
print(summary(fit_model2))
post <- as_draws_df(fit_model2)
for (v in c("SpringSpillHours_z", "FallSpillHours_z", "harvest_open")) {
  x <- post[[paste0("b_", v)]]; h <- bayestestR::hdi(x, ci = 0.95); q <- quantile(x, c(.025, .975))
  i <- which(results_summary$Model == "Model2_GroupB_Spill" & results_summary$Parameter == v); stopifnot(length(i) == 1)
  results_summary[i, c("Beta_Mean", "Beta_SD", "HDI_Lower", "HDI_Upper", "OR", "P_positive", "P_negative")] <-
    as.list(c(mean(x), sd(x), h$CI_low, h$CI_high, exp(mean(x)), mean(x > 0), mean(x < 0)))
  cat(sprintf("%s: %.3f (95%% CI %.3f, %.3f) OR %.2f (%.2f, %.2f) P>0 %.3f\n", v, mean(x), q[1], q[2], exp(mean(x)), exp(q[1]), exp(q[2]), mean(x > 0)))
}
cat("n =", nrow(group_b_spill), " max Rhat", max(rhat(fit_model2), na.rm = TRUE), " divergent",
    sum(subset(nuts_params(fit_model2), Parameter == "divergent__")$Value), "\n")
write_csv(results_summary, "entiat_return_bayesian_results.csv")
save(fit_model1, fit_model1b, fit_model2, fish_AB, group_b_spill, year_summary_m1, results_summary, file = "entiat_bayesian_models.RData")
