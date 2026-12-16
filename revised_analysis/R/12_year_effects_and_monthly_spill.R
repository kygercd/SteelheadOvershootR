###############################################################################
# 12_year_effects_and_monthly_spill.R
#
# 1. Figure: estimated year intercepts by spill year and against each of the six
#    spill metrics (WDFW line 316). The intercepts are from the model with harvest
#    exposure but no spill term, so any spill pattern among years is still in them.
# 2. Table: spill at Wells Dam by month for the fall (August-November) and spring
#    (January-March) windows (WDFW lines 251-254).
#
# Run after step 10.
# Usage: Rscript revised_analysis/R/12_year_effects_and_monthly_spill.R
###############################################################################
suppressMessages({library(tidyverse); library(patchwork)})
setwd(Sys.getenv("OVERSHOOT_ROOT", "."))
out_dir <- "revised_analysis/results"

yr <- read_csv(file.path(out_dir, "spill_metrics_by_year_manuscript.csv"), show_col_types = FALSE)

# --------------------------------------------------------- monthly table ------
spill <- read_csv("revised_analysis/data/merged_spill_corrected.csv.gz", show_col_types = FALSE,
                  col_types = cols(.default = col_guess(), DateTime = col_character()),
                  col_select = c(DateTime, `SPILL (KCFS)`)) %>%
  transmute(date = as.Date(substr(DateTime, 1, 10)), spill = `SPILL (KCFS)`) %>%
  mutate(mo = as.integer(format(date, "%m")),
         SpillYear = as.integer(format(date, "%Y")) + (mo >= 6)) %>%
  filter(SpillYear %in% yr$SpillYear, mo %in% c(8:11, 1:3))
by_year <- spill %>% group_by(SpillYear, mo) %>%
  summarise(Hours = sum(spill > 0, na.rm = TRUE), Days = n_distinct(date[which(spill > 0)]),
            Volume = sum(spill, na.rm = TRUE), .groups = "drop") %>%
  mutate(Window = ifelse(mo %in% 8:11, "Fall", "Spring"))
chk <- by_year %>% group_by(SpillYear, Window) %>% summarise(across(Hours:Volume, sum), .groups = "drop") %>%
  pivot_wider(names_from = Window, values_from = Hours:Volume) %>% left_join(yr, by = "SpillYear")
stopifnot(nrow(by_year) == 140, all(chk$Hours_Fall == chk$FallHours), all(chk$Days_Fall == chk$FallDays),
          all(chk$Hours_Spring == chk$SpringHours), all(chk$Days_Spring == chk$SpringDays),
          all(abs(chk$Volume_Fall - chk$FallVolume) < 1e-6), all(abs(chk$Volume_Spring - chk$SpringVolume) < 1e-6))
monthly <- by_year %>% group_by(mo, Window) %>%
  summarise(YearsWithSpill = sum(Hours > 0),
            across(Hours:Volume, list(mean = mean, min = min, max = max)), .groups = "drop") %>%
  group_by(Window) %>% mutate(PctWindowVolume = 100 * Volume_mean / sum(Volume_mean)) %>% ungroup() %>%
  arrange((mo - 8) %% 12) %>% mutate(Month = month.name[mo], .before = 1)
write_csv(mutate(monthly, across(where(is.double), ~ round(.x, 2))), file.path(out_dir, "spill_by_month.csv"))
print(monthly, width = 200)

# ---------------------------------------------------------------- figure ------
d <- read_csv(file.path(out_dir, "manuscript_year_intercepts.csv"), show_col_types = FALSE) %>%
  filter(Model == "C No spill") %>% left_join(yr, by = "SpillYear") %>%
  mutate(Detection = ifelse(SpillYear <= 2009, "2005–2009 (limited downstream detection)", "2010–2024"))
stopifnot(nrow(d) == 20)

blue <- "#3B73A8"
shapes <- scale_shape_manual(values = c("2005–2009 (limited downstream detection)" = 21, "2010–2024" = 19), name = "Spill years")
th <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "grey93", linewidth = 0.3),
        plot.title = element_text(face = "bold", size = 9), plot.margin = margin(4, 8, 4, 4), legend.position = "bottom")
points <- function() list(
  geom_hline(yintercept = 0, color = "grey45", linewidth = 0.35),
  geom_linerange(aes(ymin = Q2.5, ymax = Q97.5), color = blue, alpha = 0.35, linewidth = 0.5),
  geom_point(aes(shape = Detection), color = blue, fill = "white", size = 2, stroke = 0.8), shapes, th)

pA <- ggplot(d, aes(SpillYear, Estimate)) + points() +
  scale_x_continuous(breaks = 2005:2024, expand = expansion(add = 0.6)) +
  labs(title = "A. Year intercepts", x = "Spill year", y = "Year intercept (log-odds)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank())
panel <- function(v, title, xlab, left) ggplot(d, aes(.data[[v]], Estimate)) + points() +
  scale_x_continuous(labels = scales::comma, breaks = scales::breaks_extended(4), expand = expansion(mult = 0.07)) +
  labs(title = title, x = xlab, y = if (left) "Year intercept (log-odds)" else NULL)
ps <- list(panel("FallHours", "B. Fall hours", "Hours", TRUE), panel("FallDays", "C. Fall days", "Days", FALSE),
           panel("FallVolume", "D. Fall volume", "kcfs-hours", FALSE),
           panel("SpringHours", "E. Spring hours", "Hours", TRUE), panel("SpringDays", "F. Spring days", "Days", FALSE),
           panel("SpringVolume", "G. Spring volume", "kcfs-hours", FALSE))
fig <- pA / wrap_plots(ps, ncol = 3) + plot_layout(heights = c(1, 2.3), guides = "collect") &
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "year_effects_vs_spill.png"), fig, width = 6.5, height = 6.6, dpi = 300, bg = "white")
