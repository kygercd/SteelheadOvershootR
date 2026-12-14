# Step 5. (1) Timing of fallback: first detection below Wells Dam for fish that
# returned downstream; (2) natal return of Wells overshoot vs. non-overshoot
# steelhead.
#
# The Interrogation Summary holds the FIRST and LAST detection at each site
# across all years; detections in between are not available. A site whose first
# time precedes the Wells date but whose last time follows it may hide an earlier
# post-Wells detection; such fish are flagged ("hidden"). Recaptures and recoveries
# for the fish added in step 1 come from their Complete Tag Histories.
#
# Inputs : data/raw/revised/overshoot_steel_interrogation_summary.csv.gz,
#          data/raw/revised/cth_new_tags_412.csv.gz,
#          analysis data set (argument 1; default revised_analysis/data/analysis_fish_corrected.csv)
# Outputs: revised_analysis/results/fallback_timing_by_fish.csv,
#          overshoot_comparison_by_fish.csv, overshoot_comparison_natal_rates.csv,
#          fallback_timing_and_overshoot_comparison_summary.txt
# Run from the repository root.
suppressMessages({library(readr); library(dplyr); library(tidyr); library(lubridate)})
source("revised_analysis/R/sites.R")
options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
analysis_csv <- if (length(args) >= 1) args[1] else "revised_analysis/data/analysis_fish_corrected.csv"
out_dir <- "revised_analysis/results"; dir.create(out_dir, showWarnings = FALSE)
lines_out <- character()
say <- function(...) { s <- paste0(...); cat(s, "\n"); lines_out <<- c(lines_out, s) }
show <- function(x) { s <- capture.output(print(x, row.names = FALSE)); cat(s, sep = "\n"); lines_out <<- c(lines_out, s) }

wilson <- function(k, n, z = 1.96) {
  p <- k / n; den <- 1 + z^2 / n; c <- (p + z^2 / (2 * n)) / den
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  cbind(c - h, c + h)
}
rate_table <- function(df, by, outcome) {
  df %>% group_by(across(all_of(by))) %>%
    summarise(k = sum(.data[[outcome]]), n = n(), .groups = "drop") %>%
    mutate(pct = 100 * k / n, lo95 = 100 * wilson(k, n)[, 1], hi95 = 100 * wilson(k, n)[, 2]) %>%
    mutate(across(c(pct, lo95, hi95), ~ round(.x, 1)))
}

d <- read_ptagis_summary("data/raw/revised/overshoot_steel_interrogation_summary.csv.gz") %>%
  transmute(Tag, sc, rc, t_first = tf, t_last = tl, rel = mdy(`Release Date`, tz = "UTC"),
            RearType = `Rear Type Code`,
            zone = case_when(sc == "WEA" ~ "Wells", sc == "WEJ" ~ "WellsRoute",
                             sc %in% ABOVE_WELLS ~ "Above", sc %in% ENT_SITES ~ "EntiatBasin",
                             sc %in% WEN_SITES ~ "WenatcheeBasin", TRUE ~ "BelowMainstem"))

# ============================================= PART 1: FALLBACK TIMING =========
a <- read_csv(analysis_csv, show_col_types = FALSE)
down <- a %>% filter(ReturnedDownstream == 1) %>%
  transmute(TagCode, FirstWells = force_tz(as_datetime(FirstWellsDate), "UTC"), Basin,
            Origin = recode(`Rear Type Code`, H = "Hatchery", W = "Wild"), Harvest_Status, SpillYear)

ev <- d %>% filter(Tag %in% down$TagCode, zone %in% c("WellsRoute", "BelowMainstem", "EntiatBasin", "WenatcheeBasin")) %>%
  inner_join(down, by = c("Tag" = "TagCode")) %>%
  mutate(t = case_when(t_first > FirstWells ~ t_first, t_last > FirstWells ~ t_last),
         hidden = !(t_first > FirstWells) & t_last > FirstWells) %>%
  filter(!is.na(t)) %>% transmute(Tag, site = sc, zone, t, hidden)
WEN_REL_SITES <- c("TUM", "TUMFBY", "DRY", "DRYFBY", "WENATR", "WENATT", "WENA4T", "CHIWAR")
cth <- read_ptagis_cth("data/raw/revised/cth_new_tags_412.csv.gz") %>%
  filter(`Event Type` %in% c("Recapture", "Recovery", "Passive Recapture")) %>%
  transmute(Tag, site = code, t = d + hours(12)) %>%
  inner_join(down, by = c("Tag" = "TagCode")) %>%
  filter(t > FirstWells, !startsWith(site, "WEL"), site != "CHJO") %>%
  transmute(Tag, site, zone = case_when(site %in% WEN_REL_SITES ~ "WenatcheeBasin",
                                        site == "TILLIC" ~ "EntiatBasin", TRUE ~ "BelowMainstem"),
            t, hidden = FALSE)
first <- bind_rows(ev, cth) %>% group_by(Tag) %>% slice_min(t, n = 1, with_ties = FALSE) %>% ungroup()
fb <- down %>% left_join(first, by = c("TagCode" = "Tag")) %>%
  mutate(hidden = coalesce(hidden, FALSE),
         days = floor(as.numeric(difftime(t, FirstWells, units = "days"))),
         month = month(t), wells_month = month(FirstWells),
         site_group = case_when(is.na(site) ~ "No detection date", site == "WEJ" ~ "Wells bypass (WEJ)",
                                site %in% c("RRJ", "RRF") ~ "Rocky Reach (RRJ/RRF)",
                                zone == "EntiatBasin" ~ "Entiat basin", zone == "WenatcheeBasin" ~ "Wenatchee basin",
                                TRUE ~ "Other below-Wells site"))
write_csv(fb, file.path(out_dir, "fallback_timing_by_fish.csv"), na = "")

say(strrep("=", 78))
say("PART 1. FIRST DETECTION BELOW WELLS DAM AFTER FIRST WELLS DETECTION")
say(sprintf("Fish last detected downstream in the analysis set %s (n = %d)", basename(analysis_csv), nrow(down)))
say(strrep("=", 78))
say(sprintf("Downstream detection time found: %d of %d; flagged as possibly later than true first detection (hidden): %d",
            sum(!is.na(fb$t)), nrow(fb), sum(fb$hidden)))
ord <- c(8:12, 1:7)
month_table <- function(df, label) {
  x <- filter(df, !is.na(month)); cnt <- tabulate(x$month, 12)[ord]
  say(sprintf("\n%s (n = %d)", label, nrow(x)))
  cum <- cumsum(cnt)
  for (i in seq_along(ord))
    say(sprintf("  %s: %4d  (%5.1f%%)  cumulative %5.1f%%", month.abb[ord[i]], cnt[i],
                100 * cnt[i] / nrow(x), 100 * cum[i] / nrow(x)))
}
month_table(fb, "Month of first below-Wells detection, all downstream fish")
month_table(filter(fb, !hidden), "Same, excluding flagged (hidden) fish")
for (g in split(fb, paste(fb$Basin, fb$Origin)))
  if (nrow(g) >= 10) month_table(g, paste(g$Basin[1], g$Origin[1]))
for (g in split(fb, fb$Harvest_Status)) month_table(g, paste("Harvest", g$Harvest_Status[1]))

groups <- c(list(All = fb), split(fb, paste(fb$Basin, fb$Origin)))
say("\nSep-Nov share of first below-Wells detections:")
for (nm in names(groups)) {
  x <- filter(groups[[nm]], !is.na(month)); k <- sum(x$month %in% 9:11); ci <- wilson(k, nrow(x))
  say(sprintf("  %-22s %3d/%3d = %5.1f%% (95%% CI %.1f-%.1f)", nm, k, nrow(x), 100 * k / nrow(x), 100 * ci[1], 100 * ci[2]))
}
say("\nSite group of first below-Wells detection:")
show(as.data.frame(count(fb, Basin, Origin, site_group) %>% pivot_wider(names_from = site_group, values_from = n, values_fill = 0)))
say("\nDays from first Wells detection to first below-Wells detection (median [IQR]):")
for (nm in names(groups)) {
  q <- quantile(groups[[nm]]$days, c(.25, .5, .75), na.rm = TRUE)   # type 7, as in pandas
  say(sprintf("  %-22s %.0f [%.0f-%.0f]", nm, q[2], q[1], q[3]))
}
say("\nFirst detection restricted to nearest dams (WEJ, RRJ, RRF) only - month:")
month_table(filter(fb, site_group %in% c("Wells bypass (WEJ)", "Rocky Reach (RRJ/RRF)")), "Nearest-dam first detections")

# ======================================== PART 2: OVERSHOOT COMPARISON ========
say(paste0("\n", strrep("=", 78)))
say("PART 2. NATAL RETURN OF WELLS OVERSHOOT VS NON-OVERSHOOT STEELHEAD")
say(strrep("=", 78))
coh <- d %>% filter(rc %in% c(ENT_REL, WEN_REL)) %>%
  mutate(Population = ifelse(rc %in% ENT_REL, "Entiat", "Wenatchee"))
# Anchor: first adult passage at Priest Rapids or Rock Island (below both tributaries)
anc <- coh %>% filter(sc %in% c("PRA", "RIA"), t_first > rel + days(270)) %>%
  group_by(Tag) %>% summarise(anchor = min(t_first))
coh <- coh %>% inner_join(anc, by = "Tag") %>%
  mutate(SpillYear = year(anchor) + (month(anchor) >= 6)) %>%
  filter(between(SpillYear, 2005, 2024)) %>%
  mutate(winend = make_datetime(SpillYear, 7, 31, tz = "UTC"))
times_in <- function(tf, tl, lo, hi) {   # earliest of first/last time inside [lo, hi]
  f <- if_else(tf >= lo & tf <= hi, tf, NA); l <- if_else(tl >= lo & tl <= hi, tl, NA)
  pmin(f, l, na.rm = TRUE)
}
coh <- mutate(coh, t_win = times_in(t_first, t_last, anchor, winend))
over_last <- coh %>% filter(zone %in% c("Wells", "WellsRoute", "Above"), !is.na(t_win)) %>%
  group_by(Tag) %>% summarise(t_over = max(t_win))
rrf <- coh %>% filter(sc == "RRF", !is.na(t_win)) %>% group_by(Tag) %>% summarise(t_rrf = min(t_win))
fish <- coh %>% group_by(Tag) %>%
  summarise(Population = first(Population), Origin = first(RearType), anchor = first(anchor),
            SpillYear = first(SpillYear), winend = first(winend)) %>%
  left_join(over_last, by = "Tag") %>% left_join(rrf, by = "Tag") %>%
  mutate(Group = case_when(!is.na(t_over) ~ "Wells overshoot",
                           Population == "Wenatchee" & !is.na(t_rrf) ~ "Rocky Reach overshoot only",
                           TRUE ~ "No overshoot"),
         ref = coalesce(t_over, if_else(Group != "No overshoot", t_rrf, NA), anchor))
# Natal detection after the reference time (last Wells contact / RRF / anchor)
nat <- coh %>% filter((Population == "Entiat" & zone == "EntiatBasin") |
                      (Population == "Wenatchee" & zone == "WenatcheeBasin")) %>%
  inner_join(select(fish, Tag, ref), by = "Tag") %>%
  mutate(t_nat = times_in(t_first, t_last, ref, winend),
         hidden = is.na(t_nat) & t_first < ref & t_last > winend)   # status unknowable
fish <- fish %>%
  left_join(nat %>% group_by(Tag) %>% summarise(t_nat = suppressWarnings(min(t_nat, na.rm = TRUE)),
                                                hidden = any(hidden)) %>%
              mutate(t_nat = if_else(is.finite(t_nat), t_nat, NA)), by = "Tag") %>%
  mutate(hidden = coalesce(hidden, FALSE) & is.na(t_nat), Natal = as.integer(!is.na(t_nat)),
         Origin = recode(Origin, H = "Hatchery", W = "Wild", U = "Unknown")) %>%
  filter(Origin != "Unknown") %>%
  # harvest status by arrival (anchor) calendar year, as in the manuscript
  mutate(Harvest = ifelse(between(year(anchor), 2016, 2023), "Closed", "Open"),
         WellsOS = as.integer(Group == "Wells overshoot"))
write_csv(fish, file.path(out_dir, "overshoot_comparison_by_fish.csv"), na = "")

say(sprintf("Cohort: adults first detected at PRA/RIA, spill years 2005-2024, natal release sites only: n = %s",
            format(nrow(fish), big.mark = ",")))
say(sprintf("Flagged hidden (natal detection status unknowable): %d", sum(fish$hidden)))
say("\nWells overshoot rate by population and origin:")
show(as.data.frame(rate_table(fish, c("Population", "Origin"), "WellsOS")))
say("\nNatal-subbasin detection by population, origin and overshoot group:")
t2 <- rate_table(fish, c("Population", "Origin", "Group"), "Natal")
show(as.data.frame(t2)); write_csv(t2, file.path(out_dir, "overshoot_comparison_natal_rates.csv"))
say("\nSame, excluding flagged (hidden) fish:")
show(as.data.frame(rate_table(filter(fish, !hidden), c("Population", "Origin", "Group"), "Natal")))
say("\nNatal-subbasin detection by harvest status (by origin and group):")
show(as.data.frame(rate_table(fish, c("Origin", "Group", "Harvest"), "Natal")))
say("\nMin et al. (2025) natal detection, non-overshoot natural-origin: Entiat 0.95, Wenatchee 0.98")
writeLines(lines_out, file.path(out_dir, "fallback_timing_and_overshoot_comparison_summary.txt"))
