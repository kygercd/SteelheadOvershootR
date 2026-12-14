# Step 8. Detection efficiency of the downstream arrays that define "returned
# downstream" (agency review, manuscript lines 399-400).
#
# Estimates (spill year = Jun Y-1 to May Y, as in the analysis):
#   p_RRJ  Rocky Reach juvenile bypass, adult downstream passage. Known-passage fish:
#          Wenatchee-release adults with an above-Rocky-Reach contact (RRF or WEA)
#          later detected in the Wenatchee basin within 365 days. p = share with an
#          RRJ detection in between.
#   p_LWE  Lower Wenatchee array: adults detected at an upstream Wenatchee site within
#          365 days after a PRA/RIA/RRF/WEA ladder detection; share with an LWE
#          detection in the preceding 365 days.
#   p_ENL  Lower Entiat array: same, for upstream Entiat sites.
#   bench  Natal-subbasin detection of non-overshoot fish (step 5,
#          overshoot_comparison_by_fish.csv): P(detected in natal subbasin | passed
#          PRA/RIA). Includes in-basin harvest and mortality, so it understates detection.
#   pdet   P(detected below Wells | fell back and went home).
#          Wenatchee fish: 1 - (1 - p_RRJ)(1 - bench);  Entiat fish: bench.
#          Ignores detections at other below-Wells sites (PRA, lower river), so it is a
#          conservative (low) estimate and the correction it implies is an upper bound.
#          Wild bench is pooled across populations. From 2010, any year x group with
#          n < 10 uses the pooled 2010-2024 rate of that group; before 2010 raw rates
#          are kept (0 where the array did not yet detect adults).
#
# Inputs : data/raw/revised/overshoot_steel_interrogation_summary.csv.gz,
#          revised_analysis/results/overshoot_comparison_by_fish.csv (step 5),
#          analysis data set (argument 1; default revised_analysis/data/analysis_fish_corrected.csv)
# Outputs: revised_analysis/results/downstream_array_coverage.csv,
#          downstream_gate_efficiency.csv, downstream_pdet_by_fish.csv (input to step 9),
#          downstream_detection_summary.txt
# Run from the repository root.
suppressMessages({library(readr); library(dplyr); library(tidyr); library(lubridate)})
source("revised_analysis/R/sites.R")
options(width = 250)
args <- commandArgs(trailingOnly = TRUE)
analysis_csv <- if (length(args) >= 1) args[1] else "revised_analysis/data/analysis_fish_corrected.csv"
out_dir <- "revised_analysis/results"; dir.create(out_dir, showWarnings = FALSE)
lines_out <- character()
say <- function(...) { s <- paste0(...); cat(s, "\n"); lines_out <<- c(lines_out, s) }
show <- function(x) { s <- capture.output(print(as.data.frame(x), row.names = FALSE)); cat(s, sep = "\n"); lines_out <<- c(lines_out, s) }

COVER_SITES <- c("WEA", "WEJ", "RRF", "RRJ", "RIA", "PRA", "ENL", "ENM", "ENA", "MAD",
                 "LWE", "TUF", "CHL", "NAL", "ICL", "PES")
spill_year <- function(t) year(t) + as.integer(month(t) >= 6)
d365 <- days(365)

d <- read_ptagis_summary("data/raw/revised/overshoot_steel_interrogation_summary.csv.gz") %>%
  mutate(rel = mdy(`Release Date`, tz = "UTC")) %>%
  filter(tf > rel + days(270)) %>%                       # adult detections only
  transmute(Tag, sc, rc, t_first = tf, t_last = tl)

# one row per (tag, site, time), using both first and last times
long_times <- function(df) {
  bind_rows(transmute(df, Tag, sc, t = t_first), transmute(df, Tag, sc, t = t_last))
}

# ------------------------------------------------------- array coverage ------
cov <- d %>% filter(sc %in% COVER_SITES) %>% mutate(Year = year(t_first)) %>%
  filter(Year >= 2004, Year <= 2025) %>%
  group_by(Year, sc) %>% summarise(n = n_distinct(Tag), .groups = "drop") %>%
  mutate(sc = factor(sc, levels = COVER_SITES)) %>%
  pivot_wider(names_from = sc, values_from = n, values_fill = 0, names_expand = TRUE) %>%
  arrange(Year)
write_csv(cov, file.path(out_dir, "downstream_array_coverage.csv"))
say("Unique adult steelhead detected per site and calendar year (first detection at site):")
show(cov)

# -------------------------------------------------------------- p_RRJ ------
wen <- d %>% filter(rc %in% WEN_REL)
up <- wen %>% filter(sc %in% c("RRF", "WEA")) %>% group_by(Tag) %>%
  summarise(t_up = min(t_first), .groups = "drop")
lt <- long_times(wen) %>% inner_join(up, by = "Tag") %>% filter(t > t_up)
t_wen <- lt %>% filter(sc %in% WEN_SITES) %>% group_by(Tag) %>%
  summarise(t_wen = min(t), .groups = "drop")
k <- inner_join(up, t_wen, by = "Tag")
rrj_hit <- lt %>% filter(sc == "RRJ") %>% select(Tag, t) %>% inner_join(k, by = "Tag") %>%
  filter(t > t_up, t < t_wen) %>% distinct(Tag) %>% pull(Tag)
g_rrj <- k %>% mutate(RRJ = as.integer(Tag %in% rrj_hit), SpillYear = spill_year(t_up)) %>%
  filter(t_wen - t_up < d365) %>%
  group_by(SpillYear) %>% summarise(rrj_k = sum(RRJ), rrj_n = n(), .groups = "drop")

# -------------------------------------------------------- p_LWE, p_ENL -----
# adults only: the upstream tributary detection must follow a mainstem adult-ladder
# detection by < 365 days (excludes juveniles detected at tributary arrays)
ladder <- long_times(filter(d, sc %in% c("PRA", "RIA", "RRF", "WEA"))) %>%
  transmute(Tag, t_lad = t)
gate_eff <- function(sites, gate, name) {
  x <- d %>% filter(sc %in% sites)
  upst <- long_times(filter(x, sc != gate)) %>%
    inner_join(ladder, by = "Tag", relationship = "many-to-many") %>%
    filter(t > t_lad, t - t_lad < d365) %>%
    group_by(Tag) %>% summarise(t_upst = min(t), .groups = "drop")
  hit <- long_times(filter(x, sc == gate)) %>% inner_join(upst, by = "Tag") %>%
    filter(t <= t_upst, t > t_upst - d365) %>% distinct(Tag) %>% pull(Tag)
  upst %>% mutate(h = as.integer(Tag %in% hit), SpillYear = spill_year(t_upst)) %>%
    group_by(SpillYear) %>%
    summarise(!!paste0(name, "_k") := sum(h), !!paste0(name, "_n") := n(), .groups = "drop")
}
g_lwe <- gate_eff(setdiff(WEN_SITES, c("LWB", "LWN")), "LWE", "lwe")   # LWB/LWN: LWE sub-arrays
g_enl <- gate_eff(ENT_SITES, "ENL", "enl")

# ------------------------------------------------------ natal benchmark ----
bench <- read_csv(file.path(out_dir, "overshoot_comparison_by_fish.csv"), show_col_types = FALSE) %>%
  filter(Group == "No overshoot", !(Origin == "Hatchery" & Population == "Entiat")) %>%
  mutate(grp = if_else(Origin == "Hatchery", "WenH", "Wild")) %>%
  group_by(SpillYear, grp) %>% summarise(k = sum(Natal), n = n(), .groups = "drop") %>%
  pivot_wider(names_from = grp, values_from = c(k, n), names_glue = "bench_{grp}_{.value}")

eff <- tibble(SpillYear = 2005:2024) %>%
  left_join(g_rrj, by = "SpillYear") %>% left_join(g_lwe, by = "SpillYear") %>%
  left_join(g_enl, by = "SpillYear") %>% left_join(bench, by = "SpillYear") %>%
  mutate(across(-SpillYear, ~ as.integer(coalesce(.x, 0L))))
groups <- c("rrj", "lwe", "enl", "bench_WenH", "bench_Wild")
for (g in groups) {
  kk <- eff[[paste0(g, "_k")]]; nn <- eff[[paste0(g, "_n")]]
  eff[[paste0("p_", g)]] <- round(ifelse(nn == 0, NA_real_, kk / nn), 3)
}
late <- eff %>% filter(SpillYear >= 2010)
pooled <- function(g) sum(late[[paste0(g, "_k")]]) / sum(late[[paste0(g, "_n")]])
for (g in c("rrj", "bench_WenH", "bench_Wild")) {
  keep <- eff[[paste0(g, "_n")]] >= 10 | eff$SpillYear < 2010
  use <- ifelse(keep, eff[[paste0("p_", g)]], pooled(g))
  eff[[paste0("use_", g)]] <- round(coalesce(use, 0), 3)
}
eff <- eff %>% mutate(pdet_WenH = round(1 - (1 - use_rrj) * (1 - use_bench_WenH), 3),
                      pdet_WenW = round(1 - (1 - use_rrj) * (1 - use_bench_Wild), 3),
                      pdet_EntW = use_bench_Wild)
write_csv(eff, file.path(out_dir, "downstream_gate_efficiency.csv"), na = "")
say("\nGate efficiency and benchmark by spill year (k/n -> p); pdet = P(detected below Wells | fell back and went home):")
show(eff %>% select(SpillYear, rrj_k, rrj_n, p_rrj, lwe_n, p_lwe, enl_n, p_enl,
                    bench_WenH_n, p_bench_WenH, bench_Wild_n, p_bench_Wild,
                    pdet_WenH, pdet_WenW, pdet_EntW))
say(sprintf("\nPooled 2010-2024 used where n < 10 from 2010: RRJ %.3f, WenH bench %.3f, wild bench %.3f",
            pooled("rrj"), pooled("bench_WenH"), pooled("bench_Wild")))

# --------------------------------------------------- per analysis fish -----
a <- read_csv(analysis_csv, show_col_types = FALSE) %>%
  mutate(grp = case_when(`Rear Type Code` == "H" ~ "WenH",
                         grepl("Entiat", Basin, ignore.case = TRUE) ~ "EntW", TRUE ~ "WenW")) %>%
  left_join(eff %>% select(SpillYear, WenH = pdet_WenH, WenW = pdet_WenW, EntW = pdet_EntW) %>%
              pivot_longer(-SpillYear, names_to = "grp", values_to = "pdet"),
            by = c("SpillYear", "grp"))
stopifnot(!anyNA(a$pdet))
write_csv(a %>% select(TagCode, SpillYear, grp, pdet), file.path(out_dir, "downstream_pdet_by_fish.csv"))
say("\nAnalysis fish by detection group:"); show(count(a, grp))
s <- a %>% group_by(SpillYear, grp) %>%
  summarise(n = n(), down = mean(ReturnedDownstream), pdet = first(pdet), .groups = "drop") %>%
  mutate(down_corrected_max = round(pmin(down / pdet, 1), 3), down = round(down, 3))
say("\nObserved downstream rate and the rate implied if every missed fish were a fallback fish that went home (observed / pdet):")
show(s)
writeLines(lines_out, file.path(out_dir, "downstream_detection_summary.txt"))
