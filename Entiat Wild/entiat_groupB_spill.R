# Spill hours and volume at Wells Dam for each Group B fish (used by Model 2).
# Spill year Y = fall (Aug-Nov) of Y-1 and spring (Jan-Mar) of Y. A fish gets the spill
# year of its Wells Dam detection (analysis_fish_with_harvest_R.csv) or, if it is not in
# that file, ReturnYear + 1 (ReturnYear is the calendar year of the fall anchor).
# Fish with no spill data for the full spill year get NA (return year 2025: spring 2026).
# Hourly data: step 0 corrected USACE file to 2024-12-31, then WellsSpill2024-2025.csv (USACE, station WEL)
# (its single 2026-01-01 00:00 record is dropped so spring 2026 is missing, not zero).
# Run from "Entiat Wild/".
add_groupB_spill <- function(group_b) {
  hourly <- function(f) read_csv(f, show_col_types = FALSE, col_types = cols(.default = "c")) %>%
    transmute(date = as.Date(substr(DateTime, 1, 10)), spill = as.numeric(`SPILL (KCFS)`),
              flow = as.numeric(`TOTAL FLOW (KCFS)`), tw = as.numeric(`TW ELEV (FT)`)) %>%
    filter(is.na(tw) | tw < 750)   # drops records with shifted columns
  h <- bind_rows(hourly("../revised_analysis/data/merged_spill_corrected.csv.gz") %>% filter(date < as.Date("2025-01-01")),
                 hourly("../WellsSpill2024-2025.csv") %>% filter(date >= as.Date("2025-01-01"),
                                                           date < as.Date("2026-01-01"))) %>%
    mutate(yr = year(date), mo = month(date))
  metrics <- function(months, prefix, add) h %>% filter(mo %in% months) %>% group_by(SpillYear = yr + add) %>%
    summarise("{prefix}SpillHours" := sum(spill > 0, na.rm = TRUE),
              "{prefix}TotalSpill" := sum(spill, na.rm = TRUE), .groups = "drop")
  by_year <- inner_join(metrics(8:11, "Fall", 1), metrics(1:3, "Spring", 0), by = "SpillYear")
  wells <- read_csv("../analysis_fish_with_harvest_R.csv", show_col_types = FALSE) %>%
    distinct(TagCode, .keep_all = TRUE) %>% select(TagCode, WellsSpillYear = SpillYear)
  group_b %>% left_join(wells, by = "TagCode") %>%
    mutate(SpillYear = coalesce(WellsSpillYear, ReturnYear + 1)) %>% select(-WellsSpillYear) %>%
    left_join(by_year, by = "SpillYear")
}
