# Build all_overshoot_fish_2001_2025.csv: one row per Wenatchee/Entiat steelhead
# detected at Wells Dam, with first Wells detection, last detection anywhere, and
# a preliminary fate (Downstream / At Wells / Above).
# R port of the fish-processing step of full_analysis_2000_2024.py (January 2026).
#
# Inputs : data/raw/original/SteelheadOvershoots2000-2025.csv.gz  (PTAGIS export:
#            Release Site Name, Release Site Subbasin Name, Tag Code,
#            Event Date Time Value, Event Site Name)
#          data/raw/original/Sites.csv  (site -> zone lookup)
# Output : all_overshoot_fish_2001_2025.csv (repository root)
# Note   : the analysis scripts reclassify fate from LastDetectionSite using
#          site_classifications.csv, so the Fate column here is preliminary.
#          The original PTAGIS query omitted Chiwawa River releases; see
#          revised_analysis/ for the corrected fish list.
# Run from the repository root.
suppressMessages({library(readr); library(dplyr); library(lubridate)})

raw <- "data/raw/original"
fish <- read_csv(file.path(raw, "SteelheadOvershoots2000-2025.csv.gz"), show_col_types = FALSE,
                 col_types = cols(.default = col_character()))
names(fish) <- c("ReleaseSite", "Subbasin", "TagCode", "EventDateTime", "EventSite")
fish <- mutate(fish, EventDateTime = mdy_hm(EventDateTime))

# ---- site zones ---------------------------------------------------------------
sites <- read_csv(file.path(raw, "Sites.csv"), show_col_types = FALSE)
site_zone <- setNames(sites$Zone, sites$`Site Name`)
additional <- c(
  "ENTIAR - Entiat River" = "Below",
  "NASONC - Nason Creek (tributary to Wenatchee River)" = "Below",
  "TUM - Tumwater Dam, Wenatchee River" = "Below",
  "WENA4T - Lower Wenatchee trap, 2.8km below Mission Creek" = "Below",
  "WENATR - Wenatchee River" = "Below",
  "WENA3T - Upper Wenatchee trap, 4km above Chiwawa River" = "Below",
  "WELFBY - WEL - Release into the Forebay within 0.5 km upstream of Dam" = "Wells Dam",
  "CHEL - Chelan PUD Hatchery" = "Below",
  "EBNK - East Bank Hatchery" = "Below",
  "CHJO - Chief Joseph Hatchery" = "Above",
  "MADRVR - Mad River (Entiat River watershed)" = "Below",
  "WELLD1 - WEL - Release into the East Adult Fish Ladder" = "Wells Dam",
  "WELLD2 - WEL - Release into the West Adult Fish Ladder" = "Wells Dam",
  "RIS - Rock Island Dam" = "Below",
  "TWISPW - Twisp River Weir (WDFW)" = "Above",
  "CHIP - Chiwawa Rearing Pond" = "Below",
  "COLR8 - Columbia River - Chelan Falls, WA to Grand Coulee Dam (km 809-960)" = "Above",
  "ENTRTP - Entiat River Rotary Screw Trap" = "Below",
  "WEL - Wells Dam" = "Wells Dam",
  "JDALD1 - JDA - Release into south fish ladder" = "Below",
  "JDALD2 - JDA - Release into north fish ladder" = "Below",
  "PRDLD1 - PRD - Release into the Left Bank (facing downstream) Adult Fish Ladder" = "Below",
  "PRDTAL - PRD - Release into the Tailrace within 0.5 km downstream of Dam" = "Below",
  "BADGEI - Badger Island, Columbia River" = "Below")
site_zone[names(additional)] <- additional
for (s in setdiff(unique(fish$EventSite), names(site_zone))) {
  site_zone[s] <-
    if (grepl("Wells", s, fixed = TRUE) || grepl("^(WEL|WEA|WEJ)", s)) "Wells Dam"
    else if (any(sapply(c("Methow", "Okanogan", "TWR", "LMR", "MRC", "OMK", "ZSL", "Twisp",
                          "CHJO", "MWF", "FST"), grepl, x = s, fixed = TRUE))) "Above"
    else "Below"
}
wells_sites <- c("WEA - Wells Dam, DCPUD Adult Ladders", "WEJ - Wells Dam Bypass Bay Sample")

# ---- one row per fish detected at Wells ---------------------------------------
out <- fish %>%
  arrange(TagCode, EventDateTime) %>%
  group_by(TagCode) %>%
  filter(any(EventSite %in% wells_sites)) %>%
  summarise(Subbasin = first(Subbasin), ReleaseSite = first(ReleaseSite),
            FirstWellsDate = min(EventDateTime[EventSite %in% wells_sites]),
            LastDetectionDate = last(EventDateTime), LastDetectionSite = last(EventSite),
            .groups = "drop") %>%
  mutate(Zone = unname(site_zone[LastDetectionSite]),
         Fate = case_when(Zone == "Wells Dam" ~ "At Wells", Zone == "Above" ~ "Above",
                          TRUE ~ "Downstream"),
         Basin = ifelse(grepl("Entiat", Subbasin), "Entiat", "Wenatchee"),
         # June 1 cutoff: fish first at Wells Jun-Dec of year Y -> SpillYear Y + 1
         SpillYear = year(FirstWellsDate) + (month(FirstWellsDate) >= 6)) %>%
  filter(SpillYear >= 2001, SpillYear <= 2025) %>%
  select(TagCode, Subbasin, ReleaseSite, FirstWellsDate, LastDetectionDate,
         LastDetectionSite, Fate, Basin, SpillYear) %>%
  mutate(across(c(FirstWellsDate, LastDetectionDate), ~ format(.x, "%Y-%m-%d %H:%M:%S")))

write_csv(out, "all_overshoot_fish_2001_2025.csv")
cat(sprintf("Saved all_overshoot_fish_2001_2025.csv: %d fish\n", nrow(out)))
print(table(out$Fate))
