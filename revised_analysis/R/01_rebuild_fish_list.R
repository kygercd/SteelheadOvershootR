# Step 1. Rebuild the Wells overshoot fish list, adding natal-release fish the
# original PTAGIS query missed (mostly Chiwawa River releases).
#
# Original rows of all_overshoot_fish_2001_2025.csv are kept unchanged. New fish
# are derived from the PTAGIS Interrogation Summary report, after checking that the
# same derivation reproduces the original rows.
#
# Inputs : data/raw/revised/overshoot_steel_interrogation_summary.csv.gz
#            (PTAGIS Advanced Reporting "Overshoot Steel Interrogation Summary":
#             steelhead, release subbasin Wenatchee or Upper Columbia-Entiat,
#             observations 2004-06-01 to 2025-12-31; one row per tag x site with
#             first and last detection times)
#          all_overshoot_fish_2001_2025.csv, SteelheadOvershootCensoredTags.csv,
#          OvershootRearType.csv, site_classifications.csv  (repository root)
# Outputs: revised_analysis/data/all_overshoot_fish_rebuilt.csv,
#          OvershootRearType_corrected.csv, site_classifications_rebuilt.csv,
#          new_fish_censor_review_candidates.csv, rebuild_log.txt
# Run from the repository root.
suppressMessages({library(readr); library(dplyr); library(lubridate); library(tidyr)})
source("revised_analysis/R/sites.R")
out_dir <- "revised_analysis/data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
log <- character()
say <- function(...) { s <- paste0(...); cat(s, "\n"); log <<- c(log, s) }
show <- function(x) { s <- capture.output(print(x)); cat(s, sep = "\n"); log <<- c(log, s) }

d <- read_ptagis_summary("data/raw/revised/overshoot_steel_interrogation_summary.csv.gz") %>%
  filter(rc %in% c(ENT_REL, WEN_REL))

wea <- d %>% filter(sc == "WEA")
last <- d %>% group_by(Tag) %>% slice_max(tl, n = 1, with_ties = FALSE) %>% ungroup()
q <- wea %>%
  transmute(TagCode = Tag,
            Subbasin = ifelse(rc %in% ENT_REL, "Upper Columbia-Entiat", "Wenatchee"),
            ReleaseSite = `Release Site`, FirstWellsDate = tf,
            WEA_LastGroup = toupper(`Last Antenna Group`), RearType = `Rear Type Code`) %>%
  left_join(last %>% select(TagCode = Tag, LastDetectionDate = tl, LastDetectionSite = Site,
                            LastSiteCode = sc), by = "TagCode") %>%
  mutate(Fate = case_when(LastSiteCode == "WEA" ~ "At Wells",
                          LastSiteCode %in% ABOVE_WELLS ~ "Above", TRUE ~ "Downstream"),
         Basin = ifelse(Subbasin == "Wenatchee", "Wenatchee", "Entiat"),
         SpillYear = year(FirstWellsDate) + (month(FirstWellsDate) >= 6))

# ---- validate against the original fish list ----------------------------------
orig <- read_csv("all_overshoot_fish_2001_2025.csv", show_col_types = FALSE,
                 col_types = cols(.default = col_character(), SpillYear = col_integer()))
m <- inner_join(orig, q, by = "TagCode", suffix = c("", "_new"))
say("Original fish-list tags: ", nrow(orig), "; found in report: ", nrow(m))
say("FirstWellsDate match (<=1 min): ",
    sum(abs(as.numeric(difftime(ymd_hms(m$FirstWellsDate), m$FirstWellsDate_new, units = "mins"))) <= 1),
    " of ", nrow(m))
say("SpillYear match: ", sum(m$SpillYear == m$SpillYear_new), " of ", nrow(m))
say("LastDetectionSite match: ", sum(m$LastDetectionSite == m$LastDetectionSite_new), " of ", nrow(m),
    " (the report has detections only; recaptures/recoveries are added in step 2)")
say("Fate match (original Fate field): ", sum(m$Fate == m$Fate_new), " of ", nrow(m))

# ---- candidates for censoring among new fish ----------------------------------
# Last detected at Wells, but not on the top-of-ladder antennas (Pool 68)
cens <- read_csv("SteelheadOvershootCensoredTags.csv", col_names = "TagCode",
                 show_col_types = FALSE)$TagCode
q <- mutate(q, rule_censor = LastSiteCode == "WEA" & !grepl("POOL 68", WEA_LastGroup))
new <- filter(q, !TagCode %in% orig$TagCode)
say("\nNew natal-release fish detected at Wells (not in the original fish list): ", nrow(new))
show(count(new, ReleaseSite, RearType))
say("\nNew fish by spill year:"); show(as.data.frame(count(new, SpillYear)))
say("\nNew fish fate x rear type:"); show(table(new$Fate, new$RearType))

fmt <- function(x) format(x, "%Y-%m-%d %H:%M:%S")
cols <- c("TagCode", "Subbasin", "ReleaseSite", "FirstWellsDate", "LastDetectionDate",
          "LastDetectionSite", "Fate", "Basin", "SpillYear")
rebuilt <- bind_rows(orig[cols],
                     new %>% mutate(across(c(FirstWellsDate, LastDetectionDate), fmt)) %>% select(all_of(cols)))
write_csv(rebuilt, file.path(out_dir, "all_overshoot_fish_rebuilt.csv"))

cand <- new %>% filter(rule_censor) %>%
  transmute(TagCode, ReleaseSite, RearType, SpillYear, WEA_LastGroup,
            FirstWellsDate = fmt(FirstWellsDate), LastDetectionDate = fmt(LastDetectionDate))
write_csv(cand, file.path(out_dir, "new_fish_censor_review_candidates.csv"))
say("Censoring candidates among new fish (resolved with tag histories in step 2): ", nrow(cand))

rt <- read_csv("OvershootRearType.csv", show_col_types = FALSE, col_types = cols(.default = "c"))
write_csv(bind_rows(rt, tibble(`Tag Code` = new$TagCode, `Rear Type Code` = new$RearType)),
          file.path(out_dir, "OvershootRearType_corrected.csv"), na = "")

sc <- read_csv("site_classifications.csv", show_col_types = FALSE)
add <- new %>% distinct(LastDetectionSite, LastSiteCode) %>%
  filter(LastSiteCode != "WEA",
         !sapply(LastDetectionSite, function(s) any(sapply(sc$Site, grepl, x = s, fixed = TRUE)))) %>%
  transmute(Site = LastDetectionSite, Zone = ifelse(LastSiteCode %in% ABOVE_WELLS, "Above", "Below"),
            Fish_Count = sapply(LastDetectionSite, function(s) sum(new$LastDetectionSite == s)))
say("\nSites added to site classifications: ", nrow(add)); show(add)
write_csv(bind_rows(sc, add), file.path(out_dir, "site_classifications_rebuilt.csv"))
writeLines(log, file.path(out_dir, "rebuild_log.txt"))
