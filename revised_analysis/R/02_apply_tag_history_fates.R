# Step 2. Assign fates and censoring from PTAGIS Complete Tag Histories (CTH).
#
# The Interrogation Summary used in step 1 holds detections only, so recaptures
# and recoveries are missing. For the fish added in step 1, last detection and fate
# are re-derived from their CTH. Censoring rule (Wells trap): a fish passed Wells
# if (a) on its last Wells day it was detected in ladder Pool 67 or 68, (b) it was
# recaptured at Wells Dam or Wells Hatchery and released to the Wells forebay
# (WELFBY; any date: WELH records dated 7/29/2008 that precede the fish's Wells
# detections are a data-entry date error), or (c) it was detected later anywhere.
# Fish with none of these are censored. The same rule is applied to the 16 fish in
# the original list that were last detected in the West Trap but not censored.
#
# Three Entiat wild fish in the original censored list were last detected above
# Wells (in the Methow River within 5-12 days of reaching Wells). They passed the
# dam, so they are removed from the censored list. They are "Above" fish and do not
# enter the downstream-return models.
#
# Inputs : data/raw/revised/cth_new_tags_412.csv.gz, cth_original_trap_tags.csv.gz
#          revised_analysis/data/{all_overshoot_fish_rebuilt,site_classifications_rebuilt}.csv
#          SteelheadOvershootCensoredTags.csv, all_overshoot_fish_2001_2025.csv
# Outputs: revised_analysis/data/all_overshoot_fish_corrected.csv,
#          censored_tags_corrected.csv, site_classifications_corrected.csv,
#          tag_history_fate_review.csv
# Run from the repository root.
suppressMessages({library(readr); library(dplyr); library(lubridate); library(purrr)})
source("revised_analysis/R/sites.R")
dd <- "revised_analysis/data"

rebuilt <- read_csv(file.path(dd, "all_overshoot_fish_rebuilt.csv"), show_col_types = FALSE,
                    col_types = cols(.default = col_character(), SpillYear = col_integer()))
orig <- read_csv("all_overshoot_fish_2001_2025.csv", show_col_types = FALSE,
                 col_types = cols(.default = col_character()))
cens_orig <- read_csv("SteelheadOvershootCensoredTags.csv", col_names = "TagCode",
                      show_col_types = FALSE)$TagCode
sc <- read_csv(file.path(dd, "site_classifications_rebuilt.csv"), show_col_types = FALSE)

h <- bind_rows(read_ptagis_cth("data/raw/revised/cth_new_tags_412.csv.gz") %>% mutate(src = "new"),
               read_ptagis_cth("data/raw/revised/cth_original_trap_tags.csv.gz") %>% mutate(src = "origtrap"))
WELLS_CODES <- c("WEA", "WEL", "WELH", "WELLD1", "WELLD2", "WELFBY")
fw <- setNames(floor_date(ymd_hms(rebuilt$FirstWellsDate, tz = "UTC"), "day"), rebuilt$TagCode)

review <- h %>% filter(`Event Type` != "Mark") %>% group_split(Tag) %>% map_dfr(function(g0) {
  tag <- g0$Tag[1]
  g <- filter(g0, d >= fw[[tag]])
  wells <- filter(g, code %in% WELLS_CODES)
  last_w <- max(wells$d)
  later <- filter(g, d > last_w, !code %in% WELLS_CODES)
  wea_last <- filter(g, code == "WEA", d == max(d[code == "WEA"]))
  pool_exit <- any(grepl("POOL 6[78]", wea_last$grp))
  forebay <- any(h$rel[h$Tag == tag & h$code %in% WELLS_CODES] == "WELFBY")
  if (nrow(later) > 0) {
    l <- slice_tail(arrange(later, d), n = 1)
    basis <- paste0("later ", l$`Event Type`, " at ", l$code)
  } else {
    l <- slice_tail(arrange(wells, d), n = 1)
    basis <- if (pool_exit) "exited ladder (Pool 67/68)" else if (forebay) "released to Wells forebay"
             else "CENSOR: no evidence of passage"
  }
  tibble(TagCode = tag, src = g0$src[1], CTH_LastSite = l$`Event Site`, CTH_LastDate = l$d, basis = basis)
})

# Zones for last sites not yet classified (the prep step matches by substring)
above_codes <- c("CHJO", "TWITRP", code_of(sc$Site[sc$Zone == "Above"]))
add <- review %>% distinct(Site = CTH_LastSite) %>%
  filter(!code_of(Site) %in% WELLS_CODES,
         !sapply(Site, function(s) any(sapply(sc$Site, grepl, x = s, fixed = TRUE)))) %>%
  mutate(Zone = ifelse(code_of(Site) %in% above_codes, "Above", "Below"),
         Fish_Count = sapply(Site, function(s) sum(review$CTH_LastSite == s)))
write_csv(bind_rows(sc, add), file.path(dd, "site_classifications_corrected.csv"))

# Corrected fish list: added fish take their CTH last site/date; original rows unchanged
new <- filter(review, src == "new")
corrected <- rebuilt %>%
  left_join(select(new, TagCode, CTH_LastSite, CTH_LastDate), by = "TagCode") %>%
  mutate(LastDetectionSite = coalesce(CTH_LastSite, LastDetectionSite),
         LastDetectionDate = ifelse(is.na(CTH_LastDate), LastDetectionDate,
                                    format(CTH_LastDate, "%Y-%m-%d %H:%M:%S"))) %>%
  select(-CTH_LastSite, -CTH_LastDate)
write_csv(corrected, file.path(dd, "all_overshoot_fish_corrected.csv"))

passed_above <- c("3D9.1C2D4811AD", "3DD.007759C137", "3DD.00776E0C2F")
censored <- sort(setdiff(union(cens_orig, review$TagCode[startsWith(review$basis, "CENSOR")]),
                         passed_above))
write_lines(censored, file.path(dd, "censored_tags_corrected.csv"))

review <- review %>% mutate(CTH_LastDate = format(CTH_LastDate, "%Y-%m-%d")) %>%
  left_join(select(rebuilt, TagCode, SpillYear, Rebuilt_LastSite = LastDetectionSite), by = "TagCode")
write_csv(review, file.path(dd, "tag_history_fate_review.csv"))

cat("Sites added:", nrow(add), "\n"); print(as.data.frame(add))
print(table(sub(" at .*", "", review$basis), review$src))
inwin <- between(review$SpillYear, 2005, 2024)
cat("Censored (spill years 2005-2024): new", sum(startsWith(review$basis, "CENSOR") & inwin & review$src == "new"),
    "| original trap-last", sum(startsWith(review$basis, "CENSOR") & inwin & review$src == "origtrap"), "\n")
cat("Censored tags total:", length(censored), "\n")
