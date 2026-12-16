# Step 3. Build the analysis data set (one row per fish, At Wells or Downstream,
# with spill metrics and harvest exposure).
# The data-preparation section of run_full_hierarchical_analysis_with_harvest.R
# (its lines 1-241), copied verbatim with input/output paths as arguments.
# Usage: Rscript 03_prep_analysis_data.R [overshoot censored reartype siteclass out.csv]
# Defaults are the corrected files. With the original files, e.g.
#   Rscript revised_analysis/R/03_prep_analysis_data.R all_overshoot_fish_2001_2025.csv \
#     SteelheadOvershootCensoredTags.csv OvershootRearType.csv site_classifications.csv out.csv
# it reproduces analysis_fish_with_harvest_R.csv exactly.
# The corrected files use the spill file from step 0; the original files use the original one.
# Run from the repository root.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) args <- file.path("revised_analysis/data", c(
  "all_overshoot_fish_corrected.csv", "censored_tags_corrected.csv",
  "OvershootRearType_corrected.csv", "site_classifications_corrected.csv",
  "analysis_fish_corrected.csv", "merged_spill_corrected.csv.gz"))
spill_csv <- if (length(args) >= 6) args[6] else "merged_spill_2000_2024.csv"
###############################################################################
# Full Hierarchical Analysis for Steelhead Overshoot (2000-2024) - R Version
# Analyzes Fall (Aug-Nov) and Spring (Jan-Mar) spill effects.
# Includes individual fish covariate for harvest exposure.
#
# Harvest Exposure: Yes if fish has Rear Type Code = "H" (hatchery) AND
#                   was detected at Wells Dam in a year with Harvest_Status = "Open"
#
# Uses brms (Stan backend) to replicate the PyMC hierarchical model:
#   y_ij ~ Bernoulli(p_ij)
#   logit(p_ij) = alpha_j + beta_spill * Spill_j + beta_harvest * Harvest_i
#   alpha_j ~ Normal(mu_alpha, sigma_alpha)
#   mu_alpha ~ Normal(0, 2)
#   sigma_alpha ~ HalfNormal(1)
#   beta_spill ~ Normal(0, 1)
#   beta_harvest ~ Normal(0, 1)
###############################################################################

# Load required packages (install if needed)
required_packages <- c("brms", "tidyverse", "lubridate", "bayesplot",
                       "posterior", "ggplot2", "patchwork", "tidybayes")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

library(brms)
library(tidyverse)
library(lubridate)
library(bayesplot)
library(posterior)
library(ggplot2)
library(patchwork)
library(tidybayes)

set.seed(42)

cat("======================================================================\n")
cat("HIERARCHICAL LOGISTIC REGRESSION ANALYSIS (R/brms)\n")
cat("Fall (Aug-Nov) and Spring (Jan-Mar) Spill Windows\n")
cat("WITH HARVEST EXPOSURE COVARIATE\n")
cat("======================================================================\n\n")

# =============================================================================
# LOAD AND PREPARE DATA
# =============================================================================
cat("--- Loading Data ---\n")

# Set working directory
setwd(Sys.getenv("OVERSHOOT_ROOT", "."))  # run from the repository root

# Load overshoot fish data
overshoot_df <- read_csv(args[1], show_col_types = FALSE)
overshoot_df <- overshoot_df %>%
  mutate(FirstWellsDate = as_datetime(FirstWellsDate),
         WellsYear = year(FirstWellsDate))

# Load and apply censored tag codes
censored_tags <- read_csv(args[2],
                          col_names = "TagCode", show_col_types = FALSE) %>%
  filter(!is.na(TagCode), TagCode != "") %>%
  pull(TagCode)

cat(sprintf("Censored tag codes to exclude: %d\n", length(censored_tags)))
n_before <- nrow(overshoot_df)
overshoot_df <- overshoot_df %>% filter(!TagCode %in% censored_tags)
cat(sprintf("Fish removed due to censoring: %d\n", n_before - nrow(overshoot_df)))
cat(sprintf("Fish remaining after censoring: %d\n", nrow(overshoot_df)))

# Load rear type data
rear_type_df <- read_csv(args[3], show_col_types = FALSE) %>%
  rename(TagCode = `Tag Code`) %>%
  select(TagCode, `Rear Type Code`) %>%
  distinct()

# Load harvest status data
harvest_df <- read_csv("Harvest_Open_Closed.csv", show_col_types = FALSE)

# Load spill data
spill_data <- read_csv(spill_csv, show_col_types = FALSE) %>%
  mutate(DateTime = as_datetime(DateTime))

# Load site classifications
site_class_df <- read_csv(args[4], show_col_types = FALSE)

cat(sprintf("Loaded %d overshoot fish\n", nrow(overshoot_df)))
cat(sprintf("Loaded %d fish with rear type info\n", nrow(rear_type_df)))
cat(sprintf("Loaded harvest status for %d years\n", nrow(harvest_df)))

# =============================================================================
# RECLASSIFY FISH FATE USING CORRECTED SITE CLASSIFICATIONS
# =============================================================================
cat("\n--- Reclassifying Fish Fate with Corrected Site Classifications ---\n")

# Create lookup for site to zone
site_to_zone <- setNames(site_class_df$Zone, site_class_df$Site)

# Function to classify fate based on last detection site
classify_fate <- function(last_site) {
  last_site_str <- as.character(last_site)
  # Check if site matches any classified site

  for (site in names(site_to_zone)) {
    if (grepl(site, last_site_str, fixed = TRUE)) {
      return(site_to_zone[site])
    }
  }
  # Default classification based on site name patterns
  if (grepl("Wells|WEA|WEL|WEJ", last_site_str)) {
    return("Wells Dam")
  }
  return("Unknown")
}

# Reclassify each fish
overshoot_df <- overshoot_df %>%
  mutate(ClassifiedZone = sapply(LastDetectionSite, classify_fate))

# Map to fate categories
fate_map <- c("Above" = "Above", "Below" = "Downstream",
              "Wells Dam" = "At Wells", "Unknown" = "Unknown")
overshoot_df <- overshoot_df %>%
  mutate(CorrectedFate = fate_map[ClassifiedZone])

# Show changes from original classification
cat("\nOriginal vs Corrected Fate comparison:\n")
print(table(Original = overshoot_df$Fate, Corrected = overshoot_df$CorrectedFate))

# Check NAU reclassifications
nau_fish <- overshoot_df %>% filter(grepl("NAU", LastDetectionSite))
cat(sprintf("\nFish with NAU as last detection site: %d\n", nrow(nau_fish)))
if (nrow(nau_fish) > 0) {
  cat("  Original fates: "); print(table(nau_fish$Fate))
  cat("  Corrected fates: "); print(table(nau_fish$CorrectedFate))
}

# Use corrected fate going forward
overshoot_df$Fate <- overshoot_df$CorrectedFate

# =============================================================================
# CREATE HARVEST EXPOSURE COVARIATE
# =============================================================================
cat("\n--- Creating Harvest Exposure Covariate ---\n")

# Merge rear type information
overshoot_df <- overshoot_df %>%
  left_join(rear_type_df, by = "TagCode")

n_with_rear <- sum(!is.na(overshoot_df$`Rear Type Code`))
cat(sprintf("Fish with rear type info: %d / %d\n", n_with_rear, nrow(overshoot_df)))

cat("\nRear Type distribution:\n")
print(table(overshoot_df$`Rear Type Code`, useNA = "ifany"))

# Merge harvest status based on Wells detection year
overshoot_df <- overshoot_df %>%
  left_join(harvest_df, by = c("WellsYear" = "Year"))

# Create harvest exposure covariate
# Yes (1) if: Rear Type Code = "H" AND Harvest_Status = "Open"
overshoot_df <- overshoot_df %>%
  mutate(HarvestExposure = as.integer(
    (`Rear Type Code` == "H") & (Harvest_Status == "Open") &
    !is.na(`Rear Type Code`) & !is.na(Harvest_Status)
  ))

cat("\nHarvest Exposure summary:\n")
overshoot_df %>%
  group_by(HarvestExposure) %>%
  summarise(Total_Fish = n(),
            Hatchery_Fish = sum(`Rear Type Code` == "H", na.rm = TRUE),
            .groups = "drop") %>%
  print()

# =============================================================================
# CALCULATE SPILL METRICS
# =============================================================================
cat("\n--- Calculating Spill Metrics ---\n")

spill_data <- spill_data %>%
  mutate(Year = year(DateTime),
         Month = month(DateTime),
         Day = day(DateTime))

spill_col <- "SPILL (KCFS)"

# Function to calculate spill metrics for a given month range
calc_spill_metrics <- function(spill_subset) {
  spill_subset %>%
    group_by(Year) %>%
    summarise(
      SpillHours = sum(.data[[spill_col]] > 0, na.rm = TRUE),
      SpillDays = n_distinct(paste(Month, Day)[.data[[spill_col]] > 0]),
      TotalSpill = sum(.data[[spill_col]], na.rm = TRUE),
      .groups = "drop"
    )
}

# Fall spill (Aug-Nov)
fall_spill <- spill_data %>% filter(Month >= 8, Month <= 11)
fall_metrics <- calc_spill_metrics(fall_spill) %>%
  mutate(SpillYear = Year + 1) %>%  # Fall spill assigned to next year

  rename(FallSpillHours = SpillHours,
         FallSpillDays = SpillDays,
         FallTotalSpill = TotalSpill) %>%
  select(SpillYear, FallSpillHours, FallSpillDays, FallTotalSpill)

# Spring spill (Jan-Mar)
spring_spill <- spill_data %>% filter(Month >= 1, Month <= 3)
spring_metrics <- calc_spill_metrics(spring_spill) %>%
  mutate(SpillYear = Year) %>%
  rename(SpringSpillHours = SpillHours,
         SpringSpillDays = SpillDays,
         SpringTotalSpill = TotalSpill) %>%
  select(SpillYear, SpringSpillHours, SpringSpillDays, SpringTotalSpill)

# Combine spill metrics
spill_metrics <- full_join(fall_metrics, spring_metrics, by = "SpillYear")
cat("Spill metrics calculated for years:", sort(spill_metrics$SpillYear), "\n")

# =============================================================================
# PREPARE ANALYSIS DATA
# =============================================================================
cat("\n--- Preparing Analysis Data ---\n")

# Filter to Wells vs Downstream
analysis_df <- overshoot_df %>%
  filter(Fate %in% c("At Wells", "Downstream"))
cat(sprintf("Fish for analysis (At Wells + Downstream): %d\n", nrow(analysis_df)))

# Merge with spill metrics
analysis_df <- analysis_df %>%
  left_join(spill_metrics, by = "SpillYear") %>%
  mutate(ReturnedDownstream = as.integer(Fate == "Downstream"))

# Drop rows without spill data
analysis_df <- analysis_df %>%
  filter(!is.na(FallTotalSpill), !is.na(SpringTotalSpill))
write_csv(analysis_df, args[5])
cat(sprintf("WROTE %d fish\n", nrow(analysis_df)))
