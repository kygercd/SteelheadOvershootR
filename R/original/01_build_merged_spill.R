# Build merged_spill_2000_2024.csv: hourly Wells Dam spill, flow and temperature
# (USACE, station WELW), 2000-01-01 to 2024-12-31.
# R port of the spill-merge step of full_analysis_2000_2024.py (January 2026).
#
# Inputs : data/raw/original/WellsSpill1999-2009.csv.gz, WellsSpill1998-2025.csv.gz
# Output : merged_spill_2000_2024.csv (repository root)
# Run from the repository root.
suppressMessages({library(readr); library(dplyr); library(lubridate)})

raw <- "data/raw/original"
read_spill <- function(f) {
  read_csv(file.path(raw, f), show_col_types = FALSE, col_types = cols(.default = col_guess(),
           DateTime = col_character(), DATE = col_character(), Date = col_character())) %>%
    mutate(DateTime = ymd_hms(DateTime, tz = "UTC"))
}
old <- read_spill("WellsSpill1999-2009.csv.gz")
new <- read_spill("WellsSpill1998-2025.csv.gz")

# Old file up to 2008-05-31, newer file from 2008-06-01 on
cutoff <- ymd_hms("2008-06-01 00:00:00", tz = "UTC")
spill <- bind_rows(filter(old, DateTime < cutoff), filter(new, DateTime >= cutoff)) %>%
  arrange(DateTime) %>%
  filter(DateTime >= ymd("2000-01-01", tz = "UTC"), DateTime < ymd("2025-01-01", tz = "UTC")) %>%
  mutate(Year = year(DateTime), Month = month(DateTime), Day = day(DateTime),
         DateTime = format(DateTime, "%Y-%m-%d %H:%M:%S"))

write_csv(spill, "merged_spill_2000_2024.csv", na = "")
cat(sprintf("Saved merged_spill_2000_2024.csv: %d hourly records\n", nrow(spill)))
