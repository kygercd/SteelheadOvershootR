# Step 0. Blank hourly records with shifted columns in the USACE spill file.
# In 210 hourly records from May 2019 to February 2023, forebay elevation is blank, the
# tailwater field holds the forebay elevation (~780 ft; true tailwater is ~700-725 ft),
# and the spill field holds total river flow. The shift is in the USACE source files
# (and in DART). True spill is not confirmed, so spill, flow
# and elevations are set to missing. Temperature and TDG are not affected.
# Input  : merged_spill_2000_2024.csv (unchanged)
# Output : revised_analysis/data/merged_spill_corrected.csv.gz
#          revised_analysis/data/shifted_spill_records.csv (records changed, as downloaded)
# Run from the repository root.
suppressMessages({library(readr); library(dplyr)})
s <- read_csv("merged_spill_2000_2024.csv", col_types = cols(.default = "c"))
bad <- !is.na(s$`TW ELEV (FT)`) & as.numeric(s$`TW ELEV (FT)`) > 750 &
  s$DateTime >= "2004-06-01"   # study period; two similar 2002 records are left as they are
stopifnot(sum(bad) == 210, all(is.na(s$`FB ELEV (FT)`[bad])), all(as.numeric(s$`TOTAL FLOW (KCFS)`[bad]) <= 3),
          !any(as.numeric(s$`SPILL (KCFS)`) > as.numeric(s$`TOTAL FLOW (KCFS)`) & !bad, na.rm = TRUE))
write_csv(s[bad, ], "revised_analysis/data/shifted_spill_records.csv", na = "")
s[bad, c("SPILL (KCFS)", "TOTAL FLOW (KCFS)", "FB ELEV (FT)", "TW ELEV (FT)")] <- NA
write_csv(s, "revised_analysis/data/merged_spill_corrected.csv.gz", na = "")
cat("Records set to missing:", sum(bad), "\n")
