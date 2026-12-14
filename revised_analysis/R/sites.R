# Shared site and release-site definitions and a reader for the PTAGIS
# Interrogation Summary report. Sourced by the revised-analysis scripts.
suppressMessages({library(readr); library(dplyr); library(lubridate)})

# Natal release sites (MRR codes)
ENT_REL <- c("BRENNC", "ENTIAR", "ENTRTP", "ENTUST", "INDI2C", "MADRVR", "POTATC",
             "ROARC", "STOR2C", "TILLIC")
WEN_REL <- c("CHIKAC", "CHIP", "CHIWAC", "CHIWAR", "CHIWAT", "CHUMSC", "ETIENC",
             "ICICLC", "LWENAT", "MISS2C", "NASONC", "PESHAR", "ROCK3C", "ROLFIP",
             "TRONC", "WENA2T", "WENA3T", "WENA4T", "WENATR", "WENATT", "WHITER")
# Excluded: mainstem dam/reach releases (natal origin unknown), Dryden/Tumwater dam
# releases, and non-Wenatchee/Entiat Columbia tributaries (SQUILC, STEMC)

# Interrogation sites
ENT_SITES <- c("EHL", "ENA", "ENF", "ENL", "ENM", "ENS", "MAD", "RCT", "SR1", "SR2",
               "TLT", "UMR", "URT", "HS1", "HS2", "3D1", "3D2", "3D3", "3D4", "HA1",
               "HA2", "HAS", "HN1", "HN2", "HN3", "PD1", "PD2", "TY1", "TY3", "TY4",
               "WL1", "WL2")
WEN_SITES <- c("BBP", "BMT", "CCM", "CCS", "CCT", "CHL", "CHM", "CHP", "CHU", "CHW",
               "CWT", "DRP", "HA3", "IC5", "ICL", "ICM", "ICU", "LNF", "LWB", "LWE",
               "LWN", "MCL", "MWE", "NAL", "NAU", "PES", "PEU", "RFP", "TCT", "TUF",
               "UCT", "UNT", "UPT", "UWE", "WPT", "WTL")
ABOVE_WELLS <- c("18N", "AEN", "ANR", "ANT", "BPC", "BVC", "BVP", "BVT", "CJH", "CLP",
                 "CML", "CMU", "CRU", "CRW", "EWC", "FST", "GLC", "GWP", "LBC", "LBT",
                 "LLC", "LLF", "LMR", "LOR", "LTP", "M3R", "MRB", "MRC", "MRT", "MRW",
                 "MSH", "MTB", "MVP", "MWF", "NMC", "OBF", "OKC", "OKD", "OKI", "OKL",
                 "OKP", "OKV", "OMK", "ORB", "SA0", "SA1", "SAD", "SKA", "SCP", "TNK",
                 "TON", "TWR", "WFC", "ZSL", "JOH")
# WEA = Wells adult ladders; WEJ = Wells bypass (a downstream-passage detection).
# Everything else (incl. WEH, RRF, RRJ, RIA, PRA, lower river) is below Wells.

code_of <- function(x) sub(" - .*$", "", x)

# PTAGIS Interrogation Summary (UTF-8 CSV). Times are read as UTC so no DST shifts.
read_ptagis_summary <- function(path) {
  read_csv(path, show_col_types = FALSE, col_types = cols(.default = col_character())) %>%
    mutate(sc = code_of(Site), rc = code_of(`Release Site`),
           tf = mdy_hms(`First Time`, tz = "UTC"), tl = mdy_hms(`Last Time`, tz = "UTC"))
}

# PTAGIS Complete Tag History (UTF-8 CSV); event dates are dates only
read_ptagis_cth <- function(path) {
  read_csv(path, show_col_types = FALSE, col_types = cols(.default = col_character()),
           name_repair = "unique_quiet") %>%
    mutate(d = mdy(`Event Date`, tz = "UTC"), code = code_of(`Event Site`),
           rel = code_of(coalesce(`Event Release Site`, "")),
           grp = toupper(coalesce(`Antenna Group`, "")))
}
