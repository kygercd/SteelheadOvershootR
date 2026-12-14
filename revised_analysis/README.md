# Revised analysis (December 2026)

Revisions to the Wells Dam overshoot analysis prepared in response to agency
review of the July 2026 draft manuscript. All scripts are R and are run from the
repository root, in order:

```sh
Rscript revised_analysis/R/01_rebuild_fish_list.R
Rscript revised_analysis/R/02_apply_tag_history_fates.R
Rscript revised_analysis/R/03_prep_analysis_data.R
Rscript revised_analysis/R/04_spill_windows_and_trend.R                       # corrected data
Rscript revised_analysis/R/04_spill_windows_and_trend.R analysis_fish_with_harvest_R.csv original
Rscript revised_analysis/R/05_fallback_timing_and_overshoot_comparison.R
Rscript revised_analysis/R/06_wild_multinomial.R                              # Aug-Nov and Jan-Mar
Rscript revised_analysis/R/06_wild_multinomial.R windows                      # alternative fall windows
```

Steps 1-3 and 5 run in seconds. Steps 4 and 6 fit Bayesian models with `brms`
(about 40 and 20 minutes). On a machine with about 8 GB of RAM, compile with
`R_MAKEVARS_USER=revised_analysis/R/Makevars.lowmem` (drops debug symbols; the
generated code and results are unchanged) and consider capping memory, e.g.
`systemd-run --user --scope -p MemoryMax=4G Rscript ...`. Step 4 writes
checkpoints to `results/checkpoints_<label>/`; delete them to force a full refit.

## Steps

| Step | Script | What it does | Main outputs |
|:--|:--|:--|:--|
| 1 | `01_rebuild_fish_list.R` | Adds natal-release fish missing from the original PTAGIS query (412 tags, mostly Chiwawa River hatchery releases), after checking that the same derivation reproduces the original 1,530 fish (first Wells date and spill year match for all). | `data/all_overshoot_fish_rebuilt.csv`, `data/rebuild_log.txt` |
| 2 | `02_apply_tag_history_fates.R` | Uses complete tag histories (recaptures, recoveries) to set the last detection and fate of the added fish, and applies the Wells-trap censoring rule. | `data/all_overshoot_fish_corrected.csv`, `data/censored_tags_corrected.csv`, `data/tag_history_fate_review.csv` |
| 3 | `03_prep_analysis_data.R` | The data-preparation section of `run_full_hierarchical_analysis_with_harvest.R`, unchanged, run on the corrected files. Run on the original files, it reproduces `analysis_fish_with_harvest_R.csv` exactly. | `data/analysis_fish_corrected.csv` (1,653 fish) |
| 4 | `04_spill_windows_and_trend.R` | Refits the manuscript model with three alternative fall spill windows (after summer spill ends, after the annual maximum water temperature, September 1-November 30; hours, days and volume; all fish and wild fish), the manuscript's August-November and January-March windows, and hatchery time-trend models (B1-B4). | `results/spill_windows_and_trend_results_<label>.csv`, `results/spill_window_metrics_by_year_<label>.csv` |
| 5 | `05_fallback_timing_and_overshoot_comparison.R` | Month of first detection below Wells Dam for fish that returned downstream; natal-subbasin detection of Wells overshoot vs. non-overshoot adults that passed Priest Rapids or Rock Island dams. | `results/fallback_timing_by_fish.csv`, `results/overshoot_comparison_*.csv`, `results/fallback_timing_and_overshoot_comparison_summary.txt` |
| 6 | `06_wild_multinomial.R` | Wild-fish three-fate model (At Wells / Downstream / Above) on the corrected data, with censoring and the June 1 spill-year cutoff. | `results/wild_multinomial_results.csv`, `results/wild_multinomial_windows_results.csv` |

`sites.R` holds the site and release-site definitions shared by steps 1, 2 and 5.

## Inputs

| File | Source |
|:--|:--|
| `data/raw/revised/overshoot_steel_interrogation_summary.csv.gz` | PTAGIS Advanced Reporting, Interrogation Summary: steelhead, release subbasin Wenatchee or Upper Columbia-Entiat, observations 2004-06-01 to 2025-12-31 (converted from UTF-16 to UTF-8). One row per tag and site, with first and last detection. |
| `data/raw/revised/cth_new_tags_412.csv.gz` | PTAGIS Complete Tag History for the 412 added tags. |
| `data/raw/revised/cth_original_trap_tags.csv.gz` | PTAGIS Complete Tag History for the 16 original fish last detected in the Wells West Trap and not censored. |
| `data/raw/revised/cth_chiwawa_censor_candidates.csv.gz` | PTAGIS Complete Tag History for the 25 added fish first flagged for censoring review (used for the manual review; step 2 reproduces its decisions). |
| Repository root | `all_overshoot_fish_2001_2025.csv`, `SteelheadOvershootCensoredTags.csv`, `OvershootRearType.csv`, `site_classifications.csv`, `Harvest_Open_Closed.csv`, `merged_spill_2000_2024.csv`, `analysis_fish_with_harvest_R.csv` |
| `Entiat Wild Temperature/rrh_temperature_daily.csv` | Rocky Reach forebay temperature, used to gap-fill Wells forebay temperature in step 4. |

## Decisions recorded in the code

- **Censoring (step 2).** A fish last detected at Wells Dam is treated as having
  passed the dam if, on its last Wells day, it was detected in ladder Pool 67 or
  68; if it was recaptured at Wells Dam or Wells Hatchery and released to the
  forebay; or if it was detected later anywhere. Otherwise it is censored. Wells
  Hatchery forebay-release records dated 7/29/2008, which precede those fishes'
  September 2008 Wells detections, are treated as a date error. The rule censors
  12 added fish and 4 original fish (2006-2007).
- **Three original censored tags are un-censored** (3D9.1C2D4811AD,
  3DD.007759C137, 3DD.00776E0C2F): Entiat wild fish detected in the Methow River
  5-12 days after reaching Wells. They are Above-Wells fish and do not enter the
  downstream-return models.
- **Original results file (`*_original.csv`)** was produced before the
  January-March models were added to step 4, so it holds the fall windows and
  trend models only. `*_corrected.csv` holds all models.

## Sample flow (corrected data)

1,942 tags; 1,896 in spill years 2005-2024; minus 50 censored and 193 last
detected above Wells (including the 3 un-censored Entiat wild fish); 1,653 fish in
the downstream-return analysis.
