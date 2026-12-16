# Revised analysis (December 2026)

Revisions to the Wells Dam overshoot analysis prepared in response to agency
review of the July 2026 draft manuscript. All scripts are R and are run from the
repository root, in order:

```sh
Rscript revised_analysis/R/00_correct_spill_records.R
Rscript revised_analysis/R/01_rebuild_fish_list.R
Rscript revised_analysis/R/02_apply_tag_history_fates.R
Rscript revised_analysis/R/03_prep_analysis_data.R
Rscript revised_analysis/R/04_spill_windows_and_trend.R                       # corrected data
Rscript revised_analysis/R/04_spill_windows_and_trend.R analysis_fish_with_harvest_R.csv original
Rscript revised_analysis/R/05_fallback_timing_and_overshoot_comparison.R
Rscript revised_analysis/R/06_wild_multinomial.R                              # Aug-Nov and Jan-Mar
Rscript revised_analysis/R/06_wild_multinomial.R windows                      # alternative fall windows
Rscript revised_analysis/R/07_temperature_and_count_covariates.R
Rscript revised_analysis/R/08_downstream_detection_efficiency.R
Rscript revised_analysis/R/09_detection_sensitivity.R
# years with full downstream array coverage (see step 8)
Rscript revised_analysis/R/04_spill_windows_and_trend.R revised_analysis/data/analysis_fish_corrected.csv corrected_from2010 2010
Rscript revised_analysis/R/07_temperature_and_count_covariates.R revised_analysis/data/analysis_fish_corrected.csv corrected_from2010 2010
Rscript revised_analysis/R/10_manuscript_followup_models.R
Rscript revised_analysis/R/11_leave_one_year_out.R
Rscript revised_analysis/R/12_year_effects_and_monthly_spill.R
Rscript revised_analysis/R/13_study_area_map.R
```

Steps 1-3, 5 and 8 run in seconds to a minute. Steps 4, 6, 7 and 9 fit Bayesian
models with `brms` (about 40, 20, 15 and 25 minutes). On a machine with about 8 GB of RAM, compile with
`R_MAKEVARS_USER=revised_analysis/R/Makevars.lowmem` (drops debug symbols; the
generated code and results are unchanged) and consider capping memory, e.g.
`systemd-run --user --scope -p MemoryMax=4G Rscript ...`. Step 4 writes
checkpoints to `results/checkpoints_<label>/`; delete them to force a full refit.
Steps 7 and 9 (`checkpoints_tempcount_<label>/`, `checkpoints_detsens_<label>/`)
use larger formulas whose compile needs about 4.2 GB even then; on an 8 GB machine
close browsers and run them with `R_MAKEVARS_USER=revised_analysis/R/Makevars.lowmem_O1`
(adds `-O1`) under `systemd-run --user --scope -p MemoryMax=4400M -p MemorySwapMax=512M`.
A cap just below the need does not kill the job; it pages and stalls.
The step 7 and 9 results and the 2010-2024 step 4 results reported in the
agency response were produced with `Makevars.lowmem_O1`.

Steps 4 and 7 take an optional third argument, the first spill year to include.
Spill years before 2010 had little downstream detection capacity (step 8), so
`corrected_from2010` results are the sensitivity check for that.

## Steps

| Step | Script | What it does | Main outputs |
|:--|:--|:--|:--|
| 0 | `00_correct_spill_records.R` | Finds hourly USACE spill records with shifted columns (210 hours, 2019-2023; total flow in the spill field) and sets them to missing. The raw `merged_spill_2000_2024.csv` is not changed. | `data/merged_spill_corrected.csv.gz`, `data/shifted_spill_records.csv` |
| 1 | `01_rebuild_fish_list.R` | Adds natal-release fish missing from the original PTAGIS query (412 tags, mostly Chiwawa River hatchery releases), after checking that the same derivation reproduces the original 1,530 fish (first Wells date and spill year match for all). | `data/all_overshoot_fish_rebuilt.csv`, `data/rebuild_log.txt` |
| 2 | `02_apply_tag_history_fates.R` | Uses complete tag histories (recaptures, recoveries) to set the last detection and fate of the added fish, and applies the Wells-trap censoring rule. | `data/all_overshoot_fish_corrected.csv`, `data/censored_tags_corrected.csv`, `data/tag_history_fate_review.csv` |
| 3 | `03_prep_analysis_data.R` | The data-preparation section of `run_full_hierarchical_analysis_with_harvest.R`, unchanged, run on the corrected files. Run on the original files, it reproduces `analysis_fish_with_harvest_R.csv` exactly. | `data/analysis_fish_corrected.csv` (1,653 fish) |
| 4 | `04_spill_windows_and_trend.R` | Refits the manuscript model with three alternative fall spill windows (after summer spill ends, after the annual maximum water temperature, September 1-November 30; hours, days and volume; all fish and wild fish), the manuscript's August-November and January-March windows, and hatchery time-trend models (B1-B4). | `results/spill_windows_and_trend_results_<label>.csv`, `results/spill_window_metrics_by_year_<label>.csv` |
| 5 | `05_fallback_timing_and_overshoot_comparison.R` | Month of first detection below Wells Dam for fish that returned downstream; natal-subbasin detection of Wells overshoot vs. non-overshoot adults that passed Priest Rapids or Rock Island dams. | `results/fallback_timing_by_fish.csv`, `results/overshoot_comparison_*.csv`, `results/fallback_timing_and_overshoot_comparison_summary.txt` |
| 6 | `06_wild_multinomial.R` | Wild-fish three-fate model (At Wells / Downstream / Above) on the corrected data, with censoring and the June 1 spill-year cutoff. | `results/wild_multinomial_results.csv`, `results/wild_multinomial_windows_results.csv` |
| 7 | `07_temperature_and_count_covariates.R` | Adds year-level temperature (mean Aug-Sep and maximum Jul-Oct tailwater temperature at Wells, gap-filled with Rocky Reach forebay) and the Wells Dam steelhead count (Jun 1-Nov 15, log) to the manuscript model, the wild-only model and the origin x harvest + origin-trend model (B2). | `results/temp_count_results_<label>.csv`, `results/temp_count_by_year_<label>.csv` |
| 8 | `08_downstream_detection_efficiency.R` | Array coverage by year; detection efficiency of RRJ (adults moving downstream), LWE and ENL; natal detection of non-overshoot fish as a benchmark; and, for each analysis fish, the estimated probability that a fallback fish of its group and year is detected below Wells. Needs step 5 output. | `results/downstream_array_coverage.csv`, `results/downstream_gate_efficiency.csv`, `results/downstream_pdet_by_fish.csv`, `results/downstream_detection_summary.txt` |
| 9 | `09_detection_sensitivity.R` | Refits the manuscript model, B1, B2 and the wild-only model for 2005-2024, 2010-2024 and 2012-2024, the last two with and without a detection correction (P(detected downstream) = pdet x inv_logit(eta)). Needs step 8 output. | `results/detection_sensitivity_results_<label>.csv`, `results/detection_sensitivity_samples_<label>.csv` |
| 10 | `10_manuscript_followup_models.R` | Manuscript models with corrected spill-day counts, joint fall + spring models, wild-only models with a population term, LOO comparison, year intercepts, and correlations among spill metrics. | `results/manuscript_followup_results.csv`, `results/manuscript_loo_comparison.csv`, `results/manuscript_year_intercepts.csv`, `results/spill_metric_correlations.csv`, `results/spill_metrics_by_year_manuscript.csv` |
| 11 | `11_leave_one_year_out.R` | Leave-one-year-out cross-validation of the ten models in step 10, with the omitted year's intercept integrated out. | `results/leave_one_year_out_comparison.csv`, `results/leave_one_year_out_by_year.csv` |
| 12 | `12_year_effects_and_monthly_spill.R` | Year-effects figure and monthly spill table. Needs step 10 output. | `results/year_effects_vs_spill.png`, `results/spill_by_month.csv` |
| 13 | `13_study_area_map.R` | Study area map (manuscript Figure 1). Data: OpenStreetMap contributors (ODbL; `data/study_area_osm.json.gz`), AWS Terrain Tiles (`data/study_area_elevation.tif`), US Census Bureau state boundaries. | `results/study_area_map.png` |

`sites.R` holds the site and release-site definitions shared by steps 1, 2 and 5.

## Inputs

| File | Source |
|:--|:--|
| `data/raw/revised/overshoot_steel_interrogation_summary.csv.gz` | PTAGIS Advanced Reporting, Interrogation Summary: steelhead, release subbasin Wenatchee or Upper Columbia-Entiat, observations 2004-06-01 to 2025-12-31 (converted from UTF-16 to UTF-8). One row per tag and site, with first and last detection. |
| `data/raw/revised/cth_new_tags_412.csv.gz` | PTAGIS Complete Tag History for the 412 added tags. |
| `data/raw/revised/cth_original_trap_tags.csv.gz` | PTAGIS Complete Tag History for the 16 original fish last detected in the Wells West Trap and not censored. |
| `data/raw/revised/cth_chiwawa_censor_candidates.csv.gz` | PTAGIS Complete Tag History for the 25 added fish first flagged for censoring review (used for the manual review; step 2 reproduces its decisions). |
| Repository root | `all_overshoot_fish_2001_2025.csv`, `SteelheadOvershootCensoredTags.csv`, `OvershootRearType.csv`, `site_classifications.csv`, `Harvest_Open_Closed.csv`, `merged_spill_2000_2024.csv`, `analysis_fish_with_harvest_R.csv` |
| `Entiat Wild Temperature/rrh_temperature_daily.csv` | Rocky Reach forebay temperature, used to gap-fill Wells tailwater temperature in steps 4 and 7. |
| `data/raw/revised/dart_wells_adult_daily_2003_2024.csv.gz` | Columbia River DART, Adult Passage Daily Counts at Wells Dam, 2003-2024 (downloaded December 14, 2026; data courtesy of Douglas County PUD). The 22 annual downloads were combined, keeping the header once and dropping DART's trailing notes. Steelhead (`Stlhd`) includes hatchery and wild fish. Citation: Columbia River DART, Columbia Basin Research, University of Washington. (2026). Adult Passage Daily Counts. Available from https://www.cbr.washington.edu/dart/query/adult_daily. Used in step 7. |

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
