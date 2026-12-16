# WMFI analysis: pre-infection COVID-19 vaccination and long-COVID mental fatigue

R code for the revised manuscript (Johns Hopkins COVID Long Study).

**The primary analysis was revised** to adjust models for infected participants
for calendar time of infection, using a natural cubic spline
(`ns(calendar_time, df = 4)`, calendar time = years from December 1, 2021).
Code for the original submission is in release `v1-original-submission`.

## Folder layout

```
wmfi_analysis/
├── wmfi_analysis.Rproj   open this to work on the project
├── R/                    all scripts (run in number order)
├── output/
│   ├── tables/           CSVs, Word tables, text printouts (not on GitHub)
│   └── models/           saved model objects (not on GitHub)
└── figures/              figure PNGs
```

Participant data are **not** in this repository. They stay on the study's
Johns Hopkins OneDrive; `R/00_setup.R` holds the paths to them (`data_dir`,
`baseline_dir`). To run the code elsewhere, edit those two lines.

## Running

Open `wmfi_analysis.Rproj`, then run the scripts in `R/` in number order.
Each script sources `R/00_setup.R`, which sets the paths, creates the output
folders, and loads `R/Functions.R`. Required packages: dplyr, tidyr, here,
quantreg, lmerTest, splines, ggplot2, lubridate, flextable, officer,
gtsummary. Quantile regressions use a cluster bootstrap (R = 1000,
seed 20250814), so they take a while.

## Scripts

| Script | Produces |
|---|---|
| `00_setup.R` | Paths, output folders; loads `Functions.R` |
| `Functions.R` | Shared covariate lists, subsets, model and extraction functions |
| `01_build_cohorts.R` | Analytic dataset (`novid_covid_combined_clean.rds`, saved to OneDrive, not the project) |
| `02_main_qr.R` | Table 2, quantile regression rows (primary analysis; all participants, infected, long-COVID, recovered COVID, never infected) |
| `03_main_mm.R` | Table 2, mean difference row (mixed models; linear regression for never infected) |
| `04_fig1_counts.R` | Numbers in Fig 1 (participant flow, infected branch) |
| `05_figures.R` | Fig 2 (box plot of observed WMFI by group) and Fig 3 (predicted WMFI distributions and QQ plot, boosted vs. unvaccinated) |
| `06_subgroups.R` | Subgroup estimates (education, gender, race) |
| `07_subgroup_table.R` | Supplementary subgroup table (Word) from `06` output |
| `08_calendar_time_models.R` | Calendar-time sensitivity models: no adjustment, variant period, spline, Omicron only (± spline) |
| `09_calendar_time_tables.R` | Compact tables of the `08` models |
| `10_after_12_weeks.R` | Sensitivity analysis restricted to WMFI assessments ≥ 12 weeks after infection |
| `11_time_interaction.R` | Vaccination × time since infection interaction |
| `12_attrition_table.R` | Supplementary table comparing participants with and without follow-up |

## Notes

- Partially vaccinated participants are included in all models; their estimates are not displayed.
- Never-infected participants have no infection date, so the never-infected and all-participant models are not adjusted for calendar time.
