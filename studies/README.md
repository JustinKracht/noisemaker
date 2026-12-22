# Noisemaker simulation studies

The [methods guide](https://justinkracht.github.io/noisemaker/methods.html)
shows how to generate and score correlation matrices with model error.
The source and archived study data are included here.

| Source | Archived results | Question |
|---|---|---|
| [projection.Rmd](projection.Rmd) | `projection.rds` | When does projected TKL reach the target after refitting? |
| [boundaries.Rmd](boundaries.Rmd) | `boundaries.rds` | Which population CFI values are attainable at a given fixed RMSEA? |
| [cutoffs.Rmd](cutoffs.Rmd) | `cutoffs.rds` | How do simulated and approximate cutoffs behave on new samples? |
| [noisemaker-validation.Rmd](noisemaker-validation.Rmd) | All three files | What do the studies show together? |

To render the reports, install the development package with projected TKL, fit-space, and cutoff support, and install the supporting R packages and Pandoc. From this directory, run the following in R.

```r
rmarkdown::render("noisemaker-validation.Rmd")
```

The default render uses the matching RDS files. Add `params = list(rerun = TRUE)` to generate fresh simulation results using the seeds in the report. The archived files contain simulated data summaries and stay intact.
