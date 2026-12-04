# MAd: Meta-Analysis with Mean Differences in R

`MAd` provides functions for conducting a mean-differences meta-analysis following Cooper, Hedges, and Valentine (2009), including automated within-study aggregation of dependent effect sizes via Borenstein, Hedges, Higgins, and Rothstein (2009; `method = "BHHR"`) and Gleser and Olkin (1994, 2009; `method = "GO1"`, `"GO2"`), fixed- and random-effects omnibus models (`omni`, `mareg`), categorical and continuous moderator tests (`macat`, `macatC`, `mareg`), and weighted moderator plots (`plotcat`, `plotcon`).

## Quick Example: Aggregating Dependent Outcomes Within Studies

Published clinical and behavioral studies frequently report multiple correlated outcome measures (e.g., depression, anxiety, and functioning) on the same sample. `agg()` collapses dependent within-study outcomes into one composite effect size and sampling variance per study while accounting for the assumed or observed correlation among measures:

```r
library(MAd)

dat <- data.frame(
  study_id = c("S1", "S1", "S2", "S2", "S3", "S4"),
  outcome  = c("BDI", "BAI", "BDI", "BAI", "BDI", "HAM-D"),
  g        = c(0.62, 0.48, 0.35, 0.29, 0.71, 0.54),
  var_g    = c(0.052, 0.050, 0.064, 0.063, 0.045, 0.058)
)

# Study-level BHHR composite (assuming r = .50 among within-study measures):
dat_agg <- agg(id = study_id, es = g, var = var_g, method = "BHHR", cor = 0.50, data = dat)
dat_agg

# Fit random-effects model via metafor:
# metafor::rma.uni(yi = es, vi = var, data = dat_agg, method = "REML", test = "knha")
```

## Companion Tools & Courses

* **InPress (Point-and-Click Statistical & Manuscript Studio):** Offline Windows desktop software that turns raw study coding sheets, CSVs, or SPSS (`.sav`) files into publication-ready APA 7th and AMA Word (`.docx`) `Method` and `Results` sections, forest and funnel figures, pre-submission data checks, and editable Quarto (`.qmd`) files — <https://acdelre.com/inpress.html>
* **Interactive Meta-Analysis in R Course:** Free hands-on browser modules and workshop slides covering effect size calculation, within-study aggregation, and random-effects modeling — <https://acdelre.com/meta-analysis.html>
* **Free Browser Effect Size Calculator (`compute.es` Web App):** <https://acdelre.com/apps/compute_es/>
* **All Statistical Software & Courses:** <https://acdelre.com/apps.html>

## Citation

Del Re, A. C., & Hoyt, W. T. (2026). *MAd: Meta-Analysis with Mean Differences*. R package version 0.8-4. <https://CRAN.R-project.org/package=MAd>
