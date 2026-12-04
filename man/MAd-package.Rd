\name{MAd-package}
\alias{MAd-package}
\alias{MAd}
\docType{package}
\title{Meta-Analysis with Mean Differences}
\description{Provides functions for conducting a mean-differences meta-analysis following procedures in \emph{The Handbook of Research Synthesis and Meta-Analysis} (Cooper, Hedges, & Valentine, 2009). Researchers can derive standardized mean differences (\eqn{d}) and unbiased Hedges' \eqn{g} from summary statistics reported in primary studies, aggregate dependent within-study effect sizes while accounting for correlations among outcome measures via Borenstein, Hedges, Higgins, and Rothstein (2009) or Gleser and Olkin (1994, 2009), fit fixed- and random-effects omnibus models, test categorical and continuous moderators, and plot meta-analytic results.

Companion interactive browser courses and the point-and-click \bold{InPress} Quarto manuscript and meta-analysis studio are available at \url{https://acdelre.com/inpress.html} and \url{https://acdelre.com/meta-analysis.html}.
}
\details{
\tabular{ll}{
Package: \tab MAd\cr
Type: \tab Package\cr
Version: \tab 0.8-4\cr
Date: \tab 2026-12-03\cr
License: \tab GPL (>= 2)\cr
LazyLoad: \tab yes\cr
}
The \code{MAd} package covers five core stages of a mean-differences meta-analysis:

1. \bold{Deriving Standardized Mean Differences:} Convert raw means and standard deviations, \eqn{t}-tests, \eqn{F}-tests, \eqn{p}-values, ANCOVA statistics, correlations, or odds ratios into \eqn{d} and unbiased Hedges' \eqn{g}. See also \bold{compute.es}: \url{https://CRAN.R-project.org/package=compute.es}.

2. \bold{Within-Study Aggregation of Dependent Effect Sizes (\code{\link{agg}}):} Aggregate multiple dependent outcomes within studies using a specified within-study outcome correlation (default \code{cor = .50}; Wampold et al., 1997) or a custom correlation matrix via Borenstein et al. (2009; \code{method = "BHHR"}) or Gleser and Olkin (1994, 2009; \code{method = "GO1"}, \code{"GO2"}).

3. \bold{Fixed- and Random-Effects Omnibus Models (\code{\link{omni}}, \code{\link{mareg}}):} Estimate overall pooled effects, confidence intervals, and heterogeneity statistics (\eqn{Q}, \eqn{I^2}, \eqn{\tau^2}).

4. \bold{Categorical and Continuous Moderator Analyses (\code{\link{macat}}, \code{\link{macatC}}, \code{\link{mareg}}):} Fit subgroup models, planned and post-hoc contrasts, and single- or multi-predictor meta-regressions.

5. \bold{Graphics (\code{\link{plotcat}}, \code{\link{plotcon}}):} Weighted categorical moderator boxplots and meta-regression scatterplots.
}
\author{AC Del Re & William T. Hoyt

Maintainer: AC Del Re \email{stats@acdelre.com}
}
\references{
Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R. (2009). \emph{Introduction to meta-analysis}. Chichester, UK: Wiley.

Cooper, H., Hedges, L. V., & Valentine, J. C. (2009). \emph{The handbook of research synthesis and meta-analysis} (2nd ed.). New York: Russell Sage Foundation.

Del Re, A. C., & Hoyt, W. T. (2014). MAd: Meta-Analysis with Mean Differences. R package. \url{https://CRAN.R-project.org/package=MAd}

Gleser, L. J., & Olkin, I. (1994). Stochastically dependent effect sizes. In H. Cooper & L. V. Hedges (Eds.), \emph{The handbook of research synthesis} (pp. 339-356). New York: Russell Sage Foundation.

Gleser, L. J., & Olkin, I. (2009). Stochastically dependent effect sizes. In H. Cooper, L. V. Hedges, & J. C. Valentine (Eds.), \emph{The handbook of research synthesis and meta-analysis} (2nd ed., pp. 357-376). New York: Russell Sage Foundation.

Viechtbauer, W. (2010). Conducting meta-analyses in R with the metafor package. \emph{Journal of Statistical Software, 36}(3), 1-48.

Wampold, B. E., Mondin, G. W., Moody, M., Stich, F., Benson, K., & Ahn, H. (1997). A meta-analysis of outcome studies comparing bona fide psychotherapies: Empirically, 'all must have prizes.' \emph{Psychological Bulletin, 122}(3), 203-215.
}
\keyword{ package }
\examples{
MA <- data.frame(
  id      = factor(rep(1:5, 3)),
  measure = c(rep("dep", 5), rep("anx", 5), rep("shy", 5)),
  es      = c(0.82, 0.65, 0.74, 0.91, 0.58,
              0.51, 0.44, 0.49, 0.60, 0.39,
              0.42, 0.36, 0.40, 0.50, 0.31),
  var.es  = rep(c(0.04, 0.05, 0.06, 0.04, 0.05), 3),
  nT      = rep(c(32, 28, 35, 40, 30), 3),
  nC      = rep(c(30, 29, 34, 38, 31), 3)
)

# Aggregate dependent within-study outcomes (BHHR composite, r = .50):
MA_agg <- agg(id = id, es = es, var = var.es, method = "BHHR", cor = 0.50, data = MA)
MA_agg

if (requireNamespace("metafor", quietly = TRUE)) {
  m0 <- mareg(es ~ 1, var = var, method = "REML", data = MA_agg)
  summary(m0)
}
}
\seealso{
\bold{InPress (Point-and-Click R + Quarto Manuscript & Meta-Analysis Studio)}: \url{https://acdelre.com/inpress.html}

\bold{Interactive Meta-Analysis in R Course (Browser WebR)}: \url{https://acdelre.com/meta-analysis.html}

\bold{Free Browser Effect Size Calculator}: \url{https://acdelre.com/apps/compute_es/}

\bold{compute.es package}: \url{https://CRAN.R-project.org/package=compute.es}

\bold{metafor package}: \url{https://CRAN.R-project.org/package=metafor}
}
