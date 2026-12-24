# ---- Horvitz-Thompson estimation -------------------------------------------

#' Estimate a population total from a sample
#'
#' Forms the Horvitz-Thompson total `sum(y / pi)` with a standard error, a
#' confidence interval and a design effect, using a variance estimator matched
#' to how the design actually randomised.
#'
#' @section Variance:
#' Each design gets the estimator the survey-sampling literature recommends for
#' it, and `method` in the result says which one was used:
#'
#' \describe{
#'   \item{`"analytic"`}{Exact and design-unbiased. Fixed-size designs with
#'     known joint probabilities use the Sen-Yates-Grundy estimator. For
#'     simple random, reservoir and spatial samples, strata and intervals it
#'     reduces to the textbook formula built from the variance of `y` within
#'     each stratum or interval, and for an equal-take [design_multistage()]
#'     to the two-stage formula built from the variance between the estimated
#'     cluster totals and within clusters (Särndal, Swensson and Wretman
#'     1992). Those formulas are what is computed, in time and memory that
#'     grow with the number of sampled rows rather than with its square.
#'     Poisson sampling, whose rows are independent, uses
#'     `sum((1 - pi) / pi^2 * y^2)`; cluster designs apply the estimator at
#'     the cluster level, because taking whole clusters makes the row count
#'     random; certainty designs hand the problem to `rest`, since certainty
#'     rows are in every sample and add nothing. A [design_systematic()]
#'     sample with `n_starts` of 2 or more uses the variance between its
#'     replicates' totals, the random group estimator (Wolter 2007), on
#'     `n_starts - 1` degrees of freedom.}
#'   \item{`"deville"`}{Systematic probability-proportional-to-size
#'     ([design_weighted()] with `method = "systematic"`). Its joint
#'     probabilities have no closed form, so this uses Deville's (1999)
#'     approximation, which needs only the first-order probabilities and is the
#'     best-performing of the standard approximations for high-entropy designs
#'     (Matei and Tillé 2005). Randomised systematic selection is close to high
#'     entropy (Hartley and Rao 1962). Unlike a plain jackknife, each row's
#'     contribution is scaled by its own `1 - pi`, so rows near certainty stop
#'     adding variance they do not have. With `strata` it is added up over
#'     the strata. [design_multistage()] with `size` applies it to the
#'     estimated totals of the clusters, and adds the variance within them.}
#'   \item{`"successive difference"`}{[design_systematic()]. The design has
#'     one random start, and at a step of 2 rows or more neighbouring rows are
#'     never drawn together, so no design-unbiased estimator exists. This uses
#'     the successive-difference approximation, which compares each sampled
#'     row with its neighbour in the order the design walked (Wolter 2007), at
#'     every step, including a step under 2 rows, where every pair of rows can
#'     be drawn together. It removes a trend along that order rather than
#'     counting it as noise, which is why it beats treating the sample as
#'     simple random: on a frame sorted by a variable related to `y`, the
#'     simple random formula overstated the variance two- to thirtyfold in the
#'     package's simulations. This one came closer, but its average over the
#'     random starts depends on the frame, and on the estimation article's
#'     example it was 1.6 times the true variance. No estimator from a single
#'     systematic sample escapes its limits. A frame that cycles with a period
#'     equal to the step, or one that divides it, such as 5 rows at a step of
#'     10, puts every row of one sample at the same phase of the cycle, and the
#'     variance is understated, to under 0.001 of the truth in one simulation.
#'     A period of twice the step puts neighbouring sampled rows at opposite
#'     phases, and the variance is overstated, 29-fold in the same simulation.
#'     When a smooth trend so dominates `y` that the random start is almost the
#'     only source of variation, it runs low, and has no floor. It was 0.3 to
#'     0.7 of the truth when the trend spanned 25 noise standard deviations,
#'     0.2 at 100 and 0.06 at 1,000. With `y` a straight line along the walk
#'     and no noise, it is `6 * k / (n * (k + 1))` times the truth, about
#'     `6 / n`, for `n` rows sampled at a step of `k`.
#'     When `interval` does not divide the number of rows walked, the sample
#'     size is random, one of two values, and the total moves with it in a way
#'     successive differences cannot see. A term for that,
#'     `mean(y / pi)^2 * (r / k) * (1 - r / k)` with `k` the interval and `r`
#'     the remainder, is added, and the note says so. Without it a constant
#'     `y` had a standard error of 0, and a variable with a coefficient of
#'     variation of 0.02 an interval that never covered the truth. A design
#'     given `n` draws exactly `n` rows at a step of `N / n` and needs no
#'     such term. [design_stratified()] with
#'     `within = design_systematic()` adds up this estimator over its
#'     strata.}
#'   \item{`"local mean"`}{[design_spread()]. A spatially balanced sample is
#'     well spread precisely because neighbours are rarely taken together, so
#'     this compares each sampled row with the local mean of its nearest
#'     sampled neighbours (Stevens and Olsen 2003; Grafström and Schelin 2014).
#'     With `strata` it runs within each stratum, and the strata's variances
#'     are added.}
#'   \item{`"jackknife"`}{The delete-one-unit jackknife, by stratum (JKn) where
#'     the design has strata, and deleting whole clusters where it has them.
#'     Used when requested, and as the fallback under `variance = "auto"`.}
#' }
#'
#' Rows taken with certainty are in every possible sample and add nothing to
#' the variance. That covers rows above a [design_certainty()] threshold, rows
#' whose size puts them past certainty in [design_weighted()] or
#' [design_spread()], strata taken whole, clusters taken whole by a two-stage
#' design that selects every cluster, and a census. Every estimator leaves
#' them out. The jackknife holds them fixed instead of deleting them, and its
#' finite population correction counts only the other units. A sample made of
#' nothing else has a variance of 0 under the design's own estimator.
#'
#' The analytic estimator declines — returning `NA` with the reason in `note`
#' — rather than understate. Only a decline sends `variance = "auto"` to the
#' jackknife. Any other error inside an estimator, such as running out of
#' memory, stops `ht_total()` with that error. Two cases matter in practice:
#'
#' * **A stratum or interval with a single sampled row.** There is no
#'   variation inside it to measure, and simply leaving it out, as the
#'   Sen-Yates-Grundy sum does, reports a standard error that is too small —
#'   zero, if every stratum is like that. Draw at least two per stratum
#'   (`min_per_stratum = 2`, `per_interval = 2`).
#' * **One row per cluster in a multistage design.** Two rows of one cluster
#'   are never drawn together, so the within-cluster variation is
#'   unmeasurable. With `f1 = n_clusters / N_clusters`, the share of clusters
#'   selected, the exact estimator understates by `f1` times the
#'   within-cluster component of the variance. `variance = "auto"` falls back
#'   to the delete-a-cluster jackknife, the ultimate-cluster approximation
#'   standard in survey practice. It has no first-stage finite population
#'   correction, so it overstates by `f1` times the between-cluster component,
#'   the variance the cluster totals would have if clusters were drawn with
#'   replacement. The excess is small when few clusters are selected. With 30
#'   of 40 clusters whose totals differed widely, the jackknife averaged 3.3
#'   times the true variance. Whenever `f1` is above 0.2, the note gives the
#'   factor by which the jackknife inflates the between-cluster part. When
#'   every cluster is selected, the clusters are strata and the variance
#'   between them is zero by design, so [design_stratified()] with the cluster
#'   column as `strata` and two rows in each gives an exact variance instead.
#'
#' A Sen-Yates-Grundy estimate that comes out negative is treated the same way:
#' a failure of the estimator on an unlucky sample, not a variance.
#'
#' @section Confidence intervals:
#' Intervals use Student's t with the design's degrees of freedom — the number
#' of primary sampling units minus the number of strata — rather than the
#' normal distribution (Korn and Graubard 1999). The difference is negligible
#' with hundreds of units and decisive with a handful: at four clusters a
#' normal interval covers about 87% where it claims 95%, and the t interval
#' restores most of that. The degrees of freedom used are reported as `df`;
#' pass `df = Inf` for the normal interval.
#'
#' Units taken with certainty count in neither number. They are in every
#' sample and carry no variance, and counting them made the interval too
#' narrow. With eight certain units among ten, systematic PPS reported 9
#' degrees of freedom where the variance rests on two units, and its interval
#' covered 79%. A stratum or interval with no other unit drops out of the
#' count of strata. With no unit below certainty the variance is 0 and `df`
#' is `Inf`. [as_svydesign()] hands certain units to `survey` in a form that
#' makes `survey::degf()` give the same count, except for a census, where it
#' gives `n - 1`.
#'
#' An estimate whose variance is 0 is exact and gets a zero-width interval
#' whatever `df` is. Otherwise a design that leaves 0 degrees of freedom, such
#' as Poisson sampling that drew one row, gives a standard error but no
#' interval, and `note` says why. `df` set by hand must be at least 1. A
#' proportion of 0 or 1 is the exception to the first rule; see
#' "Proportions" in [ht_mean()].
#'
#' The t interval assumes the estimate is close to normally distributed over
#' repeated samples. When `y / pi` is skewed and the sample small it is not,
#' and the interval covers less often than `level` says, even where the
#' variance estimate is close to unbiased. In 2,000 draws with `n = 30` from
#' 240 rows in proportion to a size whose coefficient of variation was 0.66,
#' with `y` close to proportional to size, the 95% interval for the total
#' covered 90% of the time under systematic PPS and 94% under Poisson PPS. The
#' mean with `estimator = "ht"`, which [ht_mean()] recommends in that case, is
#' the total divided by `N` and covered as often. The default Hajek mean
#' covered 91% under both methods. Skew is one reason. The Hajek mean also has
#' a ratio bias, here 1.5% of the mean under systematic PPS and 1.8% under
#' Poisson PPS, and its estimated variance averaged 0.89 and 0.88 times the
#' variance of the mean over the draws. Skew lowers coverage under equal
#' probabilities too. A simple random sample of 30 from 600 lognormal values
#' with a coefficient of variation of 1.5 covered 87%. A larger sample brings
#' the coverage closer to `level`. The audit-sampling article checks a bound's
#' coverage by drawing the design many times, which is how to check it on a
#' frame of your own.
#'
#' `alternative = "less"` gives a one-sided upper bound, the figure an auditor
#' signs off against, and `"greater"` a lower bound. The other end of `ci` is
#' then `-Inf` or `Inf`, or 0 or 1 for a proportion, and the printout labels
#' the bound. A one-sided bound at `level` is the end of a two-sided interval
#' at `1 - 2 * (1 - level)`, so the 95% upper bound is the upper end of the
#' 90% interval, which `level = 0.90` also gives.
#'
#' @section Rows the design cannot reach:
#' Rows with inclusion probability 0, such as rows past `max_items`, outside
#' a region or time window, dropped by `na_rm` or in a stratum allocated no
#' rows, can never be drawn, so a total covers the other rows only.
#' [draw()] warns about some of them by name. The estimate keeps their
#' number in `unreachable` and prints it on a line of its own, since a sample
#' saved and read back, or drawn with the warning muffled, would otherwise
#' give no sign of them. The design effect is measured against a simple
#' random sample of the rows the design can reach; see [deff()].
#'
#' @section An empty sample:
#' A design of random size, such as Poisson sampling or a systematic sample
#' whose random start falls past the last row, can draw nothing. `ht_total()`
#' then returns a total of 0, which keeps the estimator unbiased over repeated
#' draws, with `df` 0, the variance, standard error and interval `NA`, and a
#' note that the sample is empty. [ht_mean()] refuses the Hajek mean of an
#' empty sample, which is 0 / 0; `estimator = "ht"` gives 0. An empty sample
#' from a design that gives every row a probability of 0, such as one with
#' `n = 0`, is refused, and so is any empty sample in [as_svydesign()].
#'
#' @section Domains:
#' `by` estimates for each level of one or more columns — sites, regions,
#' months — without subsetting the sample first. Subsetting a sample and
#' treating the piece as its own sample gets the variance wrong, because the
#' number of rows that happen to fall in a domain is itself random. Here each
#' domain's total is estimated from `y * (row in domain)` over the whole sample,
#' so the same design and the same variance machinery apply (Särndal, Swensson
#' and Wretman 1992, section 10.3).
#'
#' Domains come out in key order: a factor's levels, numbers and dates in
#' sequence, and text sorted byte by byte as in the C locale, the same in every
#' session. A domain with no sampled row is left out, as `survey::svyby()`
#' leaves it out.
#'
#' A stratum or interval with a single sampled row stops a domain's variance,
#' as it stops the whole sample's, unless it holds no unit of the domain. That
#' is read from the `by` columns of the frame stored with the sample, so it
#' needs them in the frame, with the same values as in the sample. A domain
#' made of strata taken whole is then exact, with a zero-width interval. A
#' lonely stratum whose one sampled row lies outside the domain still stops
#' it when other units of the stratum belong to the domain, because their
#' variation went unmeasured. A frame row whose `by` value is missing may
#' belong to any domain, so a lonely stratum holding one stops every domain.
#'
#' A domain's Hajek mean ([ht_mean()]) needs sampled rows in at least two
#' primary sampling units, rows or clusters. Its linearised residuals sum to
#' zero inside the unit that holds the whole domain, so with one unit every
#' estimator gives a standard error of about 0, and `survey` does the same. Such
#' a domain gets no standard error, with a note. When stage one of a cluster
#' design takes every cluster, the analytic estimator's units are rows, since
#' each cluster is then in every sample and only its rows were drawn at random.
#' The jackknife still deletes whole clusters, so a domain inside one cluster
#' gets no standard error from it, whether `variance = "jackknife"` asks for it
#' or `"auto"` turns to it after the analytic estimator declines. Rows taken
#' with certainty count as one unit, since every estimator holds them fixed and
#' `as_svydesign()` hands them to `survey` together, so a domain whose sampled
#' rows were all taken with certainty gets no standard error either, unless
#' every row of it that the design could reach is certain, which makes its mean
#' exact. A domain total, and the `estimator = "ht"` mean, keep the standard
#' error of 0 their estimators give such a domain, since those estimators are
#' unbiased over samples, and a note says the interval has no width because the
#' sampled rows were all certain. A domain with a handful of sampled rows has a
#' standard error that is itself unreliable, and the interval covers less often
#' than `level` says. In one simulation of a skewed variable, a 95% interval for
#' the mean of a domain with two or three sampled rows covered 65% of the time,
#' and 85% with four or five.
#'
#' A sample grouped with `dplyr::group_by()` is estimated as a whole, with a
#' warning of class `drawn_grouped_df`; the groups play no part. Use `by`.
#'
#' The strata, clusters and other pieces the variance reads from the frame
#' are worked out once for all the domains. For simple random, reservoir,
#' spatial, stratified and temporal samples the analytic variances of all
#' the domains come from one pass over the sample, in time that grows with
#' the number of sampled rows rather than with rows times domains. A domain
#' with units in a stratum or interval of one sampled row, and every domain
#' under `variance = "jackknife"`, is estimated on its own.
#'
#' @section Contrasts:
#' `contrast` weighs the domain estimates of `by` and gives their weighted
#' sum, such as the difference between two sites' totals or means, with a
#' standard error, an interval and `df` as for any other estimate. Each
#' domain's estimate is the total, over the whole sample, of a variable that
#' is 0 outside the domain: `y` for a total, the linearised residual for a
#' Hajek mean and `y / N_d` for a Horvitz-Thompson mean. The weighted sum of
#' the estimates is the total of the same weighted sum of those variables, so
#' one run of the design's variance estimator gives its variance, with the
#' covariances between domains included. For simple random, stratified,
#' cluster and multistage samples the standard error equals that of
#' `survey::svycontrast()` applied to `survey::svyby(..., covmat = TRUE)`.
#'
#' The interval is symmetric, for a proportion too, since a difference of
#' proportions can be negative. Domains left out of `contrast` have a weight
#' of 0. A name that is not a domain with a sampled row is refused, and so is
#' a contrast whose weights are all 0. When a Hajek mean that the contrast
#' weighs rests on one primary sampling unit, the contrast gets no standard
#' error, for the reason given under "Domains".
#'
#' @section Ratio estimation:
#' `ratio` names a column `x` of the frame, and the total of `y` is then
#' estimated by the ratio estimator `sum(y / pi) / sum(x / pi) * X`, where
#' `X` is the total of `x` over the frame rows the design can reach, read
#' from the frame stored with the sample, as [frame_totals()] reads it.
#' When `y` is close to proportional to `x`, such as an audited value and
#' the book value it was drawn on, the residuals `y - R x` vary far less
#' than `y`, and the estimate is more precise than the Horvitz-Thompson
#' total. Its variance is `X^2` times that of the
#' ratio from [ht_ratio()], estimated from the residuals
#' `X (y - R x) / X_hat` with the design's own estimator, and it equals
#' `predict(survey::svyratio(~y, ~x, design), total = X)` for the designs
#' [as_svydesign()] maps with identical standard errors. The sampled rows'
#' values of `x` come from the frame too. A value of `x` missing from a
#' frame row the design can reach is refused, since `X` is then unknown,
#' and so is `ratio` with `by`. The result holds the ratio as `ratio`, the
#' column as `x` and `X` as `frame_total`, and prints them.
#'
#' The ratio estimator is biased, by an amount of order `1 / n`, and its
#' design effect compares it with the same estimator from a simple random
#' sample of the same size. Calibration in `survey`, with the totals from
#' [frame_totals()], covers several auxiliary columns at once.
#'
#' @section Several variables:
#' `y` may name several columns, such as `c("spend", "visits")`. The result
#' is then a `drawn_by` table with a row for each variable, or for each
#' variable and domain with `by`, led by a `variable` column. Each row holds
#' what a call for that variable alone gives: the same estimate, standard
#' error, interval and method, with the same refusals for a missing or
#' infinite value, named by its column. Notes that hold for every variable
#' are printed once, and the others after the variable's name.
#'
#' `vcov()` of the table gives the covariances between the variables'
#' estimates as well as their variances. Every variance estimator here is a
#' quadratic form in the variable it totals, so the covariance of two
#' estimates whose variables are `z_a` and `z_b` is
#' `(V(z_a + z_b) - V(z_a) - V(z_b)) / 2`, one more run of the same
#' estimator. For a total these variables are the `y` columns, and for a
#' Hajek mean their linearised residuals. For the designs [as_svydesign()]
#' maps with identical standard errors, the matrix equals
#' `vcov(survey::svytotal(~a + b, design))`, or that of `survey::svymean()`
#' for means. With `by`, the covariances between the variables within each
#' domain are estimated, and those between domains are not, as for a `by`
#' table of one variable. A covariance is `NA` when either
#' variance is missing, or when the two variances, or the variance of their
#' sum, did not come from one estimator, as when the design's own declined
#' for one and the jackknife stood in.
#'
#' A `by` column named `variable` is refused, and so is `contrast`. The
#' table has no design effect.
#'
#' @section Categories:
#' A factor or character column named as `y`, or a factor as long as
#' `sample`, is split into a 0/1 indicator for each of its levels:
#' `ht_total()` gives the estimated number of frame rows at each level, and
#' [ht_mean()] the share of each, with a proportion's interval. The result
#' is the table of "Several variables" with a row for each level, or each
#' level and domain with `by`, led by a `level` column in place of
#' `variable`, and `vcov()` holds the covariances between levels. The
#' levels are a factor's levels, unused ones included, and the values of a
#' character column sorted byte by byte. A missing value is a missing `y`.
#' For the designs [as_svydesign()] maps with identical standard errors, the
#' estimates and `vcov()` equal those of `survey::svytotal(~f, design)` and
#' `survey::svymean(~f, design)`. A character vector given as `y` is read
#' as column names, so pass categories held in a vector as a factor. A
#' `by` column named `level` is refused, and so is `contrast`; the
#' indicator of one level, such as `sample$f == "a"`, takes it.
#'
#' A single number as `y` stands for that value in every row:
#' `ht_total(sample, 1)` estimates the number of frame rows the design can
#' reach, and with `by` the number in each domain.
#'
#' @section Working with the result:
#' `coef()` gives the estimate, named after `y` when `y` is a column name,
#' `vcov()` its variance as a 1 by 1 matrix, and `confint()` its interval as
#' a matrix with a column for each end. At the estimate's own `level`,
#' `confint()` returns the interval the estimate holds. At another level it
#' forms the interval again on the design's degrees of freedom and on the
#' estimate's scale (`ci_scale`), so it gives what `level =` in `ht_total()`
#' or [ht_mean()] would have given. `survey::SE()` and `survey::cv()` work
#' through `coef()` and `vcov()`.
#'
#' `as.data.frame()` gives one row of `variable`, `n`, the estimate,
#' `variance`, `se`, `ci_lower`, `ci_upper`, `level`, `df`, `deff` and
#' `method`, so estimates of several variables can be bound with `rbind()`.
#' With the generics package installed, `generics::tidy()`, and so
#' `broom::tidy()`, gives `term`, `estimate` and `std.error`, with
#' `conf.low` and `conf.high` when `conf.int = TRUE`, at `conf.level`, which
#' is the estimate's own level unless given.
#'
#' A `by` table has the same methods. `coef()` names each domain as
#' `contrast` names it, `confint()` and `tidy()` give a row per domain,
#' `tidy()` with the `by` columns, and `as.data.frame()` drops the table's
#' class and attributes. `vcov()` holds the domains' variances. The
#' covariances between domains are not estimated, and its entries for them
#' are `NA`, except 0 for two domains of a [design_stratified()] sample
#' whose sampled rows share no stratum, since strata are sampled
#' independently. The standard error of a difference between domains comes
#' from `contrast`, not from `vcov()`. A table of
#' several variables names each row by its variable, then its domain, as in
#' `"spend . a"`, and its `vcov()` holds the covariances between variables
#' described under "Several variables". Selecting
#' columns of the table with `[` or `subset()` drops the attributes these
#' methods read, and the result prints as a plain data frame. Selecting rows
#' keeps them. A `drawn_contrast` has the same methods, with the estimate
#' named by its weights, as in `"a - b"`, and so does a ratio from
#' [ht_ratio()], named as `"y/x"`.
#'
#' @section Missing values and nonresponse:
#' `ht_total()` refuses a missing `y`, from a nonresponse or a measurement
#' that failed. A total over the rows with `y` present counts the others as
#' 0, so it is low by about the share of the weight they hold, the weighted
#' nonresponse rate, and the message gives that share.
#'
#' `ht_mean(na_rm = TRUE)` estimates the mean over the rows with `y`
#' present. They are a domain of the whole sample, as a `by` domain is: the
#' estimate is the Hajek mean over them, and its variance comes from the
#' linearised residuals over every sampled row, 0 for the rows left out,
#' with the design's own estimator and degrees of freedom.
#' `survey::svymean(na.rm = TRUE)` on [as_svydesign()] gives the same
#' estimate and standard error. With `by`, each domain's mean is over its
#' rows with `y` present, and a domain whose sampled rows all have `y`
#' missing has no mean, no row in the table and no place in `contrast`; the
#' note names it. [add_fieldwork()] joins results keyed by an id and leaves
#' `y` missing for a sampled row with none.
#'
#' That mean is unbiased for the frame's mean only if the values are missing
#' completely at random, with no relation between whether a row has a `y`
#' and its `y`.
#' When response rates differ between groups whose `y` differs, such as
#' sites, the rows with `y` present over-represent the groups that responded
#' more. A weighting-class adjustment corrects for that, under the weaker
#' assumption that response is unrelated to `y` within each group. Multiply
#' the `.weight` of each row with `y` present by its group's sum of
#' `.weight` over all its sampled rows, divided by the same sum over its rows
#' with `y` present, and estimate totals and means from [as_svydesign()]
#' with `survey`'s `na.rm = TRUE`. `survey` treats the adjusted weights as
#' fixed, so its standard errors leave out that the adjustment factors were
#' estimated from the sample. `ht_total()` and [ht_mean()] keep to `.prob`
#' and do not see the adjustment. The estimation article shows the steps.
#'
#' A unit that cannot be reached at all, rather than one that does not
#' answer, can be replaced from a reserve list drawn with the sample:
#' `reserve` in [design_simple()] and [design_spread()], then
#' [use_reserves()]. The estimates then describe the units that can be
#' reached.
#'
#' @section Which columns are read:
#' `ht_total()` and [ht_mean()] divide by `.prob`, the inclusion probabilities
#' [draw()] attached, find each sampled row's frame row through `.row`, and
#' read strata, clusters, time stamps and the other design columns from the
#' copy of the frame stored with the sample. Of the sample's own columns they
#' read `.prob`, `.row`, `y` and `by`, and `.weight` only to warn when it was
#' edited, so renaming, recoding or dropping a design column in the sample
#' changes nothing.
#'
#' `.weight` is not used in the estimate. A weight adjusted after the draw, for
#' nonresponse or by trimming, and written into `.weight` is ignored with a
#' warning of class `drawn_weight_edited`; [as_svydesign()] hands `.weight` to
#' `survey`, which is where adjusted weights are estimated from. A sample
#' whose `.prob` was changed or removed is refused. So is one whose design
#' gives the frame different inclusion probabilities in the current session
#' than it did at draw time, which a change of [sf::sf_use_s2()] does to a
#' [design_spatial()] sample: the variance is recomputed from the design and
#' would describe another one. A sample saved by drawn 0.2.0 has no `.row`
#' and records no probabilities for the frame, so its rows are matched by
#' position and it is refused when the design gives a sampled row a
#' probability other than its `.prob`.
#'
#' @param sample A data frame returned by [draw()] with `weights = TRUE`. See
#'   "Which columns are read".
#' @param y The variable to total: a column name, several column names, a
#'   numeric vector as long as `sample`, or a single number, which stands
#'   for that value in every row. A factor or character column, or a factor
#'   as long as `sample`, gives the count of each level. See "Several
#'   variables" and "Categories".
#' @param variance How to compute it. `"auto"` uses the design's own estimator
#'   (see "Variance") and falls back to the jackknife when that declines;
#'   `"analytic"` insists on the design's own estimator, returning `NA` with
#'   the reason in `note` rather than falling back; `"jackknife"` uses the
#'   jackknife, and returns `NA` with the reason in `note` for systematic and
#'   Poisson samples, where it does not apply; `"none"` skips it. The result
#'   reports which was used in `method`, and `"none"` when nothing could
#'   produce a figure.
#' @param level Confidence level for the interval.
#' @param by Optional column name(s) in `sample` defining domains. When given,
#'   the result is one row per domain. See "Domains". A column named like
#'   one of the table's own, such as `n` or `se`, is refused.
#' @param df Degrees of freedom for the interval. `NULL` uses the design's
#'   (see "Confidence intervals"); `Inf` gives a normal interval; otherwise a
#'   single number of 1 or more.
#' @param alternative `"two.sided"` for a confidence interval, `"less"` for a
#'   one-sided upper bound or `"greater"` for a lower bound, each at `level`.
#'   See "Confidence intervals".
#' @param contrast Optional weights over the `by` domains, as a named numeric
#'   vector such as `c(a = 1, b = -1)` for domain `a` less domain `b`. A name
#'   is the domain's value of a single `by` column, or the values of several
#'   joined by `" . "`, as in `"a . east"`, the way the notes of a `by` table
#'   name domains. Needs `by`. See "Contrasts".
#' @param ratio Optional name of a numeric column `x` of the frame, for the
#'   ratio estimator of the total, `sum(y / pi) / sum(x / pi)` times the
#'   frame's total of `x`. Not with `by`. See "Ratio estimation".
#'
#' @return A list with a `print()` method, holding:
#'   \describe{
#'     \item{`total`}{The Horvitz-Thompson total, `sum(y / pi)`.}
#'     \item{`variance`, `se`, `ci`, `level`, `alternative`, `df`}{Its
#'       estimated variance, standard error, confidence interval or one-sided
#'       bound, and the degrees of freedom the interval used. `NA` where the
#'       design supports no variance.}
#'     \item{`ci_scale`}{The scale the interval was formed on: `"linear"`
#'       for a total, and `"logit"` or `"beta"` for a proportion from
#'       [ht_mean()].}
#'     \item{`variable`}{The name of `y` when it is a column name, and
#'       `NULL` when it is a vector.}
#'     \item{`n`, `n_random`, `design`}{Rows used, those of them not taken
#'       with certainty, which the beta interval of a proportion counts as
#'       its sample size, and the design's type.}
#'     \item{`deff`}{The design effect — see [deff()].}
#'     \item{`method`}{Which estimator produced the variance. See "Variance".}
#'     \item{`note`}{Why a variance is missing, what approximation was used,
#'       or which fallback was taken. `NULL` when an exact estimator applied
#'       cleanly.}
#'     \item{`unreachable`}{Rows of the frame with inclusion probability 0,
#'       which the estimate does not cover; `NA` for a sample saved by drawn
#'       0.2.0. See "Rows the design cannot reach".}
#'     \item{`unavailable`}{For a sample from [use_reserves()] only, the
#'       number of those rows found unavailable. The estimate takes every
#'       frame row nobody visited as available; see "What the estimates
#'       describe" in [use_reserves()].}
#'   }
#'   With `ratio`, the list also holds `ratio`, the estimated ratio of `y`
#'   to `x`, `x`, the column's name, and `frame_total`, its total over the
#'   frame.
#'
#'   With `by`, a data frame of class `drawn_by` instead: one row per domain,
#'   with the domain columns, `n` (an integer), `total`, `variance`, `se`,
#'   `ci_lower`, `ci_upper` and `method`, and the level, alternative, scale,
#'   degrees of freedom, notes, unreachable count and `variable` as
#'   attributes. It prints without `variance`, which is the square of `se`.
#'   A `by` table has no design effect.
#'
#'   With `contrast`, a list of class `drawn_contrast` with a `print()`
#'   method, holding `contrast`, the weighted sum; `weights` and `estimates`,
#'   the weight and estimate of each domain it weighs; `what` (`"total"` or
#'   `"mean"`), `estimator` for a mean, and `by`; and `variable`,
#'   `variance`, `se`, `ci`, `level`, `alternative`, `df`, `n`, `n_random`,
#'   `ci_scale`, `design`, `method`, `note` and `unreachable` as above.
#'   `deff` is `NA`.
#'
#'   With several column names as `y`, a `drawn_by` table with a row for
#'   each variable, or each variable and domain, led by a `variable` column;
#'   see "Several variables". With a factor or character `y`, the same
#'   table with a row for each level, led by a `level` column; see
#'   "Categories".
#'
#'   Each has `coef()`, `vcov()`, `confint()`, `as.data.frame()` and
#'   `tidy()` methods; see "Working with the result".
#'
#' @references
#' Horvitz, D. G. and Thompson, D. J. (1952). A generalization of sampling
#' without replacement from a finite universe. *Journal of the American
#' Statistical Association*, 47, 663–685. \doi{10.1080/01621459.1952.10483446}
#'
#' Sen, A. R. (1953). On the estimate of the variance in sampling with varying
#' probabilities. *Journal of the Indian Society of Agricultural Statistics*,
#' 5, 119–127.
#'
#' Yates, F. and Grundy, P. M. (1953). Selection without replacement from
#' within strata with probability proportional to size. *Journal of the Royal
#' Statistical Society B*, 15, 253–261. \doi{10.1111/j.2517-6161.1953.tb00140.x}
#'
#' Hartley, H. O. and Rao, J. N. K. (1962). Sampling with unequal
#' probabilities and without replacement. *Annals of Mathematical Statistics*,
#' 33, 350–374. \doi{10.1214/aoms/1177704564}
#'
#' Deville, J.-C. (1999). Variance estimation for complex statistics and
#' estimators: linearization and residual techniques. *Survey Methodology*,
#' 25, 193–203.
#'
#' Matei, A. and Tillé, Y. (2005). Evaluation of variance approximations and
#' estimators in maximum entropy sampling with unequal probability and fixed
#' sample size. *Journal of Official Statistics*, 21, 543–570.
#'
#' Wolter, K. M. (2007). *Introduction to Variance Estimation*, 2nd ed.
#' Springer. \doi{10.1007/978-0-387-35099-8}
#'
#' Korn, E. L. and Graubard, B. I. (1999). *Analysis of Health Surveys*.
#' Wiley. \doi{10.1002/9781118032619}
#'
#' Särndal, C.-E., Swensson, B. and Wretman, J. (1992). *Model Assisted Survey
#' Sampling*. Springer. \doi{10.1007/978-1-4612-4378-6}
#'
#' @examples
#' set.seed(1)
#' pop <- data.frame(
#'   id = 1:200,
#'   site = rep(c("a", "b"), times = c(150, 50)),
#'   spend = round(stats::runif(200, 10, 500))
#' )
#'
#' s <- draw(pop, design_stratified("site", n = 40), seed = 1, weights = TRUE)
#' ht_total(s, "spend")
#'
#' sum(pop$spend)   # the truth
#'
#' # One estimate per site, from the same sample
#' ht_total(s, "spend", by = "site")
#' tapply(pop$spend, pop$site, sum)
#'
#' # How much more site a spent than site b
#' ht_total(s, "spend", by = "site", contrast = c(a = 1, b = -1))
#'
#' # Two variables at once, with the covariance between their totals
#' s$visits <- round(s$spend / 50) + 1
#' both <- ht_total(s, c("spend", "visits"))
#' both
#' vcov(both)
#'
#' @seealso [ht_mean()], [ht_ratio()], [ht_quantile()], [deff()],
#'   [joint_prob()], [inclusion_prob()]
#' @export
ht_total <- function(sample, y, variance = c("auto", "analytic", "jackknife",
                                            "none"), level = 0.95,
                     by = NULL, df = NULL,
                     alternative = c("two.sided", "less", "greater"),
                     contrast = NULL, ratio = NULL) {
  variance <- check_choice(variance,
                           c("auto", "analytic", "jackknife", "none"),
                           "variance")
  alternative <- check_choice(alternative, c("two.sided", "less", "greater"),
                              "alternative")
  check_contrast_by(contrast, by)
  check_ratio_by(ratio, by)
  if (several_names(y)) {
    return(estimate_several(sample, y, "total", variance, level, by, df,
                            alternative, contrast, ratio = ratio))
  }
  if (categorical(sample, y)) {
    return(estimate_levels(sample, y, "total", variance, level, by, df,
                           alternative, contrast, ratio = ratio))
  }
  parts <- ht_prepare(sample, y, level, df, na_rm = NULL)
  parts$ratio <- ratio_parts(parts, ratio)
  if (!is.null(by)) {
    return(estimate_by(parts, by, variance, level, df, what = "total",
                       alternative = alternative, contrast = contrast))
  }
  warn_grouped(sample, "ht_total")
  total_one(parts, variance, level, df, alternative)$result
}

#' One total, as ht_total() gives it without `by`
#'
#' The Horvitz-Thompson total, or with `parts$ratio` the ratio estimator of
#' the total. Returns what mean_one() returns.
#'
#' @noRd
total_one <- function(parts, variance, level, df, alternative, ctx = NULL) {
  if (!is.null(parts$ratio)) {
    return(ratio_total(parts, variance, level, df, alternative, ctx))
  }
  yv <- parts$y
  out <- estimate_one(parts, sum(yv / parts$pi), z = yv, variance, level, df,
                      what = "total", class = "drawn_ht", deff_y = yv,
                      alternative = alternative, ctx = ctx)
  if (identical(out$variance, 0) && length(yv) && all(yv == yv[1]) &&
      any(!is_certain(parts$pi))) {
    out$note <- paste(c(out$note, flat_note(yv[1])), collapse = " ")
  }
  list(result = out, z = yv, domain = NULL)
}

#' Variance, interval and design effect for one estimate
#'
#' `z` is the variable whose Horvitz-Thompson total has the estimate's
#' variance: `y` itself for a total, the linearised residual for a ratio.
#' `var_out`, when given, is a variance already settled, such as the decline
#' from `ratio_decline()`, and no estimator is run. `divide_by` is what a mean
#' divides its total by, for the design effect. `ctx` is a
#' `variance_context()` shared with other estimates from the same sample.
#' `jk_decline` is as `ht_variance_dispatch()` takes it.
#'
#' @noRd
estimate_one <- function(parts, est, z, variance, level, df, what, class,
                         deff_y = NULL, extra = list(), proportion = FALSE,
                         ci_method = "logit", alternative = "two.sided",
                         var_out = NULL, divide_by = parts$reach,
                         ctx = NULL, jk_decline = NULL) {
  var_out <- var_out %||% if (nrow(parts$sample)) {
    ht_variance_dispatch(parts$design, parts$units, parts$pop, parts$rows, z,
                         parts$pi, variance, ctx = ctx,
                         jk_decline = jk_decline)
  } else {
    empty_sample()
  }
  df <- df %||% design_df(parts$design, parts$units, parts$pop, parts$rows,
                          parts$pi)
  out <- finish_estimate(est, var_out, parts, level, df, what = what,
                         class = class, y = deff_y, proportion = proportion,
                         ci_method = ci_method, alternative = alternative,
                         divide_by = divide_by)
  for (nm in names(extra)) out[[nm]] <- extra[[nm]]
  out
}

#' Route to the requested variance estimator, falling back where allowed
#'
#' `units` holds the frame's copy of each sampled row, in the sample's order.
#' The jackknife reads the clustering and stratification columns off it, and
#' without them it would delete one row at a time across strata and overstate
#' the variance many times over. They come from the frame rather than the
#' sample, so a column renamed or recoded in the sample after the draw cannot
#' change which rows share a stratum or cluster.
#'
#' An estimator declines by returning `NA` with a note, or by raising a
#' condition of class `drawn_declined` (see `stop_declined()`), as the joint
#' probabilities of a design without a closed form do. Only that class is
#' caught. Any other error reaches the caller, so running out of memory or a
#' bug cannot pass for a decline and send the estimate to the jackknife.
#'
#' `domain` says which rows of the frame belong to the domain being
#' estimated: `NULL` for the whole sample, a logical vector over the frame, or
#' `NA` when the frame cannot say. A stratum with one sampled row and no unit
#' of the domain adds nothing to the domain's variance, so the estimators skip
#' it rather than declining.
#'
#' `ctx` is a `variance_context()` shared by the calls for one sample, or
#' `NULL` for an estimator to work out what it needs from the frame itself.
#'
#' `jk_decline`, when given, is the decline the jackknife gives in place of
#' a variance, from `linear_declines()`, and the jackknife is not run.
#'
#' @noRd
ht_variance_dispatch <- function(design, units, pop, rows, z, pi_i, variance,
                                 domain = NULL, ctx = NULL,
                                 jk_decline = NULL) {
  if (variance == "none") {
    return(list(variance = NA_real_, method = "none",
                note = "Variance not requested."))
  }
  if (variance == "jackknife") {
    jk <- jk_decline %||%
      jackknife_variance(design, units, pop, z, pi_i, domain, ctx)
    if (is.na(jk$variance)) {
      jk$method <- "none"
    } else if (jk$variance > 0) {
      jk$note <- paste0(jk$note, jackknife_inflation(design, pop, ctx))
    }
    return(jk)
  }

  # A negative Sen-Yates-Grundy estimate, a declining estimator and an
  # overflow are failures rather than variances. Each gets a reason instead
  # of a number that sqrt() and deff() would then have to guess about.
  a <- tryCatch(ht_variance(design, pop, rows, z, pi_i, domain, ctx),
                drawn_declined = function(e) {
                  list(variance = NA_real_, note = conditionMessage(e))
                })
  a$method <- a$method %||% "analytic"
  reason <- if (is.na(a$variance) && !is.nan(a$variance)) {
    a$note %||% "The design's own estimator returned no figure."
  } else if (!is.finite(a$variance)) {
    overflow_note()
  } else if (a$variance < 0) {
    paste0("The Sen-Yates-Grundy estimator returned a negative variance (",
           signif(a$variance, 3), "), which it can do on an unlucky sample. ",
           "There is no analytic figure to report.")
  }
  if (is.null(reason)) return(a)

  if (variance == "analytic") {
    return(list(variance = NA_real_, method = "none", note = reason))
  }

  jk <- jk_decline %||%
    jackknife_variance(design, units, pop, z, pi_i, domain, ctx)
  first <- sub("\n.*", "", reason, useBytes = TRUE)
  if (is.na(jk$variance)) {
    # The jackknife declined too. Say so, and keep its reason rather than
    # claiming a fallback that did not happen.
    return(list(variance = NA_real_, method = "none",
                note = paste0("No variance is available for this sample. ",
                              first,
                              if (!identical(jk$note, first)) {
                                paste0(" ", jk$note)
                              })))
  }
  jk$note <- paste0("The design's own estimator declined, so the jackknife ",
                    "was used instead. ", first, " ", jk$note)
  jk
}

# ---- variance context -------------------------------------------------------

#' A store for what the variance estimators read from the frame
#'
#' The stratum allocation, interval and cluster codes, group sizes, the
#' systematic walk, the certainty split, the spread neighbours, the
#' jackknife's strata and the joint probabilities depend on the design, the
#' frame and the sampled rows, and not on the variable being totalled.
#' `estimate_by()` runs an estimator once per domain, and each run worked all
#' of it out again from the whole frame: 200 domains of a stratified sample
#' from 100,000 rows took 3 seconds, nearly all of it rebuilding the strata.
#' One context is made per call and handed to every run, and each estimator
#' stores a piece there the first time it needs it, with `from_context()`.
#'
#' A context holds the pieces for one design, frame and set of sampled rows,
#' with the same inclusion probabilities. A certainty design keeps the context
#' of its `rest`, over the rows below the threshold, inside its own.
#'
#' @noRd
variance_context <- function() new.env(parent = emptyenv())

#' A piece of a variance context, worked out on first use
#'
#' `value` is evaluated only when `ctx` does not hold `name` yet. With no
#' context it is evaluated every time, so an estimator called without one
#' works out the piece itself.
#'
#' @noRd
from_context <- function(ctx, name, value) {
  if (is.null(ctx)) return(value)
  if (!exists(name, envir = ctx, inherits = FALSE)) {
    assign(name, value, envir = ctx)
  }
  get(name, envir = ctx, inherits = FALSE)
}

#' The context of a design nested in another, such as a certainty `rest`
#' @noRd
sub_context <- function(ctx, name) {
  if (is.null(ctx)) return(NULL)
  from_context(ctx, name, variance_context())
}

#' Decline the variance of a Hajek mean or a ratio that rests on one
#' sampling unit
#'
#' The linearised residual of a ratio, `(y - mean) / N_hat` over the domain
#' for a Hajek mean and `(y - R x) / X_hat` for a ratio of `y` to `x`, sums
#' to zero over the domain, weighted by `1 / pi`, and so inside any primary
#' sampling unit that holds the whole domain.
#' Every variance estimator then returns 0, or a rounding error away from it,
#' however much `y` varies. A domain of one sampled row, a domain inside one
#' sampled cluster and a Poisson sample of one row all reported a zero-width
#' interval. `survey` gives the same 0.
#'
#' Units are counted over the sampled rows in `member` as `sample_units()`
#' gives them: clusters or rows, with the units taken with certainty counted
#' together as one. The rows of a cluster that stage one was certain to take
#' are units of their own, since that cluster's rows were drawn at random.
#' The jackknife holds certain units fixed and every other estimator gives
#' them no variance, so a domain whose sampled rows are all certain gets a
#' variance of 0 however many there are.
#' The mean is exact, and a variance of 0 right, only when every unit of the
#' domain that the design can reach was taken with certainty. That is read
#' from the draw-time probabilities over `frame`, which marks the domain's
#' frame rows as `domain_frame()` does: `TRUE` for the whole sample, and `NA`
#' for a row, or for the whole frame, that the frame cannot place. `label`
#' names the domain in the note, `subject` replaces the opening "The domain
#' `label`" for a domain with no label, and `psu` takes `sample_units()`
#' worked out once for many domains. `estimate` names what is estimated, as
#' in "A Hajek mean's linearised residuals". Returns the decline, or `NULL`
#' when the variance can go ahead.
#'
#' With `jackknife = TRUE`, `psu` holds the units of `jackknife_units()`,
#' and the note speaks of the jackknife alone, since the analytic estimator
#' counts other units.
#'
#' @noRd
ratio_decline <- function(parts, member, frame = TRUE, label = NULL,
                          psu = sample_units(parts$design, parts$units,
                                             parts$pop, parts$rows,
                                             parts$pi),
                          subject = if (!is.null(label)) {
                            paste0("The domain `", label, "`")
                          }, estimate = "Hajek mean", jackknife = FALSE) {
  u <- psu[member]
  if (length(unique(u)) >= 2L) return(NULL)
  pi_all <- frame_pi(parts)
  if (certain_domain(parts, frame, pi_all)) return(NULL)
  if (length(u) && all(u == 0L)) {
    return(list(variance = NA_real_, method = "none",
                note = certain_only_note(subject, parts, frame, pi_all)))
  }
  # The jackknife deletes whole clusters even where the analytic estimator
  # takes the rows of a census of clusters as its units.
  unit <- unit_noun(parts$design, if (!jackknife) parts$pop)
  core <- paste0("A ", estimate, "'s linearised residuals sum to zero over ",
                 "it, so ",
                 if (jackknife) {
                   paste0("the jackknife, which deletes whole ", unit, "s,")
                 } else {
                   "every variance estimator"
                 },
                 " would give a standard error of about 0, whatever the ",
                 "spread of `y`.")
  note <- if (is.null(subject)) {
    paste0("The sample has one ", unit, ". ", core, " A standard error needs ",
           "at least two.")
  } else {
    paste0(subject, " has ",
           if (unit == "row") "one sampled row" else
             paste0("sampled rows in one ", unit, " only"), ". ", core,
           if (unit == "row") {
             " A standard error needs at least two sampled rows in the domain."
           } else {
             paste0(" A standard error needs the domain's sampled rows to ",
                    "span at least two ", unit, "s.")
           })
  }
  list(variance = NA_real_, method = "none", note = note)
}

#' The declines of a linearised estimate, for any estimator and for the
#' jackknife alone
#'
#' `ratio_decline()` over `psu`, the units of `sample_units()`, and over
#' `jk_psu`, those of `jackknife_units()`, which differ only where stage one
#' of a cluster design takes every cluster. `member`, `frame`, `label`,
#' `subject` and `estimate` are as `ratio_decline()` takes them. Returns a
#' list with `any`, the decline given in place of every variance, and
#' `jackknife`, the decline given in place of a jackknife variance only, as
#' `ht_variance_dispatch()` takes it. Each is `NULL` when the variance can
#' go ahead. With `variance = "jackknife"` only the jackknife's units count.
#'
#' @noRd
linear_declines <- function(parts, member, variance, frame = TRUE,
                            label = NULL,
                            subject = if (!is.null(label)) {
                              paste0("The domain `", label, "`")
                            }, estimate = "Hajek mean",
                            psu = sample_units(parts$design, parts$units,
                                               parts$pop, parts$rows,
                                               parts$pi),
                            jk_psu = jackknife_units(parts, psu, variance)) {
  if (variance == "none") return(list())
  jk <- function() {
    if (!is.null(jk_psu)) {
      ratio_decline(parts, member, frame, label, jk_psu, subject, estimate,
                    jackknife = TRUE)
    }
  }
  if (variance == "jackknife" && !is.null(jk_psu)) return(list(any = jk()))
  every <- ratio_decline(parts, member, frame, label, psu, subject, estimate)
  list(any = every, jackknife = if (is.null(every)) jk())
}

#' Each sampled row's unit as the jackknife deletes it, where that differs
#' from `psu`
#'
#' A cluster design whose stage one takes every cluster has the sampled rows
#' as the units of its analytic estimator, as `clusters_all_taken()` sets
#' out, but the jackknife still deletes whole clusters. `NULL` when
#' `variance` never runs the jackknife, or when its units are those of
#' `psu`, from `sample_units()`.
#'
#' @noRd
jackknife_units <- function(parts, psu, variance) {
  if (!variance %in% c("auto", "jackknife")) return(NULL)
  jk <- sample_units(parts$design, parts$units, parts$pop, parts$rows,
                     parts$pi, jackknife = TRUE)
  if (identical(jk, psu)) NULL else jk
}

#' Why a domain whose sampled rows are all certain gets no variance
#'
#' Every estimator holds those rows fixed, so each gives 0, while the mean
#' still changes with how many of the domain's other rows a sample takes.
#' `subject` is as `ratio_decline()` takes it, `NULL` for the whole sample.
#' The note says the design could have drawn other rows of the domain only
#' when the frame's probabilities `pi_all`, from `frame_pi()`, show a row
#' below certainty that `frame` places in the domain.
#'
#' @noRd
certain_only_note <- function(subject, parts, frame,
                              pi_all = frame_pi(parts)) {
  whole <- is.null(subject)
  known <- could_draw_others(pi_all, frame)
  paste0(
    if (whole) "Every sampled row was taken with certainty" else
      paste0(subject, " has sampled rows taken with certainty only"),
    if (known) {
      paste0(", and the design could have drawn other rows",
             if (!whole) " of it", " in a different sample")
    } else {
      paste0(", and the frame does not show whether the design could have ",
             "drawn others")
    },
    ". Every variance estimator holds certain rows fixed, so each would ",
    "give a standard error of 0, whatever the spread of `y`. A standard ",
    "error needs a sampled row", if (!whole) " of the domain",
    " below certainty.")
}

#' Whether the design could have drawn rows of a domain below certainty
#'
#' `TRUE` when the frame's probabilities `pi_all` show a row the design can
#' reach, below certainty, that `frame` places in the domain. `FALSE` when
#' there is none, or the probabilities or the domain's rows are unknown.
#'
#' @noRd
could_draw_others <- function(pi_all, frame) {
  !is.null(pi_all) &&
    any(reachable(pi_all) & !(is_certain(pi_all) %in% TRUE) & frame %in% TRUE)
}

#' Domains whose standard error of 0 comes from certain rows only
#'
#' For a domain total or a Horvitz-Thompson domain mean. Every sampled row of
#' such a domain is in a unit taken with certainty, which every variance
#' estimator holds fixed, so its variance is 0, while the design could have
#' drawn other rows of it. The estimator is unbiased over samples, so the
#' estimate keeps its variance, and `certain_total_note()` says why it is 0.
#' `variances` holds each domain's variance. Returns positions in
#' `dom$levels_in`.
#'
#' @noRd
certain_only_domains <- function(parts, dom, variances) {
  pi_all <- frame_pi(parts)
  if (is.null(pi_all)) return(integer(0))
  psu <- sample_units(parts$design, parts$units, parts$pop, parts$rows,
                      parts$pi)
  which(vapply(seq_along(dom$levels_in), function(j) {
    u <- psu[dom$idx[[j]]]
    length(u) > 0L && all(u == 0L) && is.finite(variances[[j]]) &&
      could_draw_others(pi_all, domain_frame(dom, j))
  }, logical(1)))
}

#' Why the domains of `certain_only_domains()` have a standard error of 0
#' @noRd
certain_total_note <- function(domains) {
  many <- length(domains) > 1L
  paste0(
    "The domain", if (many) "s", " ", quote_labels(domains),
    if (many) " have" else " has", " sampled rows taken with certainty ",
    "only, and the design could have drawn other rows of ",
    if (many) "them" else "it", " in a different sample. Every variance ",
    "estimator holds certain rows fixed, so the standard error is 0 and the ",
    "interval has no width, though the estimate varies from sample to ",
    "sample. Measuring that variation needs a sampled row of ",
    if (many) "each" else "the", " domain below certainty.")
}

#' Whether every frame row of a domain the design can reach was certain
#'
#' Read from the frame's probabilities `pi_all`, from `frame_pi()`, over
#' `frame`, which marks the domain's frame rows as `domain_frame()` does.
#' Then every such row is in every sample, and an estimate over the domain
#' is exact. A row the frame cannot place, or a whole frame that cannot say
#' (`NA`), may belong to the domain and is counted in it, so a domain the
#' frame cannot place is exact only when every row the design can reach is
#' certain, as in a census. `FALSE` when the probabilities are unknown.
#'
#' @noRd
certain_domain <- function(parts, frame, pi_all = frame_pi(parts)) {
  if (is.null(pi_all)) return(FALSE)
  # A conditional sample's unselected clusters have no recorded
  # probability, and were not taken with certainty.
  reach <- reachable(pi_all) & (frame | is.na(frame))
  !anyNA(pi_all[reach]) && all(is_certain(pi_all[reach]))
}

#' The inclusion probability of every frame row
#'
#' The draw-time probabilities the sample records. A sample saved by drawn
#' 0.2.0 records none, so they are worked out again from the design, as
#' `ratio_parts()` does. `NULL` for such a sample whose design has no closed
#' form.
#'
#' @noRd
frame_pi <- function(parts) {
  parts$pi_all %||% tryCatch(exact_inclusion(parts$design, parts$pop),
                             drawn_declined = function(e) NULL)
}

#' Each sampled row's primary sampling unit, as the variance sees it
#'
#' Clusters for a cluster or multistage design, as the jackknife deletes
#' them, the replicates of a systematic design with several starts, and
#' otherwise rows. A cluster design whose stage one takes every cluster has
#' rows as its units, each cluster a stratum of them, as
#' `clusters_all_taken()` sets out. Under a certainty design the rows below
#' the threshold are grouped as `rest` groups them. A unit whose every
#' sampled row is certain, given the sampled rows' inclusion probabilities
#' `pi`, is in every sample and adds nothing to a variance: the jackknife
#' holds such units fixed and `as_svydesign()` hands them to `survey` as one
#' unit. They share the code 0 here, and every other unit has a positive
#' integer code. `pop` is the frame and `rows` the sampled frame rows, which
#' place a systematic sample's rows on its walk. With `jackknife = TRUE` the
#' clusters of a design that takes every cluster stay the units, as the
#' jackknife deletes them.
#'
#' @noRd
sample_units <- function(design, units, pop, rows, pi, jackknife = FALSE) {
  psu <- design_units(design, units, pop, rows, jackknife)
  code <- match(psu, unique(psu))
  code[!(psu %in% psu[!is_certain(pi)])] <- 0L
  code
}

#' Each sampled row's primary sampling unit under the design
#'
#' `sample_units()` without the units taken with certainty grouped. Under a
#' certainty design each row at or above the threshold is a unit of its own.
#'
#' @noRd
design_units <- function(design, units, pop, rows, jackknife = FALSE) {
  if (replicated(design)) {
    return(systematic_replicates(design, systematic_positions(design, pop),
                                 rows))
  }
  if (!jackknife && clusters_all_taken(design, pop)) {
    return(seq_len(nrow(units)))
  }
  if (!inherits(design, "drawn_design_certainty")) {
    return(jackknife_groups(design, units, pop))
  }
  v <- plain_number(units[[design$above]])
  below <- !is.na(v) & v < design$threshold
  out <- -seq_len(nrow(units))
  if (any(below)) {
    sp <- certainty_split(design, pop)
    out[below] <- design_units(design$rest, units[below, , drop = FALSE],
                               sp$data[sp$rest, , drop = FALSE],
                               match(rows[below], sp$keep[sp$rest]),
                               jackknife)
  }
  out
}

#' Does stage one of an equal-probability cluster design take every cluster?
#'
#' Then every cluster is in every sample, and so is a stratum of its own
#' whose units are its sampled rows, as `cluster_units()` lays out a cluster
#' taken with certainty under `size`. Nothing varies between clusters, and
#' only the variation within them is left to measure. `pop` is the frame.
#'
#' @noRd
clusters_all_taken <- function(design, pop) {
  inherits(design, c("drawn_design_cluster", "drawn_design_multistage")) &&
    is.null(design$size) &&
    design$n_clusters >= count_clusters(design, pop)$total
}

#' What a design's primary sampling unit is called in a message
#'
#' A row for a cluster design whose stage one takes every cluster of the
#' frame `pop`, when `pop` is given.
#'
#' @noRd
unit_noun <- function(design, pop = NULL) {
  clustered <- c("drawn_design_cluster", "drawn_design_multistage")
  if (inherits(design, clustered)) {
    taken <- !is.null(pop) && clusters_all_taken(design, pop)
    return(if (taken) "row" else "cluster")
  }
  if (replicated(design)) return("replicate")
  if (inherits(design, "drawn_design_certainty") &&
      (inherits(design$rest, clustered) || replicated(design$rest))) {
    return("primary sampling unit")
  }
  "row"
}

#' The reason given for a variance too large to represent
#'
#' Squaring `y / pi` passes the largest double, about `1.8e308`, once the
#' values pass about `1e154`, and the sum comes out infinite or `NaN`. The
#' analytic estimators and the jackknife give the same note, so a fallback
#' from one to the other states it once.
#'
#' @noRd
overflow_note <- function() {
  paste0("The variance overflowed, because squaring `y / pi`, or totals ",
         "built from it, passes the largest number R can hold. Rescale `y`, ",
         "to thousands for example, and estimate again.")
}

#' Degrees of freedom for a design's confidence interval
#'
#' Primary sampling units minus strata, the usual rule (Korn and Graubard
#' 1999), counting only units that could have been left out. A unit taken with
#' certainty is in every sample, so it carries no variance and no degree of
#' freedom: the units `design_weighted()` and `design_spread(size =)` take with
#' certainty, strata and intervals taken whole, and the rows above a
#' certainty design's threshold. A stratum holding none of the other units
#' drops out of the count of strata. Counting them put eight certain units of
#' ten at 9 degrees of freedom where the same selection built with
#' `design_certainty()` had 1, and the t interval covered 79%.
#'
#' A cluster counts when any of its sampled rows is below certainty. A
#' two-stage design that takes every cluster, but not every row in them, has
#' the number of clusters less one. With `size`, a cluster taken with
#' certainty is a stratum whose units are its sampled rows, as
#' `cluster_units()` lays it out.
#'
#' With no unit below certainty the variance is exactly 0 and the result is
#' `Inf`. An empty sample, and a certainty design whose `rest` drew none of the
#' rows below the threshold, have no variance to build an interval on and
#' get 0. A systematic design with `n_starts` of 2 or more has the number of
#' starts less one, the degrees of freedom of its random group variance.
#'
#' `as_svydesign()` hands each group of certain units to `survey` as one
#' primary sampling unit in a stratum of its own, so `survey::degf()` gives the
#' same count. Strata, those of a stratified or spread design or a temporal
#' design's intervals, and clusters are read from `units`, the frame's copy
#' of the sampled rows; `pi_i` holds their inclusion probabilities.
#'
#' @noRd
design_df <- function(design, units, pop, rows, pi_i) {
  if (inherits(design, "drawn_design_certainty")) {
    sp <- certainty_split(design, pop)
    free <- !(rows %in% sp$keep[sp$take])
    if (!any(free)) return(if (length(sp$rest)) 0 else Inf)
    return(design_df(design$rest, units[free, , drop = FALSE],
                     sp$data[sp$rest, , drop = FALSE],
                     match(rows[free], sp$keep[sp$rest]), pi_i[free]))
  }
  n <- nrow(units)
  if (n == 0L) return(0)
  if (replicated(design)) {
    # The random group variance has one degree of freedom fewer than the
    # number of starts, counting a replicate that drew no rows.
    return(if (any(!is_certain(pi_i))) systematic_starts(design) - 1 else Inf)
  }
  if (inherits(design, "drawn_design_multistage") && !is.null(design$size)) {
    cu <- cluster_units(design, units, pop)
    random <- cu$psu %in% cu$psu[!is_certain(pi_i)]
    if (!any(random)) return(Inf)
    return(max(length(unique(cu$psu[random])) -
                 length(unique(cu$stratum[random])), 0))
  }
  psu <- switch(design_type(design),
    cluster = ,
    multistage = cluster_codes(units[[design$clusters]]),
    seq_len(n)
  )
  stratum <- switch(design_type(design),
    stratified = ,
    spread = ,
    weighted = if (!is.null(design$strata)) {
      as.integer(group_key(units, design$strata))
    },
    temporal = temporal_bucket(design, units),
    NULL
  ) %||% rep("all", n)
  random <- psu %in% psu[!is_certain(pi_i)]
  if (!any(random)) return(Inf)
  max(length(unique(psu[random])) - length(unique(stratum[random])), 0)
}

#' The variance of an empty sample
#'
#' A design of random size, such as Poisson sampling or a systematic one whose
#' start falls past the last row, can draw nothing. The Horvitz-Thompson
#' estimate is then 0, which keeps it unbiased over repeated draws, but one
#' empty draw has no spread to measure.
#'
#' @noRd
empty_sample <- function() {
  list(variance = NA_real_, method = "none", note = paste0(
    "The sample is empty. The design could have drawn rows, but this draw ",
    "took none, so the estimate is 0 and has no variance. A design with a ",
    "fixed sample size, or a larger expected one, avoids this."))
}

#' @noRd
ht_variance <- function(design, data, rows, y, pi_i, domain = NULL,
                        ctx = NULL) UseMethod("ht_variance")

#' Sen-Yates-Grundy, for fixed-size designs with closed-form joint
#' probabilities
#'
#' The designs in the package that select by simple random sampling within
#' groups have methods of their own built on `srs_variance()` and
#' `two_stage_variance()`, which give the same figure in linear time and
#' memory. What reaches this method is a design with a joint matrix and no such
#' form, or one with no joint probabilities at all, whose `joint_inclusion()`
#' declines.
#'
#' The joint probabilities and the sums over pairs are n x n matrices of
#' doubles, about eight of them live at once with `syg_variance()`. Past
#' `pair_limit()` bytes projected, about 1 GB or 4,000 sampled rows, the
#' estimator declines with the size it would need, before anything is
#' allocated. Linux can stop R for want of memory before an allocation error
#' is raised, so waiting for one is no guard. A design with no joint
#' probabilities declines for that reason at any size, so the joint
#' probabilities of two rows are asked for first. The joint matrix is kept in
#' `ctx`, so the domains of one sample share it.
#'
#' @noRd
ht_variance.default <- function(design, data, rows, y, pi_i, domain = NULL,
                                ctx = NULL) {
  n <- length(rows)
  bytes <- 8 * 8 * as.numeric(n)^2
  if (bytes > pair_limit()) {
    joint_inclusion(design, data, rows[1:2])
    n_text <- format(n, big.mark = ",")
    stop_declined(paste0(
      "The Sen-Yates-Grundy estimator would need about ", format_gb(bytes),
      " of memory for its ", n_text, " x ", n_text,
      " matrices.\nUse variance = \"auto\" to fall back to the jackknife."))
  }
  pij <- from_context(ctx, "joint", joint_inclusion(design, data, rows))
  if (length(rows) < 2L) {
    return(list(variance = NA_real_,
                note = "A variance needs at least two sampled rows."))
  }
  syg_variance(y, pi_i, pij)
}

#' The variance of a sample whose rows were all taken with certainty
#'
#' Every such row is in every possible sample, so the total is known exactly.
#' `method` names the estimator that found this, or is left unset for the
#' design's own exact one.
#'
#' @noRd
all_certain <- function(method = NULL) {
  out <- list(variance = 0, note = paste0(
    "Every sampled row was taken with certainty, so the total is exact ",
    "rather than estimated."))
  out$method <- method
  out
}

#' The Sen-Yates-Grundy sum over pairs of sampled rows
#'
#' Kept as written, over the full joint matrix, as the reference the closed
#' forms below are tested against.
#'
#' @noRd
syg_variance <- function(y, pi_i, pij) {
  yk <- y / pi_i
  d <- outer(yk, yk, "-")^2
  num <- outer(pi_i, pi_i) - pij
  w <- num / pij
  w[!is.finite(w)] <- 0                 # a zero joint probability contributes nothing
  diag(w) <- 0
  list(variance = 0.5 * sum(w * d), note = NULL)
}

#' Variance of a total under simple random sampling within groups
#'
#' For a design that takes a simple random sample of `n_g` of the `N_g` rows
#' in each group, independently across groups, the Sen-Yates-Grundy sum comes
#' to `sum(N_g^2 * (1 - n_g / N_g) * s_g^2 / n_g)`, with `s_g^2` the variance
#' of `z` over the sampled rows of group `g`. This computes it in that form,
#' in time and memory linear in the rows, where the sum over pairs held
#' several n x n matrices: about 1.4 GB for a stratified sample of 4,000 rows.
#'
#' `group` is each sampled row's position in `n_g` and `N_g`. A group taken
#' whole adds exactly 0, a group of one row included. A group with one sampled
#' row from several has no pair of rows to compare and adds 0, as it does in
#' the sum over pairs; callers refuse it first with `lonely_note()` where it
#' matters. `z` is whatever is being totalled: `y`, `y` times a domain's
#' indicator, or a Hajek mean's linearised residual. The probability is the
#' same for every row of a group, so the formula holds for all three. An
#' integer `z` is summed as double, where `rowsum()` would overflow to `NA`.
#'
#' @noRd
srs_variance <- function(z, group, n_g, N_g) {
  z <- as.numeric(z)
  live <- sort(unique(group))
  g <- match(group, live)
  m <- tabulate(g, length(live))
  n <- as.numeric(n_g)[live]
  N <- as.numeric(N_g)[live]
  use <- m >= 2L & n < N
  if (!any(use)) return(0)
  mu <- rowsum(z, g)[, 1L] / m
  ss <- rowsum((z - mu[g])^2, g)[, 1L]
  sum((N^2 * (1 - n / N) * ss / ((m - 1) * n))[use])
}

#' Variance of a total from a two-stage sample
#'
#' `a` of `A` clusters by simple random sampling, then `m_i` of the
#' `sizes[i]` rows of each selected cluster `i`. The unbiased estimator is
#' `A^2 * (1 - a / A) * s_t^2 / a + (A / a) * sum(N_i^2 * (1 - m_i / N_i) *
#' s_i^2 / m_i)`, with `s_t^2` the variance of the estimated cluster totals
#' `N_i * mean(z_i)` and `s_i^2` the variance of `z` within cluster `i`. With
#' an equal take it is the Sen-Yates-Grundy sum for this design, computed
#' without the n x n joint matrix. Selecting every cluster leaves nothing
#' between them to vary, and a cluster taken whole adds nothing within it.
#'
#' `cluster` is each sampled row's cluster code, indexing `sizes`, and each
#' cluster's take `m_i` is the number of its rows in the sample. The take may
#' depend on which clusters were selected, as in a sample weighted
#' conditional on them: given the selection, the estimated cluster totals
#' vary by their within-cluster variance on top of the variance between
#' clusters, which brings the within term to `(A / a)^2` of the variances
#' within, and the estimator stays unbiased over every selection.
#'
#' @noRd
two_stage_variance <- function(z, cluster, a, A, sizes) {
  z <- as.numeric(z)
  live <- sort(unique(cluster))
  g <- match(cluster, live)
  N_i <- as.numeric(sizes)[live]
  m_i <- tabulate(g, length(live))
  totals <- N_i * rowsum(z, g)[, 1L] / m_i
  between <- if (a < A) A^2 * (1 - a / A) * stats::var(totals) / a else 0
  within <- srs_variance(z, g, m_i, N_i)
  between + A / a * within
}

#' Two-stage variance of a sample weighted conditional on its clusters
#'
#' For a balanced cluster sample, or a multistage one whose take depends on
#' the clusters selected (see `conditional_inclusion()`).
#' `two_stage_variance()` with each cluster's own take is unbiased for it.
#'
#' The sample must carry the conditional probabilities, `(a / A) * m_i /
#' N_i` with `m_i` the rows of cluster `i` in the sample. A balanced design
#' in the `rest` of a certainty design is weighted with its unconditional
#' probabilities, whose joint probabilities have no closed form, so that
#' declines. So does a sample from one cluster of several, and one with a
#' cluster that gave one row of several, whose variation within cannot be
#' measured.
#'
#' @noRd
conditional_variance <- function(design, cl, rows, y, pi_i) {
  code <- cl$code[rows]
  if (anyNA(code)) {
    return(list(variance = NA_real_,
                note = "Some sampled rows have no cluster label."))
  }
  k <- length(unique(code))
  if (k < 2L && design$n_clusters < cl$total && !all(is_certain(pi_i))) {
    return(list(variance = NA_real_, note = paste0(
      "A variance needs at least two clusters; this sample has ", k, ".")))
  }
  a <- design$n_clusters
  A <- cl$total
  sizes <- tabulate(cl$code, A)
  if (!weighted_on_selection(design, code, sizes, pi_i)) {
    no_joint_form(
      paste0("`", design_label(design), "`"),
      paste0("Its sample is weighted with unconditional probabilities, ",
             "which the two-stage estimator\ncannot use. draw(weights = ",
             "TRUE) weights the design on its own conditional on the\n",
             "clusters selected."), simulate = FALSE)
  }
  if (all(is_certain(pi_i))) return(all_certain())
  if (one_row_clusters(design, code, sizes, fixed = FALSE)) {
    return(list(variance = NA_real_, note = paste0(
      "With one row from a selected cluster of several, the variation ",
      "within clusters cannot be measured, and the two-stage estimator would ",
      "understate the variance.", fallback_note(a, A))))
  }
  list(variance = two_stage_variance(y, code, a, A, sizes), note = NULL)
}

#' Whether a sample is weighted conditional on the clusters selected
#'
#' Each sampled row's probability is then `a / A * m_i / N_i`, with `m_i`
#' the rows sampled from its cluster of `N_i`. draw() weights a design whose
#' take depends on the selection this way, but not when the design is a
#' certainty design's `rest`, which has unconditional probabilities.
#' `code` holds the sampled rows' cluster codes and `sizes` the rows of each
#' cluster.
#'
#' @noRd
weighted_on_selection <- function(design, code, sizes, pi_i) {
  live <- unique(code)
  g <- match(code, live)
  m <- tabulate(g, length(live))
  share <- design$n_clusters / length(sizes) * m / sizes[live]
  all(same_prob(pi_i, share[g]))
}

#' Whether a two-stage sample leaves the variation within clusters unmeasured
#'
#' A design with a fixed, equal take (`fixed`) leaves it unmeasured when the
#' take is one row and some cluster of the frame holds several; clusters of
#' one row each have no variation within them. A take conditional on the clusters selected leaves it
#' unmeasured when any selected cluster of several rows has one sampled row.
#' The two-stage estimators then decline, `variance = "auto"` falls back to
#' the delete-a-cluster jackknife, and `as_svydesign()` hands `survey` the
#' ultimate-cluster design that gives the same variance. `code` holds the
#' sampled rows' cluster codes and `sizes` the rows of each cluster.
#'
#' @noRd
one_row_clusters <- function(design, code, sizes, fixed) {
  if (fixed) {
    return(design$n %/% design$n_clusters == 1L && any(sizes > 1L))
  }
  live <- unique(code)
  m <- tabulate(match(code, live), length(live))
  any(m < 2L & m < sizes[live])
}

#' The variance of a simple random sample from one group of `N` rows
#'
#' Shared by the simple, reservoir and spatial designs, which differ only in
#' the `N` they draw `n` from. One sampled row has nothing to compare with
#' unless it is the whole group.
#'
#' @noRd
srs_one_group <- function(z, n, N) {
  if (length(z) < 2L && n < N) {
    return(list(variance = NA_real_,
                note = "A variance needs at least two sampled rows."))
  }
  list(variance = srs_variance(z, rep(1L, length(z)), n, N), note = NULL)
}

#' The groups a design takes a simple random sample within
#'
#' For the simple, reservoir and spatial designs, one group: `n_g` rows drawn
#' from the `N_g` the design reaches. For stratified and temporal designs,
#' `code` gives each frame row's stratum or interval as a position in `n_g`,
#' `N_g` and `labels`. `NULL` for any other design. The analytic estimators of
#' these designs and `srs_layout()`, which estimates every domain in one pass,
#' read their groups from here, so the two cannot disagree. A design drawn
#' with replacement gets its groups too; the callers decide what to do with
#' it.
#'
#' @noRd
srs_groups <- function(design, data, ctx = NULL) {
  from_context(ctx, "srs_groups", switch(design_type(design),
    simple = list(n_g = design$n,
                  N_g = length(available_rows(design, nrow(data)))),
    reservoir = {
      # Rows past `max_items` are never read: the sample is a simple random
      # one from the rows before it.
      reach <- reservoir_reach(design, nrow(data))
      list(n_g = min(design$n, reach), N_g = reach)
    },
    spatial = {
      require_suggested("sf", "spatial sampling")
      N <- sum(spatial_inside(design, data))
      list(n_g = min(design$n, N), N_g = N)
    },
    stratified = {
      al <- stratum_allocation(design, data)
      list(code = al$code, labels = al$labels, n_g = al$n_alloc,
           N_g = al$sizes)
    },
    temporal = {
      bucket <- key_from_columns(list(temporal_bucket(design, data)))
      code <- as.integer(bucket)
      sizes <- tabulate(code, nlevels(bucket))
      list(code = code, labels = levels(bucket),
           n_g = pmin(sizes, design$per_interval), N_g = sizes)
    },
    NULL
  ))
}

#' @noRd
ht_variance.drawn_design_simple <- function(design, data, rows, y, pi_i,
                                            domain = NULL, ctx = NULL) {
  if (design$replace) return(NextMethod())
  g <- srs_groups(design, data, ctx)
  srs_one_group(y, g$n_g, g$N_g)
}

#' @noRd
ht_variance.drawn_design_reservoir <- function(design, data, rows, y, pi_i,
                                               domain = NULL, ctx = NULL) {
  g <- srs_groups(design, data, ctx)
  srs_one_group(y, g$n_g, g$N_g)
}

#' @noRd
ht_variance.drawn_design_spatial <- function(design, data, rows, y, pi_i,
                                             domain = NULL, ctx = NULL) {
  g <- srs_groups(design, data, ctx)
  srs_one_group(y, g$n_g, g$N_g)
}

#' Groups with one sampled row out of several
#'
#' `code` is each frame row's group as a position among `k` groups, and
#' `rows` the sampled frame rows. A group taken whole is not lonely. The one
#' rule for `lonely_note()` and `srs_layout()`.
#'
#' @noRd
lonely_groups <- function(code, rows, k) {
  tabulate(code[rows], k) == 1L & tabulate(code, k) > 1L
}

#' Refuse a stratified variance with a stratum that holds one sampled row
#'
#' Sen-Yates-Grundy sums over pairs, and a stratum with one sampled row has no
#' within-stratum pair: its contribution is silently zero. With one row in
#' every stratum the standard error came out as exactly 0 against a true
#' figure in the hundreds. `survey` fails in the same situation unless told
#' otherwise (`options(survey.lonely.psu)`); declining here keeps the two in
#' step and says what to change.
#'
#' Strata taken whole (`n_h == N_h`) are not lonely: they contribute no
#' variance because they have none.
#'
#' For a domain estimate, `domain` marks the frame rows in the domain. A
#' lonely stratum with none of them adds nothing to the domain's variance,
#' because the domain's `y` is 0 on every unit of it, so it is skipped. That
#' is decided from the frame, never from the sampled rows: a stratum whose one
#' sampled row lies outside the domain can still hold domain units that were
#' not drawn. A frame row marked `NA`, whose `by` value the frame does not
#' hold, may belong to the domain, so a lonely stratum holding one is
#' refused. `domain = NA` means the frame cannot say for any row, and every
#' lonely stratum is refused.
#'
#' @noRd
lonely_note <- function(group, rows, noun, fix, domain = NULL) {
  # `noun` is c(singular, plural). `group` is each frame row's group, as a
  # factor or as values, and is counted by position.
  if (!is.factor(group)) {
    group <- key_from_columns(list(group))
  }
  code <- as.integer(group)
  k <- nlevels(group)
  lonely <- lonely_groups(code, rows, k)
  unsure <- identical(domain, NA)
  if (known_domain(domain, length(code))) {
    hold <- domain_groups(code, domain, k)
    lonely <- lonely & hold$maybe
    unsure <- !any(lonely & hold$sure)
  }
  lonely_text(levels(group)[lonely], noun, fix, unsure)
}

#' The refusal of lonely groups, naming them
#'
#' `lonely` holds the groups' key levels, in key order. Shared by the analytic
#' estimators and the jackknife, so the two refuse a sample in the same words
#' and `variance = "auto"` says it once. `unsure` says that the frame cannot
#' tell whether any of them holds units of the domain.
#'
#' @noRd
lonely_text <- function(lonely, noun, fix, unsure = FALSE) {
  if (!length(lonely)) return(NULL)
  shown <- group_label(utils::head(lonely, 5L))
  many <- length(lonely) > 1L
  them <- if (many) "them" else "it"
  paste0(if (many) paste(length(lonely), noun[2]) else paste("The", noun[1]),
         " ", paste0("`", shown, "`", collapse = ", "),
         if (length(lonely) > 5L) ", ..." else "",
         " ", if (many) "each have" else "has",
         " a single sampled row, so the variation within ", them,
         if (unsure) {
           paste0(" cannot be measured. If ", if (many) "they hold" else
                    "it holds", " units of this domain, which cannot be told ",
                  "from the frame, leaving ", them, " out would understate ",
                  "the standard error. ")
         } else {
           paste0(" cannot be measured and leaving ", them, " out would ",
                  "understate the standard error. ")
         }, fix)
}

#' What to change so that no stratum or interval holds one sampled row
#' @noRd
lonely_fix <- function(design) {
  if (inherits(design, "drawn_design_multistage")) {
    return(paste0("Draw at least two rows per cluster (`n` of at least ",
                  "twice `n_clusters`)."))
  }
  if (inherits(design, "drawn_design_temporal")) {
    return("Draw at least two rows per interval (per_interval = 2).")
  }
  if (inherits(design, c("drawn_design_spread", "drawn_design_weighted"))) {
    return(paste0("Draw at least two rows below certainty per stratum (",
                  if (!has_counts(design)) "a larger `n`, or ",
                  "a count of 2 or more for each in `allocation`)."))
  }
  if (has_counts(design)) {
    return(paste0("Draw at least two rows per stratum (a count of 2 or more ",
                  "for each in `allocation`)."))
  }
  "Draw at least two rows per stratum (min_per_stratum = 2)."
}

#' Does `domain` mark which of `n` frame rows belong to a domain?
#'
#' A row marked `NA` is one the frame cannot place, and may belong to it.
#'
#' @noRd
known_domain <- function(domain, n) {
  is.logical(domain) && length(domain) == n && !identical(domain, NA)
}

#' The groups that hold units of a domain
#'
#' `code` is each frame row's group as a position among `k` groups, `NA` for
#' a row in none, and `domain` marks the frame rows in the domain, as
#' `known_domain()` accepts it. Returns `sure`, the groups with a frame row in
#' the domain, and `maybe`, those with such a row or with a row the frame
#' cannot place.
#'
#' @noRd
domain_groups <- function(code, domain, k) {
  sure <- tabulate(code[which(domain)], k) > 0L
  maybe <- sure
  if (anyNA(domain)) maybe <- maybe | tabulate(code[is.na(domain)], k) > 0L
  list(sure = sure, maybe = maybe)
}

#' Variance within the groups of `srs_groups()`, refusing a lonely group
#'
#' The stratified and temporal estimators: each group is a simple random
#' sample of its `n_g` rows from its `N_g`, so the variance is
#' `srs_variance()` over groups. `noun` and `fix` word the refusal of a
#' lonely group. A design drawn with replacement is refused for a lonely
#' group too, and otherwise gets `NULL`, for its method to pass on.
#'
#' @noRd
srs_within_groups <- function(design, g, rows, y, domain, noun, fix) {
  group <- structure(g$code, levels = g$labels, class = "factor")
  note <- lonely_note(group, rows, noun, fix, domain)
  if (!is.null(note)) return(list(variance = NA_real_, note = note))
  if (isTRUE(design$replace)) return(NULL)
  list(variance = srs_variance(y, g$code[rows], g$n_g, g$N_g), note = NULL)
}

#' Stratified variance, from the allocation the design used
#'
#' Each stratum is a simple random sample of its `n_alloc` rows from its
#' `sizes` rows, both from `stratum_allocation()`, so the variance is
#' `srs_variance()` over strata. A lonely stratum is refused first.
#'
#' @noRd
ht_variance.drawn_design_stratified <- function(design, data, rows, y, pi_i,
                                                domain = NULL, ctx = NULL) {
  if (walks_strata(design)) {
    return(walk_strata_variance(design, data, rows, y, pi_i, domain, ctx))
  }
  out <- srs_within_groups(
    design, srs_groups(design, data, ctx), rows, y, domain,
    c("stratum", "strata"), lonely_fix(design))
  if (is.null(out)) return(NextMethod())
  out
}

#' Successive-difference variance of a sample walked within strata
#'
#' Each stratum is a systematic sample of its `n_h` rows from its `N_h` at a
#' step of `N_h / n_h`, from a start of its own, so the variance is the sum
#' over strata of `(1 - n_h / N_h) * n_h / (2 * (n_h - 1)) * sum(diff(u)^2)`,
#' `u` being `y / pi` over the stratum's sampled rows in walk order. That is
#' the systematic estimator with `n` applied to each stratum. A lonely
#' stratum is refused first, as for simple random sampling within strata,
#' and a stratum taken whole adds 0.
#'
#' @noRd
walk_strata_variance <- function(design, data, rows, y, pi_i, domain = NULL,
                                 ctx = NULL) {
  g <- srs_groups(design, data, ctx)
  group <- structure(g$code, levels = g$labels, class = "factor")
  note <- lonely_note(group, rows, c("stratum", "strata"), lonely_fix(design),
                      domain)
  if (!is.null(note)) return(list(variance = NA_real_, note = note))
  k <- length(g$N_g)
  pos <- from_context(ctx, "walk", walk_positions(design, data, g$code, k))
  h <- g$code[rows]
  o <- order(h, pos[rows])
  h <- h[o]
  u <- as.numeric(y / pi_i)[o]
  # Successive differences within a stratum, never across two.
  same <- h[-1L] == h[-length(h)]
  ss <- vapply(split(diff(u)[same]^2,
                     factor(h[-1L][same], levels = seq_len(k))),
               sum, numeric(1), USE.NAMES = FALSE)
  m <- tabulate(h, k)
  f <- as.numeric(g$n_g) / as.numeric(g$N_g)
  use <- m >= 2L
  # A stratum walked at a step of 2 rows or more has pairs that are never
  # drawn together.
  lead <- if (any(g$n_g > 0 & g$N_g >= 2 * g$n_g)) {
    paste0("Systematic sampling within strata has no design-unbiased ",
           "variance estimator; this is ")
  } else {
    "This is "
  }
  list(variance = sum(((1 - f) * m / (2 * (m - 1)) * ss)[use]),
       method = "successive difference",
       note = paste0(lead, "the sum over strata of the successive-difference ",
                     "approximation. It would be understated if a stratum ",
                     "cycled with a period matching its step, or if a ",
                     "smooth trend along the sort order swamped all other ",
                     "variation."))
}

#' Temporal variance: intervals are strata
#'
#' Each interval is a simple random sample of `per_interval` of its rows, or
#' all of them when it holds fewer. A lonely interval is refused first.
#'
#' @noRd
ht_variance.drawn_design_temporal <- function(design, data, rows, y, pi_i,
                                              domain = NULL, ctx = NULL) {
  srs_within_groups(
    design, srs_groups(design, data, ctx), rows, y, domain,
    c("interval", "intervals"), lonely_fix(design))
}

#' Each sampled row's group, for every domain's variance in one pass
#'
#' Returns `NULL` when the design's analytic variance is not `srs_variance()`
#' over the groups of `srs_groups()`, as for a stratified design that walks
#' its strata, or when it declines for the whole
#' sample, as with one sampled row from a group of several. Otherwise
#' `group` gives each sampled row's position in `n_g` and `N_g`, `NA` for a
#' row taken with certainty above a certainty design's threshold, and
#' `lonely_rows` the frame rows in a group with one sampled row, whose domains
#' `srs_variance()` cannot measure.
#'
#' @noRd
srs_layout <- function(design, data, rows, ctx = NULL) {
  if (inherits(design, "drawn_design_certainty")) {
    sp <- certainty_parts(design, data, ctx)
    free <- !(rows %in% sp$keep[sp$take])
    pos <- match(rows[free], sp$keep[sp$rest])
    if (!any(free) || anyNA(pos)) return(NULL)
    out <- srs_layout(design$rest, sp$rest_data, pos, sub_context(ctx, "rest"))
    if (is.null(out)) return(NULL)
    group <- rep(NA_integer_, length(rows))
    group[free] <- out$group
    out$group <- group
    out$lonely_rows <- sp$keep[sp$rest][out$lonely_rows]
    return(out)
  }
  if (isTRUE(design$replace) || walks_strata(design)) return(NULL)
  g <- srs_groups(design, data, ctx)
  if (is.null(g)) return(NULL)
  if (is.null(g$code)) {
    if (length(rows) < 2L && g$n_g < g$N_g) return(NULL)
    return(list(group = rep(1L, length(rows)), n_g = g$n_g, N_g = g$N_g,
                lonely_rows = integer(0)))
  }
  lonely <- lonely_groups(g$code, rows, length(g$N_g))
  list(group = g$code[rows], n_g = g$n_g, N_g = g$N_g,
       lonely_rows = which(lonely[g$code]))
}

#' `srs_variance()` for many domains at once
#'
#' `z` holds each sampled row's value in its own domain: `y`, or the Hajek
#' residual or `y / N_d` of that domain. Domain `d`'s variable is `z` on its
#' rows and 0 on every other row, and `domain` gives each row's `d` among
#' `n_dom`. Within group `g` that variable has mean `S_gd / m_g`, with `S_gd`
#' the sum of `z` over the group's rows in `d` and `m_g` the group's sampled
#' rows, and its squared deviations are those of the rows in `d` plus
#' `(m_g - c_gd)` times the squared mean for the `c_gd` rows outside it. So
#' one `rowsum()` over the group and domain cells gives every domain's
#' variance in time linear in the rows, where a pass per domain was linear in
#' rows times domains. The figures equal `srs_variance()` on each domain's
#' variable, up to the order of summation.
#'
#' @noRd
srs_variance_by <- function(z, group, domain, n_dom, n_g, N_g) {
  z <- as.numeric(z)
  out <- numeric(n_dom)
  live <- sort(unique(group))
  g <- match(group, live)
  m <- tabulate(g, length(live))
  n <- as.numeric(n_g)[live]
  N <- as.numeric(N_g)[live]
  use <- m >= 2L & n < N
  rows <- use[g]
  if (!any(rows)) return(out)
  g <- g[rows]
  d <- domain[rows]
  z <- z[rows]
  # One cell per group and domain that share a sampled row. The arithmetic is
  # in doubles, which hold the cell numbers exactly.
  cell_id <- (g - 1) * as.numeric(n_dom) + d
  cells <- unique(cell_id)
  cell <- match(cell_id, cells)
  first <- match(seq_along(cells), cell)
  cg <- g[first]
  mu <- rowsum(z, cell, reorder = FALSE)[, 1L] / m[cg]
  ss <- rowsum((z - mu[cell])^2, cell, reorder = FALSE)[, 1L] +
    (m[cg] - tabulate(cell, length(cells))) * mu^2
  v <- N[cg]^2 * (1 - n[cg] / N[cg]) * ss / ((m[cg] - 1) * n[cg])
  cd <- d[first]
  out[unique(cd)] <- rowsum(v, cd, reorder = FALSE)[, 1L]
  out
}

#' Variance of a single-stage cluster total
#'
#' Whole clusters are taken, so the number of *rows* is random whenever the
#' clusters differ in size. Sen-Yates-Grundy assumes a fixed size, and applied
#' row by row here it understates the variance badly -- by a factor of five on a
#' frame whose clusters vary from 2 to 10 rows -- and can return a negative
#' number or a zero-width interval.
#'
#' The cluster is the sampling unit, so the estimator belongs at that level: the
#' clusters are a simple random sample of `a` from `A`, and the quantity summed
#' over them is each cluster's contribution to the total. That is the textbook
#' form, and it is algebraically identical to the delete-a-cluster jackknife.
#'
#' A balanced design subsamples the clusters it selects, and gets the
#' two-stage form of `conditional_variance()`.
#'
#' @noRd
ht_variance.drawn_design_cluster <- function(design, data, rows, y, pi_i,
                                             domain = NULL, ctx = NULL) {
  cl <- from_context(ctx, "clusters", count_clusters(design, data))
  if (design$balanced) return(conditional_variance(design, cl, rows, y, pi_i))
  A <- cl$total
  code <- cl$code[rows]
  if (anyNA(code)) {
    return(list(variance = NA_real_,
                note = "Some sampled rows have no cluster label."))
  }
  if (all(is_certain(pi_i))) return(all_certain())
  u <- rowsum(y / pi_i, code, reorder = FALSE)[, 1L]
  m <- length(u)
  if (m < 2L) {
    return(list(variance = NA_real_, note = paste0(
      "A variance needs at least two clusters; this sample has ", m, ".")))
  }
  fpc <- if (is.finite(A) && A > m) 1 - m / A else 0
  list(variance = fpc * m * stats::var(u), note = NULL)
}

#' Two-stage variance, declining where a stage is unmeasurable
#'
#' With an equal take that divides `n`, drawn without replacement, the exact
#' estimator is `two_stage_variance()`. A take that depends on the clusters
#' selected is weighted conditional on them, and `conditional_variance()`
#' applies the same formula at each cluster's own take. A design drawn with
#' replacement has no closed-form joint probabilities, and the default
#' method declines.
#'
#' A sample from a single cluster has no variation between clusters to
#' measure. Sen-Yates-Grundy came out negative on every such sample, or 0 for
#' a constant `y`, so this declines first, in the words `design_cluster()`
#' uses. It does not decline when the frame holds that one cluster only, as
#' stage one then takes every cluster. A sample whose every row is certain
#' goes on to the exact estimator, which gives 0.
#'
#' With one row per selected cluster, pairs inside a cluster can never be drawn
#' together, so the exact estimator has no way to see the within-cluster
#' variation. With `f1 = n_clusters / A`, it understates by `f1` times the
#' within-cluster component of the variance. The delete-a-cluster jackknife
#' that `variance = "auto"` falls back to is the ultimate-cluster
#' approximation. It has no first-stage finite population correction, so it
#' overstates by `f1` times the between-cluster component instead, which
#' `fallback_note()` reports once `f1` passes 0.2.
#'
#' @noRd
ht_variance.drawn_design_multistage <- function(design, data, rows, y, pi_i,
                                                domain = NULL, ctx = NULL) {
  if (!is.null(design$size)) {
    if (design$replace) return(NextMethod())
    return(pps_stage_variance(design, data, rows, y, pi_i, ctx))
  }
  cl <- from_context(ctx, "clusters", count_clusters(design, data))
  n_cl <- length(unique(cl$code[rows]))
  # A frame of one cluster makes stage one a census, and the sample a simple
  # random one within it, which the exact estimator measures.
  if (n_cl < 2L && design$n_clusters < cl$total && !all(is_certain(pi_i))) {
    return(list(variance = NA_real_, note = paste0(
      "A variance needs at least two clusters; this sample has ", n_cl, ".")))
  }
  if (design$replace) return(NextMethod())
  sizes <- from_context(ctx, "cluster_sizes", tabulate(cl$code, cl$total))
  if (!multistage_fixed(design, sizes)) {
    return(conditional_variance(design, cl, rows, y, pi_i))
  }
  if (one_row_clusters(design, cl$code[rows], sizes, fixed = TRUE)) {
    return(list(variance = NA_real_, note = paste0(
      "With one row per selected cluster the variation within clusters ",
      "cannot be measured, and the exact two-stage estimator would understate ",
      "the variance.", fallback_note(design$n_clusters, cl$total))))
  }
  v <- two_stage_variance(y, cl$code[rows], design$n_clusters, cl$total,
                          sizes)
  list(variance = v, note = NULL)
}

#' Two-stage variance with clusters selected in proportion to size
#'
#' The unbiased two-stage estimator is the first-stage estimator applied to
#' the estimated cluster totals, plus `sum(V_i / pi_i)` over the selected
#' clusters, where `V_i = N_i^2 * (1 - m / N_i) * s_i^2 / m` is the variance
#' of the simple random sample of `m` rows within cluster `i` (Särndal,
#' Swensson and Wretman 1992). Systematic PPS has no joint
#' probabilities for the first stage, so Deville's approximation takes its
#' place, over the clusters below certainty; a cluster taken with certainty
#' adds only its own `V_i`. With every `pi_i` equal this is
#' `two_stage_variance()`.
#'
#' One row per cluster leaves `V_i` unmeasurable, and one cluster below
#' certainty leaves nothing to compare between clusters, so both decline.
#'
#' @noRd
pps_stage_variance <- function(design, data, rows, y, pi_i, ctx = NULL) {
  if (all(is_certain(pi_i))) return(all_certain())
  st <- from_context(ctx, "stage_one", cluster_stage(design, data))
  code <- st$code[rows]
  live <- unique(code)
  g <- match(code, live)
  k <- length(live)
  p1 <- st$pi1[live]
  N <- as.numeric(st$sizes[live])
  m <- tabulate(g, k)
  if (any(m < 2L & m < N)) {
    return(list(variance = NA_real_, note = paste0(
      "With one row per selected cluster the variation within clusters ",
      "cannot be measured, and leaving it out would understate the ",
      "variance.")))
  }
  open <- which(!is_certain(p1))
  if (length(open) == 1L) {
    return(list(variance = NA_real_, note = paste0(
      "A variance needs at least two clusters below certainty; this sample ",
      "has one",
      if (k > 1L) paste0(", besides the ", k - 1L, " taken with certainty"),
      ".")))
  }
  z <- as.numeric(y)
  mu <- rowsum(z, g)[, 1L] / m
  ss <- rowsum((z - mu[g])^2, g)[, 1L]
  use <- m >= 2L & m < N
  within <- sum((N^2 * (1 - m / N) * ss / ((m - 1) * m) / p1)[use])
  if (!length(open)) return(list(variance = within, note = NULL))
  # Each cluster's estimated total over its stage-one probability.
  u <- rowsum(z / pi_i, g)[, 1L]
  between <- deville_variance(u[open] * p1[open], p1[open])$variance
  list(variance = between + within, method = "deville",
       note = paste0("Deville's approximation for the clusters selected in ",
                     "proportion to size, which have no closed-form joint ",
                     "inclusion probabilities, plus the variance within the ",
                     "selected clusters."))
}

#' What the ultimate-cluster jackknife does to a multistage variance
#'
#' The jackknife has no first-stage finite population correction, so its
#' between-cluster part is `1 / (1 - f1)` times the true one, with
#' `f1 = a / A`. That is under 1.25 while `f1` is at most 0.2 and is not
#' reported. When every cluster is selected the true between-cluster part is
#' 0, and the clusters are strata. Returns a sentence to append to a note,
#' starting with a space, or `""`.
#'
#' @noRd
fallback_note <- function(a, A) {
  f1 <- a / A
  if (!is.finite(f1) || f1 <= 0.2) return("")
  if (a >= A) {
    return(paste0(
      " Every cluster is selected, so the clusters are strata and the ",
      "variance between them is zero by design, but the delete-a-cluster ",
      "jackknife counts it in full because it has no first-stage finite ",
      "population correction. Draw with design_stratified() using the ",
      "cluster column as `strata` and at least two rows in each."))
  }
  paste0(
    " With ", a, " of the ", A, " clusters selected, the delete-a-cluster ",
    "jackknife, which has no first-stage finite population correction, puts ",
    "the variance between clusters at ", signif(1 / (1 - f1), 2),
    " times its true size.")
}

#' What a jackknife asked for does to a multistage variance
#'
#' `fallback_note()` for `variance = "jackknife"`, which runs the jackknife
#' without the analytic estimator declining first. For a multistage design
#' without `size`, drawn without replacement, the jackknife has no
#' first-stage finite population correction, so it puts the variance
#' between clusters at `1 / (1 - f1)` times its size, with
#' `f1 = n_clusters / A`, and counts it in full when every cluster is
#' selected, where it is zero by design. The analytic estimator measures
#' only the variation within clusters then. A certainty design is read
#' through its `rest`. Returns a sentence starting with a space, or `""`.
#'
#' @noRd
jackknife_inflation <- function(design, pop, ctx = NULL) {
  if (inherits(design, "drawn_design_certainty")) {
    sp <- certainty_parts(design, pop, ctx)
    return(jackknife_inflation(design$rest, sp$rest_data,
                               sub_context(ctx, "rest")))
  }
  if (!inherits(design, "drawn_design_multistage") ||
      !is.null(design$size) || isTRUE(design$replace)) {
    return("")
  }
  A <- from_context(ctx, "clusters", count_clusters(design, pop))$total
  if (design$n_clusters < A) return(fallback_note(design$n_clusters, A))
  paste0(" Every cluster is selected, so the variance between clusters is ",
         "zero by design, but the delete-a-cluster jackknife counts it in ",
         "full because it has no first-stage finite population correction. ",
         "variance = \"analytic\" measures the variation within clusters ",
         "only.")
}

#' Variance for the weighted designs
#'
#' Poisson sampling is exact: rows are independent, so no joint matrix is
#' needed. Systematic PPS has no closed-form joint probabilities; Deville's
#' approximation is the standard answer for a high-entropy fixed-size design.
#'
#' @noRd
ht_variance.drawn_design_weighted <- function(design, data, rows, y, pi_i,
                                              domain = NULL, ctx = NULL) {
  if (design$method == "poisson") {
    return(list(variance = sum((1 - pi_i) / pi_i^2 * y^2), note = NULL))
  }
  if (design$method == "systematic") {
    if (!is.null(design$strata)) {
      return(deville_strata(design, data, rows, y, pi_i, domain, ctx))
    }
    return(deville_variance(y, pi_i))
  }
  stop_declined(paste0("`design_weighted(method = \"successive\")` has no ",
                       "closed-form inclusion probability."))
}

#' Deville's (1999) variance approximation for fixed-size unequal-probability
#' sampling
#'
#' `sum(c_k * (y_k / pi_k - A)^2) / (1 - sum(a_k^2))` with `c_k = 1 - pi_k`,
#' `a_k = c_k / sum(c)` and `A = sum(a_k * y_k / pi_k)`: the Hajek
#' approximation to the joint probabilities, which Matei and Tillé (2005) found
#' the most reliable of the standard first-order-only estimators. Certainty
#' rows have `c_k = 0` and drop out, as they should. Identical to
#' `sampling::varest()`.
#'
#' @noRd
deville_variance <- function(y, pi_i) {
  c_k <- ifelse(is_certain(pi_i), 0, 1 - pi_i)
  if (sum(c_k) <= 0) return(all_certain("deville"))
  a <- c_k / sum(c_k)
  denom <- 1 - sum(a^2)
  if (denom <= 0) {
    return(list(variance = NA_real_, method = "deville", note = paste0(
      "Deville's approximation needs at least two sampled rows below ",
      "certainty.")))
  }
  u <- y / pi_i
  A <- sum(a * u)
  list(variance = sum(c_k * (u - A)^2) / denom, method = "deville",
       note = paste0("Deville's approximation for unequal-probability ",
                     "sampling: systematic PPS has no closed-form joint ",
                     "inclusion probabilities."))
}

#' Deville's approximation for systematic PPS within strata
#'
#' The strata are drawn independently, so the variance is the sum of
#' `deville_variance()` over each stratum's sampled rows, which is
#' `sampling::varest()` applied stratum by stratum and added up. Rows taken
#' with certainty add nothing. A stratum with one sampled row below certainty
#' has nothing to compare it with, so it is refused by `lonely_note()`,
#' unless `domain` shows it holds no unit of the domain, when it adds 0.
#'
#' @noRd
deville_strata <- function(design, data, rows, y, pi_i, domain = NULL,
                           ctx = NULL) {
  free <- !is_certain(pi_i)
  if (!any(free)) return(all_certain("deville"))
  st <- from_context(ctx, "weighted", weighted_setup(design, data))
  p <- from_context(ctx, "pps_pi", weighted_pi(design, st))
  # Each frame row's stratum, counting only the rows below certainty.
  code <- rep(NA_integer_, nrow(data))
  open <- !is_certain(p)
  code[st$keep[open]] <- st$code[open]
  group <- structure(code, levels = st$labels, class = "factor")
  note <- lonely_note(group, rows, c("stratum", "strata"), lonely_fix(design),
                      domain)
  if (!is.null(note)) {
    return(list(variance = NA_real_, method = "deville", note = note))
  }
  h <- code[rows]
  v <- 0
  for (i in split(which(free), h[free])) {
    if (length(i) < 2L) next
    v <- v + deville_variance(y[i], pi_i[i])$variance
  }
  list(variance = v, method = "deville",
       note = paste0("Deville's approximation for unequal-probability ",
                     "sampling, summed over strata: systematic PPS has no ",
                     "closed-form joint inclusion probabilities."))
}

#' Successive-difference variance for a systematic sample
#'
#' Each sampled row is compared with its neighbour in the order the design
#' walked, and the squared differences stand in for the population variance:
#' `(1 - f) * n / (2 * (n - 1)) * sum(diff(y / pi)^2)`. A trend along the walk
#' order therefore counts as structure, not noise -- the reason systematic
#' sampling on a sorted frame is efficient, and the reason the simple random
#' formula overstates its variance there.
#'
#' When the interval `k` does not divide the `N` rows the design walks, the
#' sample holds `N %/% k` or `N %/% k + 1` rows, the larger with probability
#' `(N %% k) / k`. The total `sum(y / pi)` moves with that count by about
#' `mean(y / pi)` per row, which successive differences cannot see. A
#' constant `y` got a variance of 0, and a variable with a coefficient of
#' variation of 0.02 an interval that covered none of the time. The term
#' `mean(y / pi)^2 * (r / k) * (1 - r / k)`, with `r` that remainder, is added
#' for it. It is exact for a constant `y`, ignores the covariance between the
#' count and the sample mean, and is 0 for the linearised residuals of a Hajek
#' mean, whose mean is 0.
#'
#' A design given `n` walks at a step of `N / n` rows and always draws `n`,
#' so `f` is `n / N` and no term is added.
#'
#' A design with `n_starts` of 2 or more has the exact random group variance
#' of `replicate_variance()` instead.
#'
#' @noRd
ht_variance.drawn_design_systematic <- function(design, data, rows, y, pi_i,
                                                domain = NULL, ctx = NULL) {
  refuse_fixed_start(design)
  if (replicated(design)) {
    walk <- from_context(ctx, "walk", systematic_positions(design, data))
    return(replicate_variance(design, walk, rows, y, pi_i))
  }
  if (all(is_certain(pi_i))) return(all_certain("successive difference"))
  n <- length(rows)
  if (n < 2L) {
    return(list(variance = NA_real_,
                note = "A variance needs at least two sampled rows."))
  }
  walk <- from_context(ctx, "walk", systematic_positions(design, data))
  pos <- walk[rows]
  u <- (y / pi_i)[order(pos)]
  N <- sum(!is.na(walk))
  step <- walk_step(design, N)
  k <- step$k
  r <- step$r
  period <- if (is.null(design$n)) {
    "`interval`"
  } else {
    paste0("the step of ", format(k, digits = 4), " rows")
  }
  f <- 1 / k
  v <- (1 - f) * n / (2 * (n - 1)) * sum(diff(u)^2)
  if (r > 0) v <- v + mean(u)^2 * (r / k) * (1 - r / k)
  # Below a step of 2 rows any two rows can be drawn together, so a
  # design-unbiased estimator exists there.
  lead <- if (k >= 2) {
    "Systematic sampling has no design-unbiased variance estimator; this is "
  } else {
    "This is "
  }
  list(variance = v,
       method = "successive difference",
       note = paste0(lead, "the successive-difference ",
                     "approximation. It would be understated if the frame ",
                     "cycled with a period matching ", period, ", or if a ",
                     "smooth trend along the sort order swamped all other ",
                     "variation.",
                     if (r > 0) {
                       paste0(" The ", N, " rows walked are not a multiple of ",
                              "`interval` (", k, "), so the sample size is ",
                              "random, ", N %/% k, " or ", N %/% k + 1L,
                              " rows, and the variance includes a term for ",
                              "that.")
                     }))
}

#' The step of a systematic walk, and the rows left over
#'
#' `k` is `interval`, or `N / n` rows for a design given `n`, which need not
#' be whole. `r` is the remainder of the `N` rows walked over `k`, which
#' makes the sample size random; a design given `n` always draws `n`, so its
#' `r` is 0.
#'
#' @noRd
walk_step <- function(design, N) {
  if (is.null(design$n)) {
    list(k = design$interval, r = N %% design$interval)
  } else {
    list(k = N / design$n, r = 0)
  }
}

#' Random group variance of a systematic sample with several starts
#'
#' The `m` starts are a simple random sample of the `m * k` residue classes
#' modulo `m * k`, `k` the interval, and each replicate's total `t_r`, `m`
#' times the sum of `y / pi` over its rows, is the Horvitz-Thompson total of
#' a systematic sample at a step of `m * k`. Their mean is the sample's
#' total, and `(1 - 1 / k) * var(t_r) / m` is the textbook unbiased variance
#' of a mean of `m` units drawn from `m * k` without replacement. Over the
#' sampled rows it is the Horvitz-Thompson variance estimator with the exact
#' joint probabilities of `joint_inclusion()`, and, when `m * k` divides the
#' rows walked and the size is fixed, the Sen-Yates-Grundy one too, computed
#' from the `m` replicate totals alone. A replicate whose start fell past the
#' last row walked drew nothing, and its total of 0 counts among the `m`.
#'
#' @noRd
replicate_variance <- function(design, walk, rows, y, pi_i) {
  if (all(is_certain(pi_i))) return(all_certain())
  m <- systematic_starts(design)
  rep_id <- systematic_replicates(design, walk, rows)
  t_r <- m * rowsum(as.numeric(y / pi_i), rep_id, reorder = FALSE)[, 1L]
  t_r <- c(t_r, numeric(m - length(t_r)))
  list(variance = (1 - 1 / design$interval) * stats::var(t_r) / m,
       note = NULL)
}

# ---- jackknife --------------------------------------------------------------

#' Delete-a-group jackknife variance
#'
#' Works from the sampled rows alone, which is what makes it available where
#' the analytic form is not. `units` is the frame's copy of those rows, so the
#' strata and clusters are the ones the sample was drawn with. Primary sampling
#' units are whole clusters where the design has them, otherwise individual
#' rows; where the design has strata (stratified, and temporal, whose
#' intervals are strata), units are deleted within their own stratum and only
#' that stratum is reweighted (JKn). Deleting across strata instead counts the
#' differences *between* strata as sampling variance, which stratification
#' exists to remove: on a frame with four well-separated strata that overstated
#' the standard error sixty-fold.
#'
#' Two designs are declined rather than approximated. A systematic sample has a
#' single primary sampling unit -- the random start -- so deleting rows does not
#' reflect its randomness at all. Poisson sampling has an exact variance and a
#' random size; deleting rows from it understates by a factor of three.
#'
#' Units taken with certainty are held fixed. They are in every possible
#' sample, so deleting one and inflating the rest invents variance the design
#' does not have. On a frame with six dominant units, systematic PPS samples
#' got 181 times the true variance on average that way. The rule covers the
#' units `design_weighted()` and `design_spread(size =)` take with certainty,
#' strata taken whole and a census. A cluster is held fixed when every one of
#' its sampled rows is certain. The finite population correction counts only
#' the units that were not certain, in the sample and in the frame.
#'
#' A stratum with one unit cannot be deleted from and is refused, unless
#' `domain` shows it holds no unit of the domain being estimated, as in
#' `lonely_note()`.
#'
#' `ctx` is a `variance_context()` for `design`, `pop` and `units`, with
#' `pi_i` the same in every call that shares it.
#'
#' @noRd
jackknife_variance <- function(design, units, pop, y, pi_i, domain = NULL,
                               ctx = NULL) {
  lay <- jackknife_layout(design, units, pop, pi_i, domain, ctx)
  if (!is.null(lay$note)) {
    return(list(variance = NA_real_, method = "jackknife", note = lay$note))
  }
  if (lay$certain) return(all_certain("jackknife"))

  base <- y / pi_i
  v <- 0
  for (g in lay$groups) {
    if (g$m < 2L) next
    # Each unit's total in the stratum. The replicates are symmetric in the
    # units, so their order does not matter. Deleting a unit moves only its
    # stratum's total, so the rest of the sample adds the same amount to
    # every replicate and is left out of the deviations.
    sums <- rowsum(base[g$rows], g$psu, reorder = FALSE)[, 1L]
    reps <- (sum(sums) - sums) * g$m / (g$m - 1)
    v <- v + g$fpc * (g$m - 1) / g$m * sum((reps - mean(reps))^2)
  }
  if (!is.finite(v)) {
    return(list(variance = NA_real_, method = "jackknife",
                note = overflow_note()))
  }
  list(variance = v, method = "jackknife",
       note = paste0("Jackknife over ", lay$n_psu,
                     " primary sampling unit(s)",
                     if (lay$n_strata > 1L) {
                       paste0(" in ", lay$n_strata, " strata")
                     } else "",
                     if (lay$corrected) ", with a finite population correction"
                     else "",
                     if (lay$n_fixed + lay$n_above > 0L) {
                       one <- lay$n_fixed + lay$n_above == 1L
                       paste0("; ", held_fixed(lay$n_fixed, lay$n_above),
                              if (one) " adds no variance and was held fixed"
                              else " add no variance and were held fixed")
                     }, "."))
}

#' The units the jackknife held fixed, in words
#'
#' `n_fixed` counts the units the design took with certainty, and `n_above`
#' the rows above a certainty design's threshold, which are counted apart
#' because the units of `rest` can be clusters. The phrase is the subject of
#' a verb that the caller makes singular when the two add up to 1.
#'
#' @noRd
held_fixed <- function(n_fixed, n_above = 0L) {
  if (n_above == 0L) return(paste0("the ", n_fixed, " taken with certainty"))
  above <- paste0("the ", n_above, if (n_above == 1L) " row" else " rows",
                  " at or above the threshold")
  if (n_fixed == 0L) return(above)
  paste0(above, " and the ", n_fixed, " unit(s) `rest` took with certainty")
}

#' What the jackknife deletes, and from which strata
#'
#' The units and strata of `jackknife_variance()`, shared with
#' `replicate_weights()`, which turns them into replicate weights. Returns
#' `note`, the reason the jackknife declines, or `certain = TRUE` when every
#' sampled unit was taken with certainty. Otherwise `groups` has one element
#' per stratum holding a unit that is not fixed: the positions in the sample
#' of its free rows (`rows`), the unit of each (`psu`), the number of units
#' (`m`) and the stratum's finite population correction (`fpc`). `n_psu`,
#' `n_strata`, `n_fixed`, `n_above` and `corrected` are what the note on
#' the result reports.
#'
#' For a certainty design the rows at or above the threshold are in every
#' sample, so the layout is `rest`'s, over the rows below the threshold,
#' with `rows` counted in the whole sample. Those rows are found from the
#' frame's copy of the sampled rows, which holds the `above` column. Rows
#' that `rest` itself takes with certainty go along and are held fixed
#' there, so its finite population correction counts them correctly.
#' `n_above` counts the rows at or above the threshold, so the note names
#' every unit held fixed.
#'
#' @noRd
jackknife_layout <- function(design, units, pop, pi_i, domain = NULL,
                             ctx = NULL, n_above = 0L) {
  refusal <- jackknife_refusal(design)
  if (!is.null(refusal)) return(list(note = refusal))
  if (inherits(design, "drawn_design_certainty")) {
    sp <- certainty_parts(design, pop, ctx)
    v <- plain_number(units[[design$above]])
    below <- !is.na(v) & v < design$threshold
    if (!any(below)) {
      if (length(sp$rest)) {
        return(list(note = empty_rest(design, length(sp$rest))$note))
      }
      return(list(certain = TRUE))
    }
    lay <- jackknife_layout(design$rest, units[below, , drop = FALSE],
                            sp$rest_data, pi_i[below], rest_domain(domain, sp),
                            sub_context(ctx, "rest"),
                            n_above = n_above + sum(!below))
    if (!is.null(lay$groups)) {
      at <- which(below)
      lay$groups <- lapply(lay$groups, function(g) {
        g$rows <- at[g$rows]
        g
      })
    }
    return(lay)
  }

  psu <- from_context(ctx, "psu", jackknife_groups(design, units, pop, ctx))
  fixed <- !(psu %in% psu[!is_certain(pi_i)])
  if (all(fixed)) return(list(certain = TRUE))
  n_fixed <- length(unique(psu[fixed]))

  st <- jackknife_strata(design, units, pop, psu, fixed, domain, ctx)
  free <- which(!fixed)
  by_stratum <- split(free, factor(match(st$stratum[free], st$levels),
                                   levels = seq_along(st$levels)))
  groups <- lapply(seq_along(st$levels), function(k) {
    in_h <- by_stratum[[k]]
    list(rows = in_h, psu = psu[in_h], m = length(unique(psu[in_h])),
         fpc = st$fpc[k])
  })
  m <- vapply(groups, function(g) g$m, integer(1))
  out <- list(certain = FALSE, groups = groups, n_psu = sum(m),
              n_strata = length(st$levels), n_fixed = n_fixed,
              n_above = n_above, corrected = any(st$fpc < 1))

  if (out$n_strata == 1L && out$n_psu < 2L) {
    out$note <- paste0("The jackknife needs at least two primary sampling ",
                       "units; this sample has ", out$n_psu,
                       if (n_fixed + n_above > 0L) {
                         paste0(" besides ", held_fixed(n_fixed, n_above),
                                ". Draw more units below certainty")
                       }, ".")
    return(out)
  }
  # A stratum with one unit cannot be deleted from, unless it was sampled
  # whole or holds none of the domain.
  lonely <- which(m < 2L & st$fpc > 0 & st$in_domain)
  if (!length(lonely)) return(out)
  if (!is.null(st$between) && st$between %in% st$levels[lonely]) {
    out$note <- paste0("The jackknife needs at least two clusters below ",
                       "certainty; this sample has one.")
    return(out)
  }
  noun <- if (inherits(design, "drawn_design_temporal")) {
    c("interval", "intervals")
  } else if (!is.null(st$between)) {
    c("cluster taken with certainty", "clusters taken with certainty")
  } else {
    c("stratum", "strata")
  }
  lonely <- lonely[order(st$levels[lonely])]
  out$note <- lonely_text(st$labels[lonely], noun, lonely_fix(design),
                          identical(domain, NA) || !any(st$sure[lonely]))
  out
}

#' Designs the jackknife should decline rather than approximate
#'
#' @noRd
jackknife_refusal <- function(design) {
  if (replicated(design)) {
    return(paste0("A systematic sample with several starts has the starts as ",
                  "its primary sampling units, not the rows, so deleting ",
                  "rows does not reflect the design's randomness and the ",
                  "jackknife is not valid here. variance = \"analytic\" ",
                  "gives the exact variance between the replicates."))
  }
  if (inherits(design, "drawn_design_systematic")) {
    return(paste0("A systematic sample has one primary sampling unit -- the ",
                  "random start -- so deleting rows does not reflect the ",
                  "design's randomness and the jackknife is not valid here."))
  }
  if (walks_strata(design)) {
    return(paste0("Each stratum of a systematic sample within strata has one ",
                  "random start, so deleting rows does not reflect the ",
                  "design's randomness and the jackknife is not valid here."))
  }
  if (inherits(design, "drawn_design_weighted") && design$method == "poisson") {
    return(paste0("Poisson sampling selects rows independently and has an ",
                  "exact variance, sum((1 - pi) / pi^2 * y^2). Deleting rows ",
                  "from a sample whose size is itself random understates it ",
                  "by a factor of three. Use variance = \"analytic\"."))
  }
  NULL
}

#' Strata for the jackknife, and each stratum's finite population correction
#'
#' Stratified and temporal designs, and spread and weighted designs with
#' `strata`, delete within strata, with each stratum's own `1 - n_h / N_h`.
#' The strata of a spread or weighted design count only the rows it can
#' draw. Everything else is a single stratum, corrected by
#' `jackknife_fpc()`. Only strata holding a unit that is not `fixed` are
#' listed, and both counts leave the fixed units out. A unit taken with
#' certainty is in every sample, so the fixed units in the frame are the
#' ones in the sample. A stratum taken whole drops out.
#'
#' A multistage design with `size` deletes clusters below certainty in one
#' stratum, `between`, with no correction, and the rows of each cluster
#' taken with certainty within a stratum of its own, as `cluster_units()`
#' lays them out.
#'
#' Returns each row's `stratum`, the `levels` listed, their `labels`, `fpc`,
#' `in_domain` and `sure`, in the same order, and `between`. The levels are
#' integer codes in key order, and the labels the key's levels, as the
#' analytic estimators name the same strata and intervals. `in_domain` is
#' `FALSE` for a stratum that `domain`, a logical vector over the frame,
#' shows to hold no unit of the domain, and `TRUE` otherwise. `sure` is
#' `TRUE` for a stratum with a frame row known to be in the domain, rather
#' than one only the frame cannot place.
#'
#' @noRd
jackknife_strata <- function(design, units, pop, psu, fixed, domain = NULL,
                             ctx = NULL) {
  # Integer codes, shared by the sampled rows and the frame.
  grp <- from_context(ctx, "strata", switch(design_type(design),
    stratified = ,
    spread = ,
    weighted = if (!is.null(design$strata)) {
      key <- group_key2(units, pop, design$strata)
      pop_code <- as.integer(key$table)
      # Rows the design drops have no stratum to count in.
      keep <- switch(design_type(design),
        spread = from_context(ctx, "spread", spread_frame(design, pop))$keep,
        weighted = from_context(ctx, "weighted",
                                weighted_setup(design, pop))$keep,
        NULL
      )
      if (!is.null(keep)) {
        out <- rep(TRUE, nrow(pop))
        out[keep] <- FALSE
        pop_code[out] <- NA_integer_
      }
      list(sample = as.integer(key$x), pop = pop_code,
           labels = levels(key$x))
    },
    multistage = if (!is.null(design$size)) {
      # Clusters below certainty share stratum 1, with no finite population
      # correction, as for any multistage design; each cluster taken with
      # certainty is a stratum of its own, of rows drawn without replacement.
      cu <- cluster_units(design, units, pop, ctx)
      st <- from_context(ctx, "stage_one", cluster_stage(design, pop))
      first <- match(seq_along(st$pi1), st$code)
      list(sample = cu$stratum, pop = cu$pop_stratum,
           labels = c("(below certainty)",
                      as.character(pop[[design$clusters]][first])),
           between = 1L)
    },
    temporal = {
      # Keyed as srs_groups() keys the intervals, so the two name them alike.
      key <- key_from_columns(list(c(temporal_bucket(design, units),
                                     temporal_bucket(design, pop))))
      code <- as.integer(key)
      list(sample = code[seq_len(nrow(units))],
           pop = code[nrow(units) + seq_len(nrow(pop))],
           labels = levels(key))
    },
    NULL
  ))
  if (is.null(grp)) {
    m <- length(unique(psu[!fixed]))
    n_fixed <- length(unique(psu[fixed]))
    return(list(stratum = rep("all", nrow(units)), levels = "all",
                labels = "all",
                fpc = jackknife_fpc(design, pop, m, n_fixed, ctx),
                in_domain = TRUE, sure = TRUE))
  }
  # The same for every domain of a sample, so `ctx` keeps it and a table of
  # many domains reads the frame once.
  frame <- from_context(ctx, "jackknife_frame", jackknife_frame(grp, fixed))
  lev <- frame$lev
  n_h <- tabulate(match(grp$sample[!fixed], lev), length(lev))
  free_h <- frame$N_h - tabulate(match(grp$sample[fixed], lev), length(lev))
  in_domain <- sure <- rep(TRUE, length(lev))
  if (known_domain(domain, length(grp$pop))) {
    hold <- domain_groups(frame$code, domain, length(lev))
    in_domain <- hold$maybe
    sure <- hold$sure
  }
  fpc <- ifelse(free_h > n_h, 1 - n_h / free_h, 0)
  if (!is.null(grp$between)) fpc[lev == grp$between] <- 1
  list(stratum = grp$sample, levels = lev, labels = grp$labels[lev],
       fpc = fpc, in_domain = in_domain, sure = sure,
       between = grp$between)
}

#' The jackknife's strata over the frame
#'
#' `lev` lists the strata of `grp`, as `jackknife_strata()` builds it, that
#' hold a sampled unit not `fixed`. Returns `lev`, each frame row's stratum
#' as a position in it (`code`, `NA` for a row in none of them), and each
#' stratum's rows in the frame (`N_h`).
#'
#' @noRd
jackknife_frame <- function(grp, fixed) {
  lev <- unique(grp$sample[!fixed])
  code <- match(grp$pop, lev)
  list(lev = lev, code = code, N_h = tabulate(code, length(lev)))
}

#' The share of primary sampling units NOT taken
#'
#' Applied for single-stage designs, where deleting a sampling unit accounts for
#' all the randomness there is. That includes probability-proportional-to-size
#' selection, which is still a fixed-size draw without replacement: measured
#' against the empirical sampling variance over four frames and two response
#' variables, the corrected estimator sits between 0.86 and 1.11 of the truth
#' where the uncorrected one runs from 0.98 to 1.77, overstating badly once the
#' sampling fraction gets large.
#'
#' `m` counts the sampled units that were not certain, and `n_fixed` the
#' certain ones, which come off the frame's count. A census therefore gets 0.
#' Without a finite count of units in the frame there is nothing to correct
#' by, and the correction is 1.
#'
#' Not applied to multi-stage designs, or to balanced cluster sampling, which
#' subsamples its clusters too. Each estimated cluster total carries
#' the second stage's variance as well as the first's, and multiplying by the
#' first-stage correction `1 - f1`, with `f1 = n_clusters / A`, would scale
#' both, understating by `f1` times the within-cluster component. Leaving it
#' out, the ultimate-cluster approximation usual in survey practice, overstates
#' by `f1` times the between-cluster component instead, which errs on the
#' side of a wider interval.
#'
#' @noRd
jackknife_fpc <- function(design, pop, m, n_fixed = 0L, ctx = NULL) {
  if (inherits(design, "drawn_design_multistage") ||
      (inherits(design, "drawn_design_cluster") && design$balanced)) {
    return(1)
  }
  total <- if (inherits(design, "drawn_design_cluster")) {
    from_context(ctx, "clusters", count_clusters(design, pop))$total
  } else {
    from_context(ctx, "reachable", reachable_rows(design, pop))
  }
  if (!is.finite(total)) return(1)
  free <- total - n_fixed
  if (free <= m) return(0)
  1 - m / free
}

#' Rows of the frame a design can select
#'
#' The population a finite population correction counts. Rows a design drops,
#' through `na_rm`, past `max_items`, outside its region or window, or because
#' use_reserves() found them unavailable, have probability 0 and are not part
#' of it; counting them put the correction
#' for a systematic or PPS design with `na_rm` too close to 1. The count is
#' read from the design's own columns, so it needs no inclusion probabilities
#' and is defined for a design without a closed form, such as
#' `design_weighted(method = "successive")`. A stratum allocated no rows is
#' not seen here; `sum(pi > 0)` over the draw-time probabilities counts those
#' out too, where a sample stores them.
#'
#' @noRd
reachable_rows <- function(design, pop) {
  n <- nrow(pop)
  keyed <- function(cols) {
    sum(!Reduce(`|`, lapply(cols, function(col) is.na(pop[[col]]))))
  }
  switch(design_type(design),
    simple = length(available_rows(design, n)),
    reservoir = reservoir_reach(design, n),
    spatial = sum(spatial_inside(design, pop)),
    temporal = sum(!is.na(temporal_bucket(design, pop))),
    systematic = sum(!is.na(systematic_positions(design, pop))),
    weighted = keyed(c(design$weights, design$strata)),
    spread = {
      bad <- spread_missing(
        coordinate_columns(pop, design$across, "across", time = TRUE),
        if (!is.null(design$size)) pop[[design$size]])
      if (!is.null(design$strata)) {
        bad <- bad | is.na(group_key(pop, design$strata))
      }
      sum(!bad[available_rows(design, n)])
    },
    stratified = keyed(c(design$strata, design$within$order_by)),
    cluster = ,
    multistage = keyed(c(design$clusters, design$size)),
    certainty = {
      sp <- certainty_split(design, pop)
      length(sp$take) +
        reachable_rows(design$rest, sp$data[sp$rest, , drop = FALSE])
    },
    n
  )
}

#' Primary sampling units for the jackknife
#'
#' Whole clusters for a cluster or multistage design, read from the frame's
#' copy of the sampled rows, which always has the cluster column, as integer
#' codes; otherwise each row is its own unit. A multistage design with
#' `size` reads which clusters were taken with certainty from the frame
#' `pop`, and makes each of their sampled rows a unit, as `cluster_units()`
#' does.
#'
#' @noRd
jackknife_groups <- function(design, units, pop = NULL, ctx = NULL) {
  if (inherits(design, "drawn_design_multistage") && !is.null(design$size)) {
    return(cluster_units(design, units, pop, ctx)$psu)
  }
  if (inherits(design, c("drawn_design_cluster", "drawn_design_multistage"))) {
    return(cluster_codes(units[[design$clusters]]))
  }
  seq_len(nrow(units))
}

# ---- replicate weights ------------------------------------------------------

#' Replicate factors for the rows of a sample
#'
#' Each column holds one replicate's factor for every sampled row, which
#' `replicate_weights()` multiplies into the row's weight. The replicate
#' totals `t_r` average the sample's total `t`, and
#' `scale * sum(rscales * (t_r - t)^2)` is the variance [ht_total()] gives
#' for `t`:
#'
#' * the jackknife of `jackknife_layout()`, one replicate per unit, which
#'   sets the unit's rows to 0 and the other free rows of its stratum to
#'   `m / (m - 1)`, with `rscales` each stratum's `fpc * (m - 1) / m`;
#' * for a systematic sample with one start, and for strata walked in
#'   order, which the jackknife declines, successive-difference replicates
#'   in walk order (`successive_factors()`);
#' * for a systematic sample with several starts, the jackknife over the
#'   starts, whose variance is the random group variance of
#'   `replicate_variance()`.
#'
#' Rows above a certainty design's threshold keep a factor of 1 in every
#' replicate. A sample whose every row is certain gets one replicate equal
#' to the sample, with a variance of 0. Returns `note` in place of
#' `factors` when there are no replicates to give.
#'
#' @noRd
replicate_factors <- function(design, units, pop, rows, pi_i, type,
                              ctx = NULL) {
  n <- length(rows)
  if (inherits(design, "drawn_design_certainty")) {
    sp <- certainty_parts(design, pop, ctx)
    free <- !(rows %in% sp$keep[sp$take])
    if (!any(free)) {
      if (length(sp$rest)) {
        return(list(note = empty_rest(design, length(sp$rest))$note))
      }
      return(census_factors(n, type))
    }
    rest <- replicate_factors(design$rest, units[free, , drop = FALSE],
                              sp$rest_data,
                              match(rows[free], sp$keep[sp$rest]),
                              pi_i[free], type, sub_context(ctx, "rest"))
    if (is.null(rest$factors)) return(rest)
    f <- matrix(1, n, ncol(rest$factors))
    f[free, ] <- rest$factors
    rest$factors <- f
    return(rest)
  }
  if (all(is_certain(pi_i))) return(census_factors(n, type))
  if (inherits(design, "drawn_design_systematic")) {
    refuse_fixed_start(design)
    walk <- from_context(ctx, "walk", systematic_positions(design, pop))
    if (replicated(design)) return(start_factors(design, walk, rows, type))
    return(walk_factors(design, walk, rows))
  }
  if (walks_strata(design)) {
    return(strata_walk_factors(design, pop, rows, ctx))
  }
  if (inherits(design, "drawn_design_weighted") && design$method == "poisson") {
    return(list(note = paste0(
      "Poisson sampling selects rows independently, so its sample size is ",
      "random, and deleting rows from such a sample understates its ",
      "variance. Estimate with ht_total() or ht_mean(), or hand the sample ",
      "to `survey` with as_svydesign(), which models Poisson sampling.")))
  }
  lay <- jackknife_layout(design, units, pop, pi_i, ctx = ctx)
  if (!is.null(lay$note)) return(list(note = lay$note))
  if (lay$certain) return(census_factors(n, type))
  jackknife_factors(lay, n, type)
}

#' One replicate equal to the sample, for a sample with no variance
#' @noRd
census_factors <- function(n, type) {
  list(factors = matrix(1, n, 1L), scale = 1, rscales = 1, type = type)
}

#' Delete-a-unit replicates from a jackknife layout
#'
#' `"JK1"` deletes across the whole sample, so it is given only for a
#' jackknife with one stratum, where it is the same replicates as `"JKn"`
#' with the correction in `scale`.
#'
#' @noRd
jackknife_factors <- function(lay, n, type) {
  if (type == "JK1" && lay$n_strata > 1L) {
    return(list(note = paste0(
      "`type = \"JK1\"` deletes units across the whole sample, but this ",
      "sample's jackknife has ", lay$n_strata, " strata, and deleting ",
      "across them counts the differences between strata as sampling ",
      "variance. Use `type = \"JKn\"`, which deletes within them.")))
  }
  groups <- Filter(function(g) g$m >= 2L, lay$groups)
  R <- sum(vapply(groups, function(g) g$m, integer(1)))
  # Every stratum with free units was sampled whole, so nothing varies.
  if (R == 0L) return(census_factors(n, type))
  check_replicate_size(n, R)
  f <- matrix(1, n, R)
  rscales <- numeric(R)
  at <- 0L
  for (g in groups) {
    cols <- at + seq_len(g$m)
    f[g$rows, cols] <- g$m / (g$m - 1)
    f[cbind(g$rows, at + match(g$psu, unique(g$psu)))] <- 0
    rscales[cols] <- g$fpc * (g$m - 1) / g$m
    at <- at + g$m
  }
  jackknife_form(f, rscales, type)
}

#' Replicate factors with their `scale` and `rscales`, as JKn or JK1
#'
#' JKn keeps each replicate's correction in `rscales`; JK1, which has one
#' correction for every replicate, keeps it in `scale`.
#'
#' @noRd
jackknife_form <- function(f, rscales, type) {
  if (type == "JK1") {
    return(list(factors = f, scale = rscales[1L],
                rscales = rep(1, length(rscales)), type = "JK1"))
  }
  list(factors = f, scale = 1, rscales = rscales, type = "JKn")
}

#' The jackknife over the starts of a replicated systematic sample
#'
#' Deleting start `r` sets its rows to 0 and the others to `m / (m - 1)`,
#' and a start that drew no rows still has its replicate, which scales
#' every row. With the correction `1 - 1 / interval`, the variance is
#' `replicate_variance()`'s `(1 - 1 / interval) * var(t_r) / m`.
#'
#' @noRd
start_factors <- function(design, walk, rows, type) {
  m <- systematic_starts(design)
  n <- length(rows)
  check_replicate_size(n, m)
  id <- systematic_replicates(design, walk, rows)
  f <- matrix(m / (m - 1), n, m)
  f[cbind(seq_len(n), match(id, unique(id)))] <- 0
  jackknife_form(f, rep((1 - 1 / design$interval) * (m - 1) / m, m), type)
}

#' Successive-difference replicates for a systematic sample
#'
#' The variance is that of `ht_variance.drawn_design_systematic()`, the
#' term for a random sample size included.
#'
#' @noRd
walk_factors <- function(design, walk, rows) {
  n <- length(rows)
  if (n < 2L) {
    return(list(note = "A variance needs at least two sampled rows."))
  }
  step <- walk_step(design, sum(!is.na(walk)))
  k <- step$k
  r <- step$r
  successive_factors(list(list(at = order(walk[rows]),
                               c = (1 - 1 / k) * n / (n - 1),
                               e = (r / k) * (1 - r / k))), n)
}

#' Successive-difference replicates for strata walked in order
#'
#' The variance is that of `walk_strata_variance()`, each stratum's
#' successive differences at its own sampling fraction, and a stratum with
#' one sampled row of several is refused in the same words.
#'
#' @noRd
strata_walk_factors <- function(design, data, rows, ctx = NULL) {
  g <- srs_groups(design, data, ctx)
  group <- structure(g$code, levels = g$labels, class = "factor")
  note <- lonely_note(group, rows, c("stratum", "strata"), lonely_fix(design))
  if (!is.null(note)) return(list(note = note))
  k <- length(g$N_g)
  pos <- from_context(ctx, "walk", walk_positions(design, data, g$code, k))
  h <- g$code[rows]
  o <- order(h, pos[rows])
  f <- as.numeric(g$n_g) / as.numeric(g$N_g)
  walks <- lapply(seq_len(k), function(s) {
    at <- o[which(h[o] == s)]
    m <- length(at)
    list(at = at, c = if (m >= 2L) (1 - f[s]) * m / (m - 1) else 0, e = 0)
  })
  successive_factors(walks, length(rows))
}

#' Successive-difference replicate factors over one or more walks
#'
#' Each element of `walks` holds the positions in the sample of a walk's
#' rows, in walk order (`at`), the coefficient `c` of half the sum of its
#' squared successive differences of `u = y / pi`, and the coefficient `e`
#' of `mean(u)^2`, the term for a random sample size. The variance of the
#' replicates is the sum over walks of
#' `c / 2 * sum(diff(u)^2) + e * mean(u)^2`.
#'
#' Each pair of neighbours in a walk gets its own row `a` of a Sylvester
#' Hadamard matrix of order `R`, and the `i`-th row of a walk of `m` gets
#' `1 + b * (a_i - a_(i - 1))`, with `a_0` and `a_m` zero and
#' `b = sqrt(c / 8)`. A replicate total then moves by
#' `b * sum(a_i * (u_i - u_(i + 1)))`, and since the rows of the matrix
#' are orthogonal and, past the first, sum to 0, `4 / R` times the sum of
#' squared moves over the `R` replicates is `c / 2 * sum(diff(u)^2)`, and
#' the replicates average the sample's total. The first and last rows of a
#' walk are not paired with each other. The circular form, which pairs
#' them, adds their squared difference, which is large on a frame sorted on
#' something related to `y`. One more row of the matrix moves every row of
#' a walk by `sqrt(e) / (2 * m)` for the random size. Every factor stays
#' above 0, because `c` is below 2 and `e` at most `1 / 4`.
#'
#' The factors are filled in blocks of about a million entries, so the
#' memory beyond the result stays a few blocks whatever the sample size.
#'
#' @noRd
successive_factors <- function(walks, n) {
  pairs <- vapply(walks, function(w) {
    if (length(w$at) >= 2L && w$c > 0) length(w$at) - 1L else 0L
  }, integer(1))
  sized <- vapply(walks, function(w) w$e > 0, logical(1))
  R <- 2^ceiling(log2(sum(pairs) + sum(sized) + 1))
  check_replicate_size(n, R)
  # Row 1 of the matrix, all ones, is left unused. Each walk takes the
  # next rows for its pairs, then one for its random size.
  before <- 1L + cumsum(c(0L, (pairs + sized)[-length(walks)]))
  f <- matrix(1, n, R)
  width <- max(1L, 2^20 %/% max(n, 1L))
  for (from in seq(1L, R, by = width)) {
    cols <- from:min(R, from + width - 1L)
    for (i in seq_along(walks)) {
      w <- walks[[i]]
      if (pairs[i] > 0L) {
        a <- hadamard_entries(before[i] + seq_len(pairs[i]), cols)
        d <- rbind(a, 0)
        d[-1L, ] <- d[-1L, ] - a
        f[w$at, cols] <- f[w$at, cols] + sqrt(w$c / 8) * d
      }
      if (sized[i]) {
        m <- length(w$at)
        h <- hadamard_entries(before[i] + pairs[i] + 1L, cols)
        f[w$at, cols] <- f[w$at, cols] + outer(rep(sqrt(w$e) / (2 * m), m),
                                               h[1L, ])
      }
    }
  }
  list(factors = f, scale = 4 / R, rscales = rep(1, R), type = "other")
}

#' Entries of a Sylvester Hadamard matrix
#'
#' The entry in row `i` and column `j` is `-1` to the number of bits set in
#' both `i - 1` and `j - 1`. Only the rows `k` and columns `cols` asked
#' for are built, as a matrix, with the parity of each 16 bits looked up.
#'
#' @noRd
hadamard_entries <- function(k, cols) {
  x <- outer(as.integer(k) - 1L, as.integer(cols) - 1L, bitwAnd)
  odd <- bitwXor(bit_parity[bitwAnd(x, 65535L) + 1L],
                 bit_parity[bitwShiftR(x, 16L) + 1L])
  matrix(1 - 2 * odd, nrow = length(k))
}

#' The parity of the bits of 0 to 65535
#'
#' Each doubling appends the complement of the parities so far, since
#' setting one more bit flips the parity.
#'
#' @noRd
bit_parity <- local({
  p <- 0L
  for (i in seq_len(16L)) p <- c(p, 1L - p)
  p
})

#' Refuse replicate weights too large to hold in memory
#' @noRd
check_replicate_size <- function(n, R) {
  bytes <- 8 * as.numeric(n) * R
  if (bytes <= pair_limit()) return(invisible(NULL))
  stop("replicate_weights() would build ", format(R, big.mark = ","),
       " replicates of the ", format(n, big.mark = ","), " sampled rows, ",
       "which needs about ", format_gb(bytes), " of memory. Estimate with ",
       "ht_total() or ht_mean(), or hand the sample to `survey` with ",
       "as_svydesign().", call. = FALSE)
}

#' @export
print.drawn_ht <- function(x, ...) {
  if (is.null(x$x)) {
    return(print_estimate(x, "total", "Horvitz-Thompson total"))
  }
  print_estimate(x, "total", "Ratio estimate of the total", lines = c(
    ratio = paste0(format(x$ratio), ", ", ratio_name(x$variable, "y"), " / `",
                   x$x, "` in the sample"),
    `x total` = paste0(format(x$frame_total, big.mark = ","), ", `", x$x,
                       "` over the frame")
  ))
}
