# A data frame column can itself be a list or a matrix. Neither can serve as a
# grouping or ordering key, and before this check two designs failed silently
# rather than loudly.

odd_df <- function() {
  d <- data.frame(id = 1:20)
  d$lst <- as.list(rep(c("a", "b"), 10))
  d$mat <- matrix(1:40, nrow = 20)
  d
}

test_that("a matrix column is refused rather than silently mis-grouped", {
  d <- odd_df()
  # unique() on a matrix column works element-wise, which silently yields one
  # row from a twenty-row frame rather than an error.
  expect_error(draw(d, design_cluster("mat", n_clusters = 1), seed = 1),
               "which is a 2-dimensional matrix column")
  expect_error(draw(d, design_stratified("mat", n = 4), seed = 1),
               "which is a 2-dimensional matrix column")
  expect_error(draw(d, design_multistage("mat", n_clusters = 1, n = 2), seed = 1),
               "which is a 2-dimensional matrix column")
})

test_that("a list column is refused rather than failing inside base R", {
  d <- odd_df()
  # order() on a list column raises "unimplemented type 'list'" from base R.
  expect_error(draw(d, design_stratified("lst", n = 4), seed = 1),
               "which is a list column")
  expect_error(draw(d, design_systematic(interval = 2, order_by = "lst"), seed = 1),
               "which is a list column")
  expect_error(draw(d, design_cluster("lst", n_clusters = 1), seed = 1),
               "which is a list column")
})

test_that("the error names the offending column and the argument", {
  d <- odd_df()
  expect_error(draw(d, design_stratified(c("id", "mat"), n = 4), seed = 1),
               "`strata` names `mat`")
  expect_error(draw(d, design_systematic(interval = 2, order_by = "lst"), seed = 1),
               "`order_by` names `lst`")
})

test_that("inclusion_prob refuses them too, not just draw()", {
  d <- odd_df()
  expect_error(inclusion_prob(d, design_cluster("mat", n_clusters = 1)),
               "2-dimensional matrix column")
  expect_error(inclusion_prob(d, design_stratified("lst", n = 4)),
               "list column")
})

test_that("factors and ordinary vectors are still accepted", {
  d <- data.frame(
    id = 1:20,
    f  = factor(rep(c("a", "b"), 10)),
    ch = rep(c("x", "y"), 10),
    nu = as.numeric(rep(1:2, 10)),
    dt = rep(as.Date("2020-01-01") + 0:1, 10)
  )
  for (col in c("f", "ch", "nu", "dt")) {
    expect_equal(nrow(draw(d, design_stratified(col, n = 4), seed = 1)), 4,
                 info = col)
    expect_equal(nrow(draw(d, design_cluster(col, n_clusters = 1), seed = 1)), 10,
                 info = col)
  }
  expect_equal(nrow(draw(d, design_systematic(interval = 2, order_by = "nu"),
                         seed = 1)), 10)
})

# A blank field read from a file arrives as "". It is a key value like any
# other, so a frame whose blank is relabelled "_", which sorts to the same
# place, must give the same probabilities and the same draw.
blank_frame <- function(blank = "") {
  data.frame(
    id = 1:30,
    g = rep(c(blank, "a", "b"), each = 10),
    v = c(seq(-20, 20, length.out = 10), seq(-1, 1, length.out = 10),
          seq(-1, 1, length.out = 10)),
    w = c(1000, rep(1:29)),
    y = 1:30
  )
}

test_that("an empty-string stratum is a stratum like any other", {
  d <- blank_frame()
  ref <- blank_frame("_")
  for (des in list(
    design_stratified("g", n = 9),
    design_stratified("g", n = 9, allocation = "neyman", allocation_by = "v",
                      min_per_stratum = 1),
    design_certainty("w", threshold = 500,
                     rest = design_stratified("g", n = 6, min_per_stratum = 2))
  )) {
    expect_equal(inclusion_prob(d, des), inclusion_prob(ref, des))
    expect_equal(joint_prob(d, des, rows = c(2, 3, 12)),
                 joint_prob(ref, des, rows = c(2, 3, 12)))
    s <- draw(d, des, seed = 1, weights = TRUE)
    expect_identical(s$id, draw(ref, des, seed = 1, weights = TRUE)$id)
    expect_false(anyNA(s$.prob))
    expect_equal(ht_total(s, "y")$se, ht_total(draw(ref, des, seed = 1,
                                                    weights = TRUE), "y")$se)
  }
  # Neyman reads the blank stratum's spread, the largest of the three.
  ney <- design_stratified("g", n = 9, allocation = "neyman",
                           allocation_by = "v", min_per_stratum = 1)
  p <- inclusion_prob(d, ney)
  expect_gt(p[1], p[11])
  expect_equal(sum(p), 9)
})

test_that("an empty-string cluster is a cluster like any other", {
  d <- data.frame(id = 1:40, cl = rep(c("", "a", "b", "c"), each = 10),
                  y = 41:80)
  ref <- d
  ref$cl[ref$cl == ""] <- "_"
  des <- design_multistage("cl", n_clusters = 2, n = 6)
  expect_equal(inclusion_prob(d, des), rep(0.15, 40))
  expect_equal(joint_prob(d, des, rows = c(1, 2, 11)),
               joint_prob(ref, des, rows = c(1, 2, 11)))
  s <- draw(d, des, seed = 1, weights = TRUE)
  expect_false(anyNA(s$.prob))
  expect_true(is.finite(ht_total(s, "y")$total))

  cs <- draw(d, design_cluster("cl", n_clusters = 4), seed = 1,
             weights = TRUE)
  sm <- sample_summary(cs)
  expect_equal(sm$by_group$group, c("(blank)", "a", "b", "c"))
  expect_equal(sm$by_group$in_frame, rep(10L, 4))

  cd <- design_cluster("cl", n_clusters = 2)
  expect_equal(joint_prob(d, cd, rows = c(1, 2, 11)),
               joint_prob(ref, cd, rows = c(1, 2, 11)))
  for (seed in 1:3) {
    s <- draw(d, cd, seed = seed, weights = TRUE)
    r <- ht_total(s, "y")
    expect_equal(r$method, "analytic")
    expect_equal(r$se, ht_total(draw(ref, cd, seed = seed, weights = TRUE),
                                "y")$se)
  }
})

test_that("a carriage return inside a key value cannot merge two strata", {
  # Joined with a carriage return, ("x\ry", "z") and ("x", "y\rz") read the
  # same. Keyed on codes, they stay two strata of ten.
  d <- data.frame(id = 1:20, a = rep(c("x\ry", "x"), each = 10),
                  b = rep(c("z", "y\rz"), each = 10))
  des <- design_stratified(c("a", "b"), n = 4, allocation = "equal")
  expect_equal(inclusion_prob(d, des), rep(0.2, 20))
  s <- draw(d, des, seed = 1)
  expect_equal(as.vector(table(s$a)), c(2L, 2L))
})

test_that("blank values are shown as (blank) and columns joined with ' . '", {
  d <- data.frame(a = c("", "x", "x"), b = c("p", "", "q"))
  expect_equal(drawn:::group_label(levels(drawn:::group_key(d, c("a", "b")))),
               c("(blank) . p", "x . (blank)", "x . q"))
})

test_that("keys follow factor levels and byte order, not the locale", {
  d <- data.frame(ch = c("b", "a", "B", "_"),
                  f = factor(c("lo", "hi", "lo", "mid"),
                             levels = c("lo", "mid", "hi")),
                  n = c(10, 2, 1, 2))
  expect_equal(levels(drawn:::group_key(d, "ch")), c("B", "_", "a", "b"))
  expect_equal(levels(drawn:::group_key(d, "f")), c("lo", "mid", "hi"))
  expect_equal(levels(drawn:::group_key(d, "n")), c("1", "2", "10"))
  with_other_collation(
    expect_equal(levels(drawn:::group_key(d, "ch")), c("B", "_", "a", "b"))
  )
})

test_that("many nested strata are keyed in time linear in the rows", {
  skip_on_cran()
  # 2,000 counties by 20,000 tracts is 40 million combinations, of which
  # 20,000 occur. Crossing every level ran out of memory.
  tract <- rep(seq_len(20000), each = 2)
  d <- data.frame(county = sprintf("C%04d", tract %% 2000),
                  tract = sprintf("T%05d", tract))
  des <- design_stratified(c("county", "tract"), n = 20000,
                           min_per_stratum = 1)
  took <- system.time({
    key <- drawn:::group_key(d, c("county", "tract"))
    p <- inclusion_prob(d, des)
  })[["elapsed"]]
  expect_equal(nlevels(key), 20000L)
  expect_equal(p, rep(0.5, 40000))
  expect_lt(took, 20)
})

test_that("an unmarked and a UTF-8 cluster label with the same bytes are one", {
  # In the C locale match() told them apart, so selection counted one
  # cluster as two while sample_summary() keyed them as one stratum.
  plain <- "Z\xc3\xbcrich"
  marked <- plain
  Encoding(marked) <- "UTF-8"
  d <- data.frame(id = 1:27, cl = rep(c(plain, marked, "Bern", "Basel"),
                                      times = c(4, 5, 9, 9)))
  run <- function() {
    list(codes = drawn:::cluster_codes(d$cl),
         pi = inclusion_prob(d, design_cluster("cl", n_clusters = 2)))
  }
  for (utf8 in c(FALSE, TRUE)) {
    out <- with_ctype(run(), utf8 = utf8)
    expect_identical(out$codes, rep(1:3, each = 9))
    expect_equal(out$pi, rep(2 / 3, 27))
  }
})

test_that("text of unknown encoding is keyed by its bytes", {
  # read.csv() and readLines() leave text unmarked unless told the file's
  # encoding. A radix sort refuses unmarked non-ASCII text, which stopped
  # every grouped or ordered path. ASCII stand-ins that sort the same way
  # give the same rows.
  site <- c("Z\xc3\xbcrich", "Bern", "Gen\xc3\xa8ve", "Basel")
  Encoding(site) <- "unknown"
  plain <- c("Zurich", "Bern", "Geneve", "Basel")
  sizes <- c(7, 11, 9, 13)
  d <- data.frame(id = 1:40, site = rep(site, times = sizes),
                  y = (1:40 * 7) %% 23)
  a <- d
  a$site <- rep(plain, times = sizes)
  keyed <- site[c(4, 2, 3, 1)]
  strat <- design_stratified("site", n = 10)
  walk <- design_systematic(interval = 4, order_by = "site")
  run <- function(data) {
    s <- draw(data, strat, seed = 1, weights = TRUE)
    cs <- draw(data, design_cluster("site", n_clusters = 2), seed = 1,
               weights = TRUE)
    list(levels = levels(drawn:::group_key(data, "site")),
         strat = s$id,
         pi = inclusion_prob(data, strat),
         walk = draw(data, walk, seed = 2)$id,
         by = ht_total(s, "y", by = "site")$site,
         by_se = ht_total(s, "y", by = "site")$se,
         level = ht_mean(s, "site")$level,
         groups = sample_summary(cs)$by_group$group,
         se = ht_total(s, "y")$se)
  }
  out <- run(d)
  expect_identical(out$levels, keyed)
  expect_identical(out$by, keyed)
  expect_identical(out$level, keyed)
  ref <- run(a)
  expect_identical(out$groups, keyed[match(ref$groups, plain[c(4, 2, 3, 1)])])
  for (part in c("strat", "pi", "walk", "by_se", "se")) {
    expect_identical(out[[part]], ref[[part]], label = part)
  }
  expect_identical(with_other_collation(run(d)), out)

  skip_if_not_installed("survey")
  s <- draw(d, strat, seed = 1, weights = TRUE)
  expect_equal(survey::SE(survey::svytotal(~y, as_svydesign(s)))[[1]],
               out$se)

  # read.csv() of a Windows-1252 file in a UTF-8 session gives Latin-1
  # bytes, which are not valid UTF-8. Labels are made from them by byte.
  latin <- c("Z\xfcrich", "Bern", "Gen\xe8ve", "Basel")
  l <- d
  l$site <- rep(latin, times = sizes)
  keyed <- latin[c(4, 2, 3, 1)]
  with_ctype({
    s <- draw(l, strat, seed = 1, weights = TRUE)
    expect_identical(s$id, out$strat)
    tot <- ht_total(s, "y", by = "site")
    expect_identical(tot$site, keyed)
    expect_identical(tot$se, out$by_se)
    expect_identical(ht_mean(s, "site")$level, keyed)
    expect_output(print(ht_mean(s, "y", by = "site")), "Basel",
                  useBytes = TRUE)
    cs <- draw(l, design_cluster("site", n_clusters = 2), seed = 1,
               weights = TRUE)
    expect_output(print(sample_summary(cs)), "in frame", useBytes = TRUE)
    svy <- as_svydesign(s)
    expect_equal(survey::SE(survey::svytotal(~y, svy))[[1]], out$se)
    by_svy <- survey::svyby(~y, ~site, svy, survey::svytotal)
    expect_equal(unname(by_svy$se[match(keyed, by_svy$site)]), tot$se)
  })
})

test_that("the parts of a Period or an Interval keep keys apart", {
  d <- data.frame(id = 1:12)
  d$p <- lubridate::minutes(rep(c(10, 2, 3), 4))
  d$v <- lubridate::interval(as.Date("2024-01-01") + rep(1:3, 4),
                             as.Date("2024-01-02") + rep(1:3, 4))
  for (col in c("p", "v")) {
    expect_equal(as.numeric(inclusion_prob(d, design_cluster(col, 1))),
                 rep(1 / 3, 12), info = col)
    expect_equal(allocation_table(d, design_stratified(col, 6))$n,
                 c(2L, 2L, 2L), info = col)
  }
  # In order of length, not of text.
  tab <- allocation_table(d, design_stratified("p", 6))
  expect_equal(lubridate::period_to_seconds(tab$p), c(120, 180, 600))
})

test_that("integer64 values are read as numbers, not as bits", {
  skip_if_not_installed("bit64")
  id <- bit64::as.integer64(rep(c("7000000000", "-3000000000"), each = 5))
  d <- data.frame(id = id, k = bit64::as.integer64(1:10))
  half <- rep(0.5, 10)
  expect_equal(as.numeric(inclusion_prob(d, design_cluster("id", 1))), half)
  expect_equal(as.numeric(inclusion_prob(d, design_stratified("id", 5,
                 allocation = c("7000000000" = 3, "-3000000000" = 2)))),
               rep(c(0.6, 0.4), each = 5))
  expect_equal(as.numeric(inclusion_prob(d, design_certainty("k", 8,
                                                      design_simple(2)))),
               rep(c(2 / 7, 1), c(7, 3)))
  plain <- transform(d, k = as.numeric(k))
  w <- design_weighted("k", 3, method = "systematic")
  expect_equal(inclusion_prob(d, w), inclusion_prob(plain, w))
  s <- draw(d, design_simple(6), seed = 1, weights = TRUE)
  p <- draw(plain, design_simple(6), seed = 1, weights = TRUE)
  expect_equal(ht_total(s, "k")$total, ht_total(p, "k")$total)
  expect_equal(ht_quantile(s, "k")$quantile, ht_quantile(p, "k")$quantile)
  text <- c("-9223372036854775807", "9223372036854775807", "0", "-1",
            "4294967296", "-4294967296", "123456789012345678", NA,
            "2147483648", "-2147483648", "1000000000")
  x <- bit64::as.integer64(text)
  expect_equal(int64_text(x), text)
  expect_equal(order(int64_words(x[!is.na(x)])), order(bit64::rank.integer64(
    x[!is.na(x)])))
  # Ids that a double cannot tell apart are two clusters.
  near <- bit64::as.integer64(c("9007199254740992", "9007199254740993"))
  expect_equal(as.numeric(inclusion_prob(data.frame(id = near),
                                         design_cluster("id", 1))),
               c(0.5, 0.5))
})

test_that("raw keys work, and whole doubles match counts named in full", {
  d <- data.frame(r = as.raw(rep(1:2, 5)), g = rep(c(1e5, 2e5), 5))
  expect_equal(nrow(draw(d, design_stratified("r", 2), seed = 1)), 2L)
  expect_equal(nrow(draw(d, design_systematic(n = 2, order_by = "r"),
                         seed = 1)), 2L)
  s <- draw(d, design_stratified("g", allocation = c("100000" = 2,
                                                     "200000" = 3)), seed = 1)
  expect_equal(as.integer(table(s$g)), 2:3)
  # Names as table() and as.character() write them.
  s <- draw(d, design_stratified("g", allocation = c(table(d$g)) - 2), seed = 1,
            weights = TRUE)
  expect_equal(as.integer(table(s$g)), c(3L, 3L))
  s$y <- 1:6
  gap <- function(nm) {
    ht_mean(s, "y", by = "g", contrast = stats::setNames(c(1, -1), nm))$contrast
  }
  expect_equal(gap(c("1e+05", "2e+05")), gap(c("100000", "200000")))
})

test_that("Interval keys keep fractions of a second and missing values", {
  at <- as.POSIXct("2024-01-01", tz = "UTC") + rep(c(0.25, 0.5), 5)
  end <- as.POSIXct("2024-01-02", tz = "UTC")
  d <- data.frame(id = 1:10)
  d$end <- lubridate::interval(end - 86400, end + rep(c(0.25, 0.5), 5))
  d$both <- lubridate::interval(at, at + 60)
  for (col in c("end", "both")) {
    expect_equal(nrow(draw(d, design_cluster(col, 1), seed = 1)), 5L, info = col)
  }
  d$end[1:2] <- lubridate::interval(NA, NA)
  expect_error(draw(d, design_stratified("end", 4)), "missing stratum key")
})
