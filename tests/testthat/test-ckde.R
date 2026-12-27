# Kernel density at the calendar years 'at', computed directly from its definition
direct_kde <- function(at, dates, weights, bw) {
  sapply(at, function(year) sum(weights * dnorm(year, mean = dates, sd = bw)))
}

test_that("ckde() keeps the dates close to both ends of the sampled range", {
  dates <- seq(7000, 3000, -10)
  n <- length(dates)
  sims <- structure(list(sdates = rbind(dates, dates), weight = rep(1 / n, n)),
                    class = c("simdates", "list"))
  res <- ckde(sims, timeRange = c(7000, 3000), bw = 200, normalised = TRUE)
  # As a ratio: the densities are so small that a tolerance on them would be absolute
  expect_equal(res$res.matrix[, 1] / direct_kde(7000:3000, dates, 1 / n, 200),
               rep(1, 4001), tolerance = 1e-2)
})

test_that("ckde() keeps these dates with weights and bootstrapped samples", {
  dates <- seq(7000, 3000, -10)
  w <- seq(1, 2, length.out = length(dates))
  w <- w / sum(w)
  expected <- direct_kde(7000:3000, dates, w, 200)

  sims <- structure(list(sdates = rbind(dates, dates), weight = w),
                    class = c("simdates", "list"))
  res <- ckde(sims, timeRange = c(7000, 3000), bw = 200)
  expect_equal(res$res.matrix[, 1] / expected, rep(1, 4001), tolerance = 1e-2)

  sims$weight <- rbind(w, w)
  res <- ckde(sims, timeRange = c(7000, 3000), bw = 200)
  expect_equal(res$res.matrix[, 1] / expected, rep(1, 4001), tolerance = 1e-2)
})
