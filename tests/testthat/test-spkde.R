test_that("spkde() applies bins to both the focal and the backsight year", {
  x <- calibrate(c(4800, 4800, 4800, 5000, 4700), rep(30, 5), verbose = FALSE)
  coords <- cbind(c(20, 21, 22, 70, 50), c(20, 21, 20, 70, 40))
  bins <- c("a_1", "a_1", "a_1", "b_1", "c_1")
  map <- function(focalyear, ...) {
    spkde(x, coords = coords, sbw = 15, focalyear = focalyear, tbw = 50,
          win = spatstat.geom::owin(c(0, 100), c(0, 100)), cellres = 5,
          bins = bins, spjitter = FALSE, verbose = FALSE, ...)
  }

  # t0 is the intensity at the backsight year: the focal map of that year
  t0 <- map(5500, backsight = 200, changexpr = expression(t0))$change
  expect_equal(as.matrix(t0), as.matrix(map(5700)$focal))
})
