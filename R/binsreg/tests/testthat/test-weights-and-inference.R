test_that("quantile knots average exact rank ties and use relative weights", {
  x <- 1:200
  k <- ifelse(x <= 100, 1, 3)
  expect_equal(genKnot.qs(x, 2, k), c(1, 134, 200))
  expect_equal(genKnot.qs(x, 2, k * .002), c(1, 134, 200))
  expected <- c(1, (1:9) * 10 + 0.5, 100)
  expect_equal(genKnot.qs(1:100, 10), expected)
  expect_equal(genKnot.qs(1:100, 10, rep(3, 100)), expected)
})

test_that("zero weights remove observations and unused clusters", {
  set.seed(902)
  x <- runif(600)
  y <- x + rnorm(600)
  g <- rep(1:100, each=6)
  keep <- g <= 40
  for (fn in list(binsreg, binsglm)) {
    run <- function(i, k, id) {
      suppressWarnings(fn(y[i], x[i], weights=k, cluster=id, nbins=3,
                          vce="HC1", ci=c(1,1), noplot=TRUE))$data.plot[[1]]
    }
    full <- run(seq_along(x), as.numeric(keep), factor(g))
    trimmed <- run(keep, NULL, g[keep])
    expect_equal(full$data.dots$x, trimmed$data.dots$x)
    expect_equal(full$data.ci$ci.l, trimmed$data.ci$ci.l)
    expect_equal(full$data.ci$ci.r, trimmed$data.ci$ci.r)
  }
})

test_that("two-sided fractional Lp tests are invariant to group order", {
  set.seed(445)
  x <- runif(600)
  g <- rep(0:1, 300)
  y <- (x - .5) * (2*g - 1) + rnorm(600, sd=.2)
  stat <- function(group) {
    capture.output(fit <- suppressWarnings(binspwc(y, x, by=group, bynbins=4, pwc=c(1,1),
                   lp=1.5, nsims=39, simsseed=123, masspoints="off")))
    fit$tstat[1,1]
  }
  ref <- stat(g)
  expect_true(is.finite(ref) && ref > 0)
  expect_equal(ref, stat(1-g))
})

test_that("decreasing inverse links give ordered intervals", {
  set.seed(201)
  x <- runif(450)
  y <- exp(x + rnorm(length(x), sd=.1))
  fit <- suppressWarnings(binsglm(y, x, family=Gamma(), nbins=4, ci=c(1,1),
                                 noplot=TRUE))$data.plot[[1]]
  expect_true(all(fit$data.ci$ci.l < fit$data.ci$ci.r))
})
