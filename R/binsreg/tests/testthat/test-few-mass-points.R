test_that("discrete x gives one mean and robust interval per value", {
  set.seed(1)
  x <- sample(8:21, 3000, replace=TRUE)
  y <- 0.05 * x + rnorm(length(x))
  values <- sort(unique(x))
  means <- as.numeric(tapply(y, x, mean))
  counts <- as.numeric(table(x))
  default <- suppressWarnings(binsreg(y, x, noplot=TRUE))
  expect_equal(default$data.plot[[1]]$data.dots$fit, means)

  for (type in c("HC0", "HC1")) {
    result <- suppressWarnings(binsreg(y, x, ci=c(0, 0), vce=type, noplot=TRUE))$data.plot[[1]]
    ref <- lm(y ~ 0 + factor(x))
    arm <- qnorm(.975) * sqrt(unname(diag(sandwich::vcovHC(ref, type=type))))
    expect_equal(result$data.dots$x, values)
    expect_equal(result$data.dots$n, counts)
    expect_equal(result$data.ci$n, counts)
    expect_equal(result$data.ci$ci.l, means - arm)
    expect_equal(result$data.ci$ci.r, means + arm)
  }
})

test_that("grouped fits use the support and controls of each group", {
  set.seed(14)
  g <- rep(0:1, c(303, 505))
  x <- c(rep(c(2, 4, 8), 101), rep(c(0, 2, 4, 6, 8), 101))
  w <- rnorm(length(x))
  y <- x / 4 + g + w + rnorm(length(x))
  for (fn in list(binsreg, binsglm, binsqreg)) {
    args <- list(ci=c(0, 0), noplot=TRUE)
    outcome <- y
    if (identical(fn, binsglm)) {
      args$family <- binomial()
      outcome <- as.numeric(y > 1.5)
    }
    grouped <- suppressWarnings(do.call(fn, c(list(y=outcome, x=x, w=w, by=g), args)))
    expect_length(grouped$data.plot, 2)
    for (i in 1:2) {
      use <- g == (i - 1)
      sub <- list(y=outcome[use], x=x[use], w=w[use])
      separate <- suppressWarnings(do.call(fn, c(sub, args)))$data.plot[[1]]
      result <- grouped$data.plot[[i]]
      expect_equal(result$data.dots$x, sort(unique(x[use])))
      expect_equal(result$data.dots$fit, separate$data.dots$fit)
      expect_equal(result$data.ci$ci.l, separate$data.ci$ci.l)
      expect_equal(result$data.ci$ci.r, separate$data.ci$ci.r)
    }
  }
})

test_that("a single support point needs no factor contrasts", {
  set.seed(14)
  y <- rnorm(201)
  x <- rep(7, length(y))
  for (fn in list(binsreg, binsglm, binsqreg)) {
    result <- suppressWarnings(fn(y, x, ci=c(0, 0), noplot=TRUE))$data.plot[[1]]
    expected <- if (identical(fn, binsqreg)) median(y) else mean(y)
    expect_equal(result$data.dots$x, 7)
    expect_equal(result$data.dots$n, length(y))
    expect_equal(result$data.dots$fit, expected)
    expect_lt(result$data.ci$ci.l, expected)
    expect_gt(result$data.ci$ci.r, expected)
  }
})

test_that("saturated quantile fits retain the dots without estimating a variance", {
  x <- 12:1
  y <- sin(x)
  dots <- suppressWarnings(binsqreg(y, x, noplot=TRUE))$data.plot[[1]]$data.dots
  expect_equal(dots$fit, y[order(x)])
  fit <- suppressWarnings(binsqreg(y, x, ci=c(0, 0), noplot=TRUE))$data.plot[[1]]
  expect_equal(fit$data.dots$fit, dots$fit)
  expect_true(all(is.na(fit$data.ci$ci.l)))
  expect_true(all(is.na(fit$data.ci$ci.r)))
})

test_that("HC0 uses unadjusted scores while clustered inference is unchanged", {
  set.seed(14)
  x <- rep(1:5, 60)
  y <- rnorm(length(x))
  cl <- rep(1:60, each=5)
  model <- lm(y ~ 0 + factor(x))
  expect_equal(binsreg.vcov(model, "HC0", NULL), sandwich::vcovHC(model, type="HC0"))
  expect_equal(binsreg.vcov(model, "HC0", cl), sandwich::vcovCL(model, type="HC0", cluster=cl))
  fit <- glm(as.numeric(y > 0) ~ 0 + factor(x), family=binomial())
  expect_equal(binsreg.vcov(fit, "HC0", NULL), sandwich::vcovHC(fit, type="HC0"))
})
