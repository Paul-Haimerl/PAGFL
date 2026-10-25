# Tests for the per-lambda IC path returned as IC$lambda_grid by pagfl() and fuse_time()

grid_cols <- c("lambda", "IC", "msr", "K")

# Everything that must hold for a lambda_grid, independent of the estimator
check_grid <- function(estim, lambda) {
  grid <- estim$IC$lambda_grid
  expect_true(is.matrix(grid))
  expect_equal(dim(grid), c(length(lambda), 4L))
  expect_equal(colnames(grid), grid_cols)
  # Rows are sorted ascending and are a permutation of the supplied grid
  expect_equal(unname(grid[, "lambda"]), sort(lambda))
  # Exactly one starred row, and it is the one that was returned
  star <- which(rownames(grid) == "*")
  expect_length(star, 1L)
  expect_equal(unname(grid[star, "lambda"]), estim$IC$lambda)
  expect_equal(unname(grid[star, "IC"]), estim$IC$IC)
  expect_equal(unname(grid[star, "msr"]), estim$IC$msr)
  expect_equal(unname(grid[star, "K"]), as.numeric(estim$groups$n_groups))
  # The star marks the IC minimum, ties broken first-wins as by which.min
  expect_equal(star, unname(which.min(grid[, "IC"])))
  # K is a positive whole number at every grid point
  expect_true(all(grid[, "K"] >= 1))
  expect_equal(grid[, "K"], round(grid[, "K"]), ignore_attr = TRUE)
  invisible(grid)
}

pagfl_df <- function() {
  set.seed(1)
  sim <- sim_DGP(N = 20, n_periods = 50, p = 2, n_groups = 3)
  X <- sim$X
  colnames(X) <- c("a", "b")
  data.frame(y = c(sim$y), X, i = rep(1:20, each = 50), t = rep(1:50, 20))
}

fuse_df <- function() {
  set.seed(2)
  sim <- sim_tv_DGP(N = 10, n_periods = 50, intercept = FALSE, p = 1, n_groups = 2)
  data.frame(y = c(sim$y), x = c(sim$X), i = rep(1:10, each = 50), t = rep(1:50, 10))
}

test_that("pagfl returns a valid lambda_grid", {
  skip_on_cran()
  df <- pagfl_df()
  lambda <- c(0.01, 0.1, 1, 10, 50)
  estim <- pagfl(y ~ a + b, data = df, index = c("i", "t"), lambda = lambda, verbose = FALSE)
  grid <- check_grid(estim, lambda)
  # The path must be informative, not the same fit repeated: K varies across the
  # grid, the largest lambda fuses everything, and the IC minimum recovers K = 3
  expect_gt(length(unique(grid[, "K"])), 1)
  expect_equal(unname(grid[nrow(grid), "K"]), 1)
  expect_equal(estim$groups$n_groups, 3)
})

test_that("fuse_time returns a valid lambda_grid", {
  skip_on_cran()
  df <- fuse_df()
  lambda <- c(0.1, 5, 20, 500)
  estim <- fuse_time(y ~ x - 1, data = df, index = c("i", "t"), lambda = lambda, d = 3, M = 2, verbose = FALSE)
  grid <- check_grid(estim, lambda)
  expect_gt(length(unique(grid[, "K"])), 1)
  expect_equal(unname(grid[nrow(grid), "K"]), 1)
  expect_equal(estim$groups$n_groups, 2)
})

test_that("an unsorted lambda grid is returned sorted with the correct row starred", {
  skip_on_cran()
  df <- pagfl_df()
  lambda <- c(0.01, 0.1, 1, 10)
  sorted <- pagfl(y ~ a + b, data = df, index = c("i", "t"), lambda = lambda, verbose = FALSE)
  shuffled <- pagfl(y ~ a + b, data = df, index = c("i", "t"), lambda = lambda[c(3, 1, 4, 2)], verbose = FALSE)
  check_grid(shuffled, lambda[c(3, 1, 4, 2)])
  # Input order must not change the reported path at all
  expect_equal(sorted$IC$lambda_grid, shuffled$IC$lambda_grid)
  expect_equal(sorted$IC$lambda, shuffled$IC$lambda)
})

test_that("a single lambda yields a one-row starred matrix", {
  skip_on_cran()
  df <- pagfl_df()
  estim <- pagfl(y ~ a + b, data = df, index = c("i", "t"), lambda = 1, verbose = FALSE)
  grid <- check_grid(estim, 1)
  expect_equal(rownames(grid), "*")

  estim_tv <- fuse_time(y ~ x - 1, data = fuse_df(), index = c("i", "t"), lambda = 5, d = 3, M = 2, verbose = FALSE)
  expect_equal(rownames(check_grid(estim_tv, 5)), "*")
})

test_that("the lambda_grid is identical on the serial and the parallel path", {
  skip_on_cran()
  df <- pagfl_df()
  # length(lambda) > 2 is the gate that engages the parallelFor over the grid
  lambda <- c(0.01, 0.1, 1, 10)
  par <- pagfl(y ~ a + b, data = df, index = c("i", "t"), lambda = lambda, parallel = TRUE, verbose = FALSE)
  ser <- pagfl(y ~ a + b, data = df, index = c("i", "t"), lambda = lambda, parallel = FALSE, verbose = FALSE)
  expect_equal(par$IC$lambda_grid, ser$IC$lambda_grid)

  df_tv <- fuse_df()
  lambda_tv <- c(0.1, 1, 5, 20)
  par_tv <- fuse_time(y ~ x - 1, data = df_tv, index = c("i", "t"), lambda = lambda_tv, d = 3, M = 2, parallel = TRUE, verbose = FALSE)
  ser_tv <- fuse_time(y ~ x - 1, data = df_tv, index = c("i", "t"), lambda = lambda_tv, d = 3, M = 2, parallel = FALSE, verbose = FALSE)
  expect_equal(par_tv$IC$lambda_grid, ser_tv$IC$lambda_grid)
})

test_that("pagfl and fuse_time organize the IC object identically", {
  skip_on_cran()
  estim <- pagfl(y ~ a + b, data = pagfl_df(), index = c("i", "t"), lambda = c(0.1, 1, 10), verbose = FALSE)
  estim_tv <- fuse_time(y ~ x - 1, data = fuse_df(), index = c("i", "t"), lambda = c(1, 5, 20), d = 3, M = 2, verbose = FALSE)
  expect_equal(names(estim$IC), c("IC", "lambda", "msr", "lambda_grid"))
  expect_equal(names(estim$IC), names(estim_tv$IC))
  expect_equal(colnames(estim$IC$lambda_grid), colnames(estim_tv$IC$lambda_grid))
  # The oracle functions have no grid to report and keep their two-element IC
  oracle <- grouped_plm(y ~ a + b, data = pagfl_df(), index = c("i", "t"), groups = estim$groups$groups, verbose = FALSE)
  expect_equal(names(oracle$IC), c("IC", "msr"))
})
