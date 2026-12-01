test_that("zero lambda and duplicate units agree across serial and parallel fits", {
  t <- rep(seq_len(20), 4)
  i <- rep(seq_len(4), each = 20)
  x <- sin(t) + rep(c(0, 0, 0.2, -0.2), each = 20) * cos(2 * t)
  y <- 2 * sin(t) + rep(c(0, 0, 0.3, -0.3), each = 20) * cos(t)
  panel <- data.frame(y, x, i, t)
  expect_identical(unname(as.matrix(panel[1:20, c("y", "x")])),
                   unname(as.matrix(panel[21:40, c("y", "x")])))

  fit <- function(parallel) fuse_time(
    y ~ x - 1, panel, index = c("i", "t"), lambda = c(0, 0.1, 0.5),
    d = 2, M = 1, max_iter = 20, parallel = parallel, verbose = FALSE
  )
  serial <- fit(FALSE)
  parallel <- fit(TRUE)

  expect_identical(serial$groups, parallel$groups)
  expect_identical(serial$convergence, parallel$convergence)
  expect_equal(serial$coefficients, parallel$coefficients, tolerance = 1e-12)
  expect_equal(serial$fitted, parallel$fitted, tolerance = 1e-12)
  expect_equal(serial$residuals, parallel$residuals, tolerance = 1e-12)
  expect_equal(serial$IC$lambda_grid, parallel$IC$lambda_grid, tolerance = 1e-12)
  expect_identical(is.na(serial$IC$lambda_grid), is.na(parallel$IC$lambda_grid))
  expect_identical(is.nan(serial$IC$lambda_grid), is.nan(parallel$IC$lambda_grid))
  expect_identical(is.infinite(serial$IC$lambda_grid),
                   is.infinite(parallel$IC$lambda_grid))
})

test_that("unit row scans preserve interleaved order and ignored IDs", {
  i <- c(2L, 0L, 1L, 3L, 4L, 2L, 5L, 1L, 3L, 4L, 1L, 2L, 3L, 6L)
  x <- c(10, 101, Inf, NaN, Inf, 14, -Inf, 5, 4, NaN, 9, 18, 8, 77)
  expected <- x
  for (unit in 1:4) {
    at <- which(i == unit)
    finite <- x[at][is.finite(x[at])]
    if (length(finite)) expected[at] <- x[at] - mean(finite)
  }
  actual <- c(PAGFL:::demeanIndVec(x, 4L, i))
  expect_identical(is.na(actual), is.na(expected))
  expect_identical(is.nan(actual), is.nan(expected))
  expect_identical(is.infinite(actual), is.infinite(expected))
  expect_identical(sign(actual[is.infinite(actual)]),
                   sign(expected[is.infinite(expected)]))
  expect_equal(actual[is.finite(actual)], expected[is.finite(expected)])
  expect_identical(actual[i %in% c(0L, 5L, 6L)], x[i %in% c(0L, 5L, 6L)])

  # PGMM drops the first row of each unit before matching the shorter y vector.
  original_i <- c(2L, 1L, 2L, 3L, 1L, 3L, 2L, 1L, 3L)
  pgmm_i <- original_i[duplicated(original_i)]
  y <- c(1, 9, 3, 5, 7, 15)
  expected_fe <- numeric(length(pgmm_i))
  for (unit in 1:3) {
    at <- which(pgmm_i == unit)
    expected_fe[at] <- mean(y[at])
  }
  expect_equal(c(PAGFL:::getFE(y, original_i, 3L, "PGMM")), expected_fe)
})

test_that("direct Rcpp calls default to full lambda output", {
  expect_identical(formals(PAGFL:::pagfl_routine)$compact, FALSE)
  expect_identical(formals(PAGFL:::fuse_time_routine)$compact, FALSE)
  i <- rep(1:4, each = 20)
  t <- rep(1:20, 4)
  x <- sin(t / 3) + i * cos(t / 4) / 10
  y <- x * ifelse(i <= 2, 1, -0.7) + i / 5 + cos(t / 2) / 10
  args <- list(
    y = y, X = matrix(x, ncol = 1), X_global = matrix(), X_ind = matrix(),
    method = "PLS", Z = matrix(), i_index = i, t_index = t, N = 4L,
    p_global = 0L, p_ind = 0L, ind_names = character(),
    i_labels = as.character(1:4), bias_correc = FALSE,
    lambda_vec = c(0.2, 0.4), kappa = 2, min_group_frac = 0,
    max_iter = 20L, tol_convergence = 1e-7, tol_group = 1e-3,
    varrho = 1, rho = 0.05, parallel = FALSE, verbose = FALSE
  )
  full <- do.call(PAGFL:::pagfl_routine, args)
  compact <- do.call(PAGFL:::pagfl_routine, c(args, list(compact = TRUE)))
  expect_length(full, 2)
  winner <- which.min(vapply(compact, function(z) z$IC$IC, numeric(1)))
  for (j in seq_along(full)) {
    expect_length(full[[j]]$IC$fitted, length(y))
    expect_length(full[[j]]$IC$resid, length(y))
    expect_length(compact[[j]]$IC$fitted, if (j == winner) length(y) else 0)
    expect_length(compact[[j]]$IC$resid, if (j == winner) length(y) else 0)
    expect_equal(full[[j]]$IC$IC, compact[[j]]$IC$IC, tolerance = 1e-12)
    expect_equal(full[[j]]$IC$msr, compact[[j]]$IC$msr, tolerance = 1e-12)
  }

  panel <- data.frame(y, x, i, t)
  tied <- pagfl(y ~ x - 1, panel, index = c("i", "t"), lambda = c(0.2, 0.2),
                max_iter = 20, verbose = FALSE, parallel = FALSE)
  expect_equal(unname(tied$IC$lambda_grid[, "IC"])[1],
               unname(tied$IC$lambda_grid[, "IC"])[2])
  expect_identical(which(rownames(tied$IC$lambda_grid) == "*"), 1L)

  # An exactly zero response gives -Inf log-IC at every lambda. The first
  # input-order minimum must still be materialized in compact mode.
  panel$y <- 0
  for (parallel in c(FALSE, TRUE)) {
    zero <- fuse_time(y ~ x - 1, panel, index = c("i", "t"),
                      lambda = c(0, 0.1, 0.1), d = 2, M = 1,
                      max_iter = 20, verbose = FALSE, parallel = parallel)
    expect_true(all(is.infinite(zero$IC$lambda_grid[, "IC"]) &
                    zero$IC$lambda_grid[, "IC"] < 0))
    expect_identical(which(rownames(zero$IC$lambda_grid) == "*"), 1L)
    expect_true(all(is.finite(zero$fitted)))
    expect_identical(zero$residuals, rep(0, nrow(panel)))
  }

  # The same exactly zero ADMM residual in pagfl, including the verbose progress bar.
  zero_static <- pagfl(y ~ x - 1, panel, index = c("i", "t"), lambda = 0.1,
                       max_iter = 20, verbose = TRUE, parallel = FALSE)
  expect_identical(zero_static$residuals, rep(0, nrow(panel)))
})

test_that("N=12 inner pair work agrees on one and two lambdas", {
  i <- rep(1:12, each = 20)
  t <- rep(1:20, 12)
  x <- sin(t / 3) + i * cos(t / 4) / 20
  y <- x * ifelse(i <= 6, 1, -0.7) + i / 5 + cos(t / 2) / 10
  panel <- data.frame(y, x, i, t)
  for (lambda in list(0.4, c(0.4, 1))) {
    fit <- function(parallel) fuse_time(
      y ~ x - 1, panel, index = c("i", "t"), lambda = lambda,
      d = 2, M = 1, max_iter = 20, verbose = FALSE, parallel = parallel
    )
    serial <- fit(FALSE)
    parallel <- fit(TRUE)
    expect_identical(serial$groups, parallel$groups)
    expect_identical(serial$convergence, parallel$convergence)
    expect_equal(serial$coefficients, parallel$coefficients, tolerance = 1e-12)
    expect_equal(serial$IC, parallel$IC, tolerance = 1e-12)
    expect_equal(serial$fitted, parallel$fitted, tolerance = 1e-12)
    expect_equal(serial$residuals, parallel$residuals, tolerance = 1e-12)
  }
})
