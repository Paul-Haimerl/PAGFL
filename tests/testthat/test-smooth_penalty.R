# Tests for the O'Sullivan smoothness penalty in grouped_tv_plm() and fuse_time()

# Test-local O'Sullivan builder parameterized by domain [a, b], used to verify
# the scale law relative to the production builder on [0, 1]
osull_domain <- function(d, M, a, b) {
  J <- M + d + 1
  breaks <- seq(a, b, length.out = M + 2)
  knots_full <- c(rep(a, d + 1), breaks[-c(1, M + 2)], rep(b, d + 1))
  gl <- PAGFL:::gauss_legendre(d - 1)
  Omega <- matrix(0, J, J)
  for (l in seq_len(M + 1)) {
    h <- (breaks[l + 1] - breaks[l]) / 2
    x <- breaks[l] + h * (gl$nodes + 1)
    B_pp <- splines::splineDesign(knots = knots_full, x = x, ord = d + 1, derivs = rep(2L, length(x)))
    Omega <- Omega + h * crossprod(sqrt(gl$weights) * B_pp)
  }
  (Omega + t(Omega)) / 2
}

# Brute-force reference for Omega via midpoint-rule integration on a fine grid
osull_brute <- function(d, M, ng = 2e5) {
  breaks <- seq(0, 1, length.out = M + 2)
  knots_full <- c(rep(0, d + 1), breaks[-c(1, M + 2)], rep(1, d + 1))
  xs <- (seq_len(ng) - 0.5) / ng
  B_pp <- splines::splineDesign(knots = knots_full, x = xs, ord = d + 1, derivs = rep(2L, ng))
  crossprod(B_pp) / ng
}

test_that("bspline_system on 1..T equals splineDesign on the mapped [0,1] grid", {
  configs <- list(c(2, 1, 10), c(3, 1, 20), c(3, 3, 50), c(4, 2, 30), c(2, 4, 15), c(3, 2, 100))
  for (cfg in configs) {
    d <- cfg[1]
    M <- cfg[2]
    n_periods <- cfg[3]
    B_cpp <- PAGFL:::bspline_system(1:n_periods, d, seq(1, n_periods, length.out = M + 2), TRUE)
    knots_full <- c(rep(0, d + 1), seq(0, 1, length.out = M + 2)[-c(1, M + 2)], rep(1, d + 1))
    v <- (0:(n_periods - 1)) / (n_periods - 1)
    B_r <- splines::splineDesign(knots = knots_full, x = v, ord = d + 1)
    expect_lt(max(abs(B_cpp - B_r)), 1e-12)
  }
})

test_that("gauss_legendre nodes, weights, and polynomial exactness", {
  gl_1 <- PAGFL:::gauss_legendre(1)
  expect_equal(gl_1$nodes, 0)
  expect_equal(gl_1$weights, 2)
  gl_2 <- PAGFL:::gauss_legendre(2)
  expect_equal(gl_2$nodes, c(-1, 1) / sqrt(3))
  expect_equal(gl_2$weights, c(1, 1))
  gl_3 <- PAGFL:::gauss_legendre(3)
  expect_equal(gl_3$nodes, c(-sqrt(3 / 5), 0, sqrt(3 / 5)))
  expect_equal(gl_3$weights, c(5, 8, 5) / 9)
  # n-point Gauss-Legendre integrates polynomials up to degree 2n - 1 exactly
  for (n in 1:4) {
    gl <- PAGFL:::gauss_legendre(n)
    for (k in 0:(2 * n - 1)) {
      exact <- ifelse(k %% 2 == 0, 2 / (k + 1), 0)
      expect_equal(sum(gl$weights * gl$nodes^k), exact, tolerance = 1e-12)
    }
  }
})

test_that("osullivan_penalty: symmetry, PSD, rank J - 2, and null space", {
  for (d in 2:4) {
    for (M in c(1, 3, 5)) {
      Omega <- PAGFL:::osullivan_penalty(d = d, M = M)
      J <- M + d + 1
      breaks <- seq(0, 1, length.out = M + 2)
      knots_full <- c(rep(0, d + 1), breaks[-c(1, M + 2)], rep(1, d + 1))
      expect_identical(Omega, t(Omega))
      ev <- eigen(Omega, symmetric = TRUE, only.values = TRUE)$values
      expect_gt(min(ev), -1e-12 * max(ev))
      # Rank J - 2: the null space is spanned by all linear functions
      expect_equal(sum(ev > 1e-10 * max(ev)), J - 2)
      # Constant functions have zero curvature
      expect_lt(max(abs(Omega %*% rep(1, J))), 1e-10 * max(abs(Omega)))
      # Spline coefficients equal to the Greville abscissae reproduce a linear function
      greville <- vapply(seq_len(J), function(j) mean(knots_full[(j + 1):(j + d)]), numeric(1))
      expect_lt(max(abs(Omega %*% (2 + 3 * greville))), 1e-10 * max(abs(Omega)))
    }
  }
})

test_that("osullivan_penalty agrees with brute-force integration", {
  for (d in 2:4) {
    for (M in c(1, 3)) {
      Omega <- PAGFL:::osullivan_penalty(d = d, M = M)
      Omega_ref <- osull_brute(d = d, M = M)
      tol <- ifelse(d == 2, 5e-5, 1e-8)
      expect_lt(max(abs(Omega - Omega_ref)) / max(abs(Omega)), tol)
    }
  }
})

test_that("Omega on [0,1] equals (T-1)^3 times the raw-index construction", {
  d <- 3
  M <- 4
  n_periods <- 150
  Omega_01 <- PAGFL:::osullivan_penalty(d = d, M = M)
  Omega_raw <- osull_domain(d = d, M = M, a = 1, b = n_periods)
  expect_lt(max(abs(Omega_01 - (n_periods - 1)^3 * Omega_raw)) / max(abs(Omega_01)), 1e-10)
})

test_that("assemble_penalty_mat: block layout and zero block for constant coefficients", {
  d <- 3
  M <- 2
  p <- 2
  p_const <- 2
  lambda <- 0.7
  Omega <- PAGFL:::osullivan_penalty(d = d, M = M)
  J <- ncol(Omega)
  P <- PAGFL:::assemble_penalty_mat(Omega = Omega, lambda_smooth = lambda, p = p, p_const = p_const)
  p_star <- J * p + p_const
  expect_equal(dim(P), c(p_star, p_star))
  # Time-varying block is exactly lambda * I_p (x) Omega
  expect_identical(P[seq_len(J * p), seq_len(J * p)], lambda * kronecker(diag(p), Omega))
  # Constant-coefficient rows and columns are exactly zero
  const_idx <- (J * p + 1):p_star
  expect_identical(P[const_idx, ], matrix(0, p_const, p_star))
  expect_identical(P[, const_idx], matrix(0, p_star, p_const))
})

test_that("assemble_penalty_mat: regressor weights scale their own block", {
  Omega <- PAGFL:::osullivan_penalty(d = 3, M = 2)
  J <- ncol(Omega)
  lambda <- 0.7
  w <- c(3, 0.2)
  P <- PAGFL:::assemble_penalty_mat(Omega = Omega, lambda_smooth = lambda, p = 2, p_const = 1, weights = w)
  expect_equal(dim(P), c(2 * J + 1, 2 * J + 1))
  expect_identical(P[1:J, 1:J], lambda * (w[1] * Omega))
  expect_identical(P[J + 1:J, J + 1:J], lambda * (w[2] * Omega))
  expect_identical(P[1:J, J + 1:J], matrix(0, J, J))
  expect_identical(P[2 * J + 1, ], numeric(2 * J + 1))
  # One regressor: the weight must not be read as a dimension by diag()
  P_1 <- PAGFL:::assemble_penalty_mat(Omega = Omega, lambda_smooth = lambda, p = 1, p_const = 0, weights = 5)
  expect_identical(P_1, lambda * (5 * Omega))
  # No time-varying regressor
  P_0 <- PAGFL:::assemble_penalty_mat(Omega = Omega, lambda_smooth = lambda, p = 0, p_const = 2, weights = numeric(0))
  expect_identical(P_0, matrix(0, 2, 2))
})

test_that("lambda_smooth = 0 is identical to the default estimator", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim_2.rds"))
  X <- sim$X
  colnames(X) <- "a"
  data <- as.data.frame(cbind(y = c(sim$y), X))
  estim_default <- grouped_tv_plm(y ~ 1 + a, data = data, groups = sim$groups, n_periods = 100)
  estim_zero <- grouped_tv_plm(y ~ 1 + a, data = data, groups = sim$groups, n_periods = 100, lambda_smooth = 0)
  expect_identical(estim_default$coefficients, estim_zero$coefficients)
  expect_identical(estim_default$residuals, estim_zero$residuals)
  expect_identical(estim_default$IC, estim_zero$IC)
  expect_null(estim_zero$edf)
  # Without smoothing, `scale_smooth` has nothing to weight
  estim_scaled <- grouped_tv_plm(y ~ 1 + a, data = data, groups = sim$groups, n_periods = 100, lambda_smooth = 0, scale_smooth = TRUE)
  expect_identical(estim_default$coefficients, estim_scaled$coefficients)
  expect_identical(estim_default$residuals, estim_scaled$residuals)
  expect_identical(estim_default$IC, estim_scaled$IC)
})

test_that("penalized estimator matches an independent R implementation", {
  skip_on_cran()
  set.seed(42)
  N <- 6
  n_periods <- 30
  p <- 2
  d <- 3
  M <- 3
  J <- M + d + 1
  lambda <- 2.5
  groups_0 <- rep(1:2, each = 3)
  v_grid <- (0:(n_periods - 1)) / (n_periods - 1)
  alpha_fun <- list(
    function(v, k) ifelse(k == 1, sin(2 * pi * v), 1 - v),
    function(v, k) ifelse(k == 1, v^2, cos(pi * v))
  )
  X <- matrix(stats::rnorm(N * n_periods * p), N * n_periods, p)
  colnames(X) <- c("a", "b")
  i_index <- rep(1:N, each = n_periods)
  fe <- rep(stats::rnorm(N), each = n_periods)
  y <- fe + stats::rnorm(N * n_periods, sd = 0.5)
  for (j in 1:p) {
    y <- y + X[, j] * alpha_fun[[j]](rep(v_grid, N), groups_0[i_index])
  }
  data <- data.frame(y = y, X)

  estim <- grouped_tv_plm(y ~ a + b - 1,
    data = data, groups = groups_0, n_periods = n_periods,
    d = d, M = M, lambda_smooth = lambda
  )

  # Independent computation: basis on [0,1], Z = kron(x_it, b(v_t)), within-demeaning,
  # penalized normal equations per group solved by plain solve() (no intercept, so
  # the penalized Gram matrix is nonsingular)
  knots_full <- c(rep(0, d + 1), seq(0, 1, length.out = M + 2)[-c(1, M + 2)], rep(1, d + 1))
  B <- splines::splineDesign(knots = knots_full, x = v_grid, ord = d + 1)
  Z <- t(vapply(
    seq_len(N * n_periods),
    function(r) kronecker(X[r, ], B[(r - 1) %% n_periods + 1, ]),
    numeric(p * J)
  ))
  Z_tilde <- apply(Z, 2, function(col) col - stats::ave(col, i_index))
  y_tilde <- y - stats::ave(y, i_index)
  lambda_P <- lambda * kronecker(diag(p), PAGFL:::osullivan_penalty(d = d, M = M))
  for (k in 1:2) {
    rows_k <- i_index %in% which(groups_0 == k)
    G_k <- crossprod(Z_tilde[rows_k, ])
    xi_k <- solve(G_k + lambda_P, crossprod(Z_tilde[rows_k, ], y_tilde[rows_k]))
    alpha_ref <- B %*% matrix(xi_k, nrow = J, ncol = p)
    expect_equal(unname(estim$coefficients$tv[, , k]), unname(alpha_ref), tolerance = 1e-8)
    edf_ref <- sum(diag(solve(G_k + lambda_P, G_k)))
    expect_equal(unname(estim$edf[k]), edf_ref, tolerance = 1e-8)
  }
})

test_that("penalized estimator with const_coef matches an independent R implementation", {
  skip_on_cran()
  set.seed(43)
  N <- 6
  n_periods <- 30
  d <- 3
  M <- 2
  J <- M + d + 1
  lambda <- 1.3
  groups_0 <- rep(1:2, each = 3)
  v_grid <- (0:(n_periods - 1)) / (n_periods - 1)
  X <- matrix(stats::rnorm(N * n_periods * 2), N * n_periods, 2)
  colnames(X) <- c("a", "c")
  i_index <- rep(1:N, each = n_periods)
  y <- X[, 1] * sin(2 * pi * rep(v_grid, N)) + X[, 2] * 0.5 + stats::rnorm(N * n_periods, sd = 0.5)
  data <- data.frame(y = y, X)

  estim <- grouped_tv_plm(y ~ a + c - 1,
    data = data, groups = groups_0, n_periods = n_periods,
    d = d, M = M, lambda_smooth = lambda, const_coef = "c"
  )

  knots_full <- c(rep(0, d + 1), seq(0, 1, length.out = M + 2)[-c(1, M + 2)], rep(1, d + 1))
  B <- splines::splineDesign(knots = knots_full, x = v_grid, ord = d + 1)
  Z <- t(vapply(
    seq_len(N * n_periods),
    function(r) c(X[r, 1] * B[(r - 1) %% n_periods + 1, ], X[r, 2]),
    numeric(J + 1)
  ))
  Z_tilde <- apply(Z, 2, function(col) col - stats::ave(col, i_index))
  y_tilde <- y - stats::ave(y, i_index)
  lambda_P <- PAGFL:::assemble_penalty_mat(
    Omega = PAGFL:::osullivan_penalty(d = d, M = M),
    lambda_smooth = lambda, p = 1, p_const = 1
  )
  for (k in 1:2) {
    rows_k <- i_index %in% which(groups_0 == k)
    G_k <- crossprod(Z_tilde[rows_k, ])
    xi_k <- solve(G_k + lambda_P, crossprod(Z_tilde[rows_k, ], y_tilde[rows_k]))
    alpha_ref <- B %*% xi_k[seq_len(J)]
    expect_equal(unname(estim$coefficients$tv[, , k]), unname(alpha_ref), tolerance = 1e-8, ignore_attr = TRUE)
    expect_equal(unname(estim$coefficients$const[k, ]), unname(xi_k[J + 1]), tolerance = 1e-8)
  }
})

test_that("coefficient functions approach linearity as lambda_smooth grows", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim_2.rds"))
  X <- sim$X
  colnames(X) <- "a"
  data <- as.data.frame(cbind(y = c(sim$y), X))
  estim <- grouped_tv_plm(y ~ 1 + a, data = data, groups = sim$groups, n_periods = 100, lambda_smooth = 1e8)
  sec_diff <- apply(estim$coefficients$tv, c(2, 3), function(a) max(abs(diff(diff(a)))))
  expect_lt(max(sec_diff), 1e-6)
})

test_that("edf: limits and monotonicity", {
  skip_on_cran()
  # No-intercept model: penalized Gram is full rank, so the small-lambda limit is p_star
  set.seed(44)
  N <- 6
  n_periods <- 30
  d <- 3
  M <- 3
  J <- M + d + 1
  groups_0 <- rep(1:2, each = 3)
  X <- matrix(stats::rnorm(N * n_periods * 2), N * n_periods, 2)
  colnames(X) <- c("a", "b")
  y <- X[, 1] + X[, 2] + stats::rnorm(N * n_periods)
  data <- data.frame(y = y, X)
  fit_edf <- function(lambda) {
    grouped_tv_plm(y ~ a + b - 1,
      data = data, groups = groups_0, n_periods = n_periods,
      d = d, M = M, lambda_smooth = lambda
    )$edf
  }
  p_star <- 2 * J
  expect_equal(unname(fit_edf(1e-6)), rep(p_star, 2), tolerance = 1e-3)
  # 2 unpenalized directions (constant + linear) per time-varying coefficient
  expect_equal(unname(fit_edf(1e10)), rep(4, 2), tolerance = 1e-3)
  edf_grid <- vapply(c(1e-2, 1, 1e2, 1e4), function(l) fit_edf(l)[1], numeric(1))
  expect_true(all(diff(edf_grid) < 0))

  # Intercept model: the demeaned partition-of-unity direction is unidentified,
  # reducing the large-lambda limit to 2p + p_const - 1
  sim <- readRDS(test_path("fixtures", "fuse_time_sim_2.rds"))
  X_f <- sim$X
  colnames(X_f) <- "a"
  data_f <- as.data.frame(cbind(y = c(sim$y), X_f))
  estim <- grouped_tv_plm(y ~ 1 + a, data = data_f, groups = sim$groups, n_periods = 100, lambda_smooth = 1e10)
  expect_equal(unname(estim$edf), rep(3, 3), tolerance = 1e-3)
  expect_length(estim$edf, estim$groups$n_groups)
  expect_equal(names(estim$edf), paste("Group", 1:estim$groups$n_groups))
})

test_that("penalized parallel worker path equals the serial path", {
  skip_on_cran()
  # nGroups >= 50 triggers the RcppParallel AlphaWorker
  set.seed(45)
  N <- 50
  n_periods <- 20
  groups_0 <- 1:N
  X <- matrix(stats::rnorm(N * n_periods), N * n_periods, 1)
  colnames(X) <- "a"
  y <- X[, 1] * rep(sin(2 * pi * (0:(n_periods - 1)) / (n_periods - 1)), N) + stats::rnorm(N * n_periods, sd = 0.5)
  data <- data.frame(y = y, X)
  estim_par <- grouped_tv_plm(y ~ a - 1,
    data = data, groups = groups_0, n_periods = n_periods,
    d = 3, M = 2, lambda_smooth = 1, parallel = TRUE
  )
  estim_ser <- grouped_tv_plm(y ~ a - 1,
    data = data, groups = groups_0, n_periods = n_periods,
    d = 3, M = 2, lambda_smooth = 1, parallel = FALSE
  )
  expect_equal(estim_par$coefficients$tv, estim_ser$coefficients$tv)
  expect_equal(estim_par$edf, estim_ser$edf)
})

test_that("penalized estimation of an unbalanced panel", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim.rds"))
  data <- as.data.frame(cbind(y = c(sim$y)))
  data$i <- as.character(rep(1:20, each = 100))
  data$t <- rep(1:100, 20)
  set.seed(1)
  delete_index <- as.logical(rbinom(n = nrow(data), prob = 0.75, size = 1))
  delete_index[2] <- TRUE
  data[!delete_index, "y"] <- NA
  data[data$t %in% c(1, 100), "y"] <- NA
  data[data$t == 2 & data$i != 1, ] <- NA
  expect_no_error({
    estim <- grouped_tv_plm(y ~ 1,
      data = data, groups = sim$groups, index = c("i", "t"),
      verbose = FALSE, lambda_smooth = 0.5
    )
  })
  # Same support trimming and NA masking as the unpenalized estimator
  expect_equal(nrow(estim$coefficients$tv), 98)
  expect_equal(sum(is.na(estim$coefficients$tv[1, , ])), 2)
  masked <- is.na(estim$coefficients$tv)
  expect_true(all(is.finite(estim$coefficients$tv[!masked])))
  expect_true(all(is.finite(estim$edf)))
})

test_that("scale_smooth: the penalised fit does not depend on regressor units", {
  skip_on_cran()
  # Grouped, global and individual time-varying regressors on an unbalanced panel. With
  # `scale_smooth`, rescaled regressors must give the unweighted fit on regressors divided
  # by their RMS over the retained rows
  set.seed(48)
  N <- 8
  n_periods <- 30
  i <- rep(1:N, each = n_periods)
  v <- rep((0:(n_periods - 1)) / (n_periods - 1), N)
  groups_0 <- rep(1:2, each = N / 2)
  data <- data.frame(
    i = i, t = rep(1:n_periods, N), a = stats::rnorm(N * n_periods, mean = 1), c = stats::rnorm(N * n_periods),
    g = stats::rnorm(N * n_periods, mean = 2), r = stats::rnorm(N * n_periods)
  )
  data$y <- rep(stats::rnorm(N), each = n_periods) + data$a * ifelse(groups_0[i] == 1, sin(2 * pi * v), cos(pi * v)) +
    0.5 * data$c + data$g * v^2 + data$r * v * i / N + stats::rnorm(N * n_periods, sd = 0.3)
  data$y[c(3, 50, 77, 151)] <- NA
  fit <- function(df, scale_smooth) {
    grouped_tv_plm(y ~ a + c + g + r - 1,
      data = df, groups = groups_0, index = c("i", "t"), d = 3, M = 2, lambda_smooth = 0.5, scale_smooth = scale_smooth,
      const_coef = "c", global_coef = "g", ind_coef = "r", verbose = FALSE, parallel = FALSE
    )
  }
  tv <- c("a", "g", "r")
  units <- c(a = 100, g = -2, r = 1e-3)
  rms <- sqrt(colMeans(data[!is.na(data$y), tv]^2))
  data_units <- data_std <- data
  data_units[tv] <- Map("*", data[tv], units)
  data_std[tv] <- Map("/", data[tv], rms)

  estim <- fit(data_units, TRUE)
  ref <- fit(data_std, FALSE)
  expect_equal(estim$fitted, ref$fitted, tolerance = 1e-8)
  expect_equal(estim$residuals, ref$residuals, tolerance = 1e-8)
  expect_equal(estim$IC$msr, ref$IC$msr, tolerance = 1e-8)
  expect_equal(estim$edf, ref$edf, tolerance = 1e-8)
  expect_equal(estim$edf_global, ref$edf_global, tolerance = 1e-8)
  expect_equal(estim$edf_ind, ref$edf_ind, tolerance = 1e-8)
  # Coefficients change with the units so that x * beta stays the same
  expect_equal(estim$coefficients$tv * units[["a"]] * rms[["a"]], ref$coefficients$tv, tolerance = 1e-8)
  expect_equal(estim$coefficients$tv_global * units[["g"]] * rms[["g"]], ref$coefficients$tv_global, tolerance = 1e-8)
  expect_equal(estim$coefficients$tv_ind * units[["r"]] * rms[["r"]], ref$coefficients$tv_ind, tolerance = 1e-8)
  expect_equal(estim$coefficients$const, ref$coefficients$const, tolerance = 1e-8)
  # Without the weights, the same change of units alters the fit
  expect_gt(max(abs(fit(data_units, FALSE)$fitted - ref$fitted)), 1e-3)
})

#------------------------------#
# fuse_time                    #
#------------------------------#

test_that("fuse_time: lambda_smooth = 0 is identical to the default estimator", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim_2.rds"))
  X <- sim$X
  colnames(X) <- "a"
  data <- as.data.frame(cbind(y = c(sim$y), X))
  estim_default <- fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, verbose = FALSE, parallel = FALSE)
  estim_zero <- fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = 0, verbose = FALSE, parallel = FALSE)
  expect_identical(estim_default$coefficients, estim_zero$coefficients)
  expect_identical(estim_default$residuals, estim_zero$residuals)
  expect_identical(estim_default$IC, estim_zero$IC)
  expect_identical(estim_default$groups, estim_zero$groups)
  expect_null(estim_zero$edf)
  expect_equal(estim_zero$args$lambda_smooth, 0)
  estim_scaled <- fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = 0, scale_smooth = TRUE, verbose = FALSE, parallel = FALSE)
  expect_identical(estim_default$coefficients, estim_scaled$coefficients)
  expect_identical(estim_default$IC, estim_scaled$IC)
  expect_identical(estim_default$groups, estim_scaled$groups)
  expect_true(estim_scaled$args$scale_smooth)
})

test_that("fuse_time: penalized post-Lasso equals grouped_tv_plm on the estimated groups", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim_2.rds"))
  X <- sim$X
  colnames(X) <- "a"
  data <- as.data.frame(cbind(y = c(sim$y), X))
  lambda_s <- 2
  for (scale_smooth in c(FALSE, TRUE)) {
    estim <- fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 0.5, lambda_smooth = lambda_s, scale_smooth = scale_smooth, verbose = FALSE, parallel = FALSE)
    oracle <- grouped_tv_plm(y ~ 1 + a,
      data = data, groups = estim$groups$groups, n_periods = 100,
      lambda_smooth = lambda_s, scale_smooth = scale_smooth, verbose = FALSE
    )
    expect_equal(estim$coefficients$tv, oracle$coefficients$tv, tolerance = 1e-12)
    expect_equal(estim$residuals, oracle$residuals, tolerance = 1e-12)
    expect_equal(estim$IC$msr, oracle$IC$msr, tolerance = 1e-12)
    expect_equal(estim$edf, oracle$edf, tolerance = 1e-12)
    expect_length(estim$edf, estim$groups$n_groups)
    expect_equal(names(estim$edf), paste("Group", 1:estim$groups$n_groups))
  }
})

test_that("fuse_time: scale_smooth equals the unweighted fit at lambda_smooth * mean(a^2)", {
  skip_on_cran()
  # With a single regressor, the weighted penalty is lambda_smooth * mean(a^2) * Omega
  sim <- readRDS(test_path("fixtures", "fuse_time_sim_2.rds"))
  data <- data.frame(y = c(sim$y), a = 3 * c(sim$X))
  lambda_s <- 2
  estim <- fuse_time(y ~ a - 1, data = data, n_periods = 100, lambda = 0.5, lambda_smooth = lambda_s, scale_smooth = TRUE, verbose = FALSE, parallel = FALSE)
  ref <- fuse_time(y ~ a - 1, data = data, n_periods = 100, lambda = 0.5, lambda_smooth = lambda_s * mean(data$a^2), verbose = FALSE, parallel = FALSE)
  expect_identical(estim$groups, ref$groups)
  expect_equal(estim$coefficients, ref$coefficients, tolerance = 1e-8)
  expect_equal(estim$edf, ref$edf, tolerance = 1e-8)
  expect_equal(estim$IC$msr, ref$IC$msr, tolerance = 1e-8)
})

test_that("fuse_time: penalized ADMM matches an independent R implementation", {
  skip_on_cran()
  # Self-contained reference implementation of the penalized FUSE-TIME pipeline
  # (Haimerl et al. 2026, Supplement S3, augmented with the O'Sullivan penalty):
  # penalized preliminary estimates -> adaptive weights -> ADMM with the penalty
  # in the first primal update -> grouping -> penalized post-Lasso
  set.seed(46)
  N <- 5
  n_periods <- 30
  d <- 3
  M <- 2
  J <- M + d + 1
  lambda <- 4
  lambda_s <- 1.5
  kappa <- 2
  varrho <- 1
  groups_0 <- c(1, 1, 1, 2, 2)
  v_grid <- (0:(n_periods - 1)) / (n_periods - 1)
  X <- matrix(stats::rnorm(N * n_periods), N * n_periods, 1)
  colnames(X) <- "a"
  i_index <- rep(1:N, each = n_periods)
  alpha_0 <- cbind(sin(2 * pi * v_grid), 1 - 2 * v_grid)
  y <- X[, 1] * alpha_0[cbind(rep(1:n_periods, N), groups_0[i_index])] + stats::rnorm(N * n_periods, sd = 0.25)
  data <- data.frame(y = y, X)

  estim <- fuse_time(y ~ a - 1,
    data = data, n_periods = n_periods, lambda = lambda, d = d, M = M,
    lambda_smooth = lambda_s, min_group_frac = 0, verbose = FALSE, parallel = FALSE
  )

  # --- Reference computation ---
  B <- PAGFL:::bspline_system(1:n_periods, d, seq(1, n_periods, length.out = M + 2), TRUE)
  Z <- X[, 1] * B[rep(1:n_periods, N), ]
  Z_tilde <- apply(Z, 2, function(col) col - stats::ave(col, i_index))
  y_tilde <- y - stats::ave(y, i_index)
  P_mat <- lambda_s * PAGFL:::osullivan_penalty(d = d, M = M)
  # Penalized preliminary per-unit estimates and adaptive weights
  pi_mat <- vapply(1:N, function(i) {
    rows <- i_index == i
    c(solve(crossprod(Z_tilde[rows, ]) + P_mat, crossprod(Z_tilde[rows, ], y_tilde[rows])))
  }, numeric(J))
  pairs <- t(utils::combn(N, 2))
  omega <- (sqrt(colSums((pi_mat[, pairs[, 1]] - pi_mat[, pairs[, 2]])^2)))^(-kappa)
  # Pairwise differencing operator Delta (kron with I_J)
  D <- matrix(0, nrow(pairs), N)
  D[cbind(seq_len(nrow(pairs)), pairs[, 1])] <- 1
  D[cbind(seq_len(nrow(pairs)), pairs[, 2])] <- -1
  Delta <- kronecker(D, diag(J))
  # ADMM: primal step 1 system matrix Z'Z + I_N (x) P + varrho * Delta'Delta
  ZtZ <- matrix(0, N * J, N * J)
  Zty <- numeric(N * J)
  for (i in 1:N) {
    rows <- i_index == i
    idx <- (i - 1) * J + 1:J
    ZtZ[idx, idx] <- crossprod(Z_tilde[rows, ])
    Zty[idx] <- crossprod(Z_tilde[rows, ], y_tilde[rows])
  }
  A_inv <- solve(ZtZ + kronecker(diag(N), P_mat) + varrho * crossprod(Delta))
  lambda_star <- n_periods * lambda / (2 * N)
  pi_vec <- c(pi_mat)
  delta <- Delta %*% pi_vec
  v <- numeric(length(delta))
  for (iter in 1:50000) {
    pi_vec <- A_inv %*% (Zty + varrho * crossprod(Delta, delta - v / varrho))
    xi <- Delta %*% pi_vec + v / varrho
    for (m in seq_len(nrow(pairs))) {
      idx <- (m - 1) * J + 1:J
      thr <- omega[m] * lambda_star / (varrho * sqrt(sum(xi[idx]^2)))
      delta[idx] <- max(1 - thr, 0) * xi[idx]
    }
    resid <- Delta %*% pi_vec - delta
    v <- v + varrho * resid
    if (sqrt(sum(resid^2)) < 1e-10) break
  }
  # Grouping (union over pairs with fused differences) and penalized post-Lasso
  groups_R <- seq_len(N)
  for (m in seq_len(nrow(pairs))) {
    idx <- (m - 1) * J + 1:J
    pi_i <- pi_vec[(pairs[m, 1] - 1) * J + 1:J]
    pi_j <- pi_vec[(pairs[m, 2] - 1) * J + 1:J]
    if (sqrt(sum((pi_i - pi_j)^2)) < 1e-3) {
      groups_R[groups_R == groups_R[pairs[m, 2]]] <- groups_R[pairs[m, 1]]
    }
  }
  groups_R <- as.integer(factor(groups_R, levels = unique(groups_R)))
  alpha_ref <- array(NA_real_, dim = c(n_periods, 1, max(groups_R)))
  for (k in seq_len(max(groups_R))) {
    rows <- i_index %in% which(groups_R == k)
    xi_k <- solve(crossprod(Z_tilde[rows, ]) + P_mat, crossprod(Z_tilde[rows, ], y_tilde[rows]))
    alpha_ref[, , k] <- B %*% xi_k
  }

  expect_equal(c(estim$groups$groups), groups_R, ignore_attr = TRUE)
  expect_equal(unname(estim$coefficients$tv), unname(alpha_ref), tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("fuse_time: coefficient functions approach linearity as lambda_smooth grows", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim_2.rds"))
  X <- sim$X
  colnames(X) <- "a"
  data <- as.data.frame(cbind(y = c(sim$y), X))
  estim <- fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = 1e8, verbose = FALSE, parallel = FALSE)
  sec_diff <- apply(estim$coefficients$tv, c(2, 3), function(a) max(abs(diff(diff(a)))))
  expect_lt(max(sec_diff), 1e-6)
})

test_that("fuse_time: penalized outer-parallel lambda grid equals the serial path", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim_2.rds"))
  X <- sim$X
  colnames(X) <- "a"
  data <- as.data.frame(cbind(y = c(sim$y), X))
  lambda_grid <- c(0.1, 1, 10)
  estim_par <- fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = lambda_grid, lambda_smooth = 2, verbose = FALSE, parallel = TRUE)
  estim_ser <- fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = lambda_grid, lambda_smooth = 2, verbose = FALSE, parallel = FALSE)
  expect_equal(estim_par$coefficients, estim_ser$coefficients)
  expect_equal(estim_par$IC, estim_ser$IC)
  expect_equal(estim_par$edf, estim_ser$edf)
})

test_that("fuse_time: penalized estimation with const_coef and an unbalanced panel", {
  skip_on_cran()
  # const_coef
  sim <- readRDS(test_path("fixtures", "fuse_time_sim_2.rds"))
  X <- sim$X
  colnames(X) <- "a"
  data <- as.data.frame(cbind(y = c(sim$y), X))
  set.seed(2)
  data$c <- stats::rnorm(nrow(data))
  expect_no_error({
    estim_c <- fuse_time(y ~ 1 + a + c,
      data = data, n_periods = 100, lambda = 1, lambda_smooth = 2,
      const_coef = "c", verbose = FALSE, parallel = FALSE
    )
  })
  expect_true(all(is.finite(estim_c$coefficients$const)))
  expect_true(all(is.finite(estim_c$edf)))
  # Unbalanced panel
  sim_u <- readRDS(test_path("fixtures", "fuse_time_sim.rds"))
  data_u <- as.data.frame(cbind(y = c(sim_u$y)))
  data_u$i <- as.character(rep(1:20, each = 100))
  data_u$t <- rep(1:100, 20)
  set.seed(1)
  delete_index <- as.logical(rbinom(n = nrow(data_u), prob = 0.75, size = 1))
  data_u[!delete_index, "y"] <- NA
  expect_no_error({
    estim_u <- fuse_time(y ~ 1,
      data = data_u, index = c("i", "t"), lambda = 1, lambda_smooth = 0.5,
      verbose = FALSE, parallel = FALSE
    )
  })
  masked <- is.na(estim_u$coefficients$tv)
  expect_true(all(is.finite(estim_u$coefficients$tv[!masked])))
  expect_true(all(is.finite(estim_u$edf)))
})

test_that("adaptive weights guard: duplicated units with identical preliminary estimates", {
  skip_on_cran()
  # Two bit-identical units make the preliminary estimate difference exactly zero;
  # without the epsilon floor in getOmega, the adaptive weight becomes Inf
  # (and NaN once multiplied by lambda = 0)
  set.seed(47)
  N <- 6
  n_periods <- 20
  X <- matrix(stats::rnorm(N * n_periods), N * n_periods, 1)
  colnames(X) <- "a"
  y <- X[, 1] + stats::rnorm(N * n_periods, sd = 0.5)
  # Unit 2 duplicates unit 1 exactly
  X[n_periods + 1:n_periods, ] <- X[1:n_periods, ]
  y[n_periods + 1:n_periods] <- y[1:n_periods]
  data <- data.frame(y = y, X)
  for (lambda_s in c(0, 1)) {
    expect_no_error({
      estim <- fuse_time(y ~ a - 1,
        data = data, n_periods = n_periods, lambda = c(0, 0.5), lambda_smooth = lambda_s,
        min_group_frac = 0, verbose = FALSE, parallel = FALSE
      )
    })
    expect_true(all(is.finite(estim$coefficients$tv)))
  }
})
