# Independent references use one constrained joint system, never the native Schur solve.
gauge_basis <- function(T, d, M) {
  knots <- c(rep(0, d + 1), seq(0, 1, length.out = M + 2)[-c(1, M + 2)], rep(1, d + 1))
  splines::splineDesign(knots, (seq_len(T) - 1) / (T - 1), ord = d + 1)
}

gauge_omega <- function(d, M) {
  boundaries <- seq(0, 1, length.out = M + 2)
  knots <- c(rep(0, d + 1), boundaries[-c(1, M + 2)], rep(1, d + 1))
  nodes <- c(-0.906179845938664, -0.538469310105683, 0, 0.538469310105683, 0.906179845938664)
  weights <- c(0.236926885056189, 0.478628670499366, 0.568888888888889,
               0.478628670499366, 0.236926885056189)
  answer <- matrix(0, M + d + 1, M + d + 1)
  for (j in seq_len(length(boundaries) - 1)) {
    half <- diff(boundaries[c(j, j + 1)]) / 2
    at <- mean(boundaries[c(j, j + 1)]) + half * nodes
    second <- splines::splineDesign(knots, at, ord = d + 1, derivs = rep(2L, length(at)))
    answer <- answer + crossprod(second, second * (half * weights))
  }
  answer
}

gauge_diag <- function(blocks) {
  n <- sum(vapply(blocks, nrow, integer(1)))
  answer <- matrix(0, n, n)
  cursor <- 0L
  for (block in blocks) {
    at <- cursor + seq_len(nrow(block))
    answer[at, at] <- block
    cursor <- cursor + nrow(block)
  }
  answer
}

gauge_roles <- function(gtv = "x", gc = character(), qtv = character(), qc = character(),
                        wtv = character(), wc = character()) {
  list(gtv = gtv, gc = gc, qtv = qtv, qc = qc, wtv = wtv, wc = wc)
}

gauge_within <- function(A, i) {
  answer <- A
  if (!ncol(A)) return(answer)
  for (unit in unique(i)) {
    at <- which(i == unit)
    answer[at, ] <- sweep(A[at, , drop = FALSE], 2, colMeans(A[at, , drop = FALSE]))
  }
  answer
}

gauge_design <- function(df, B, at, tv, constant) {
  column <- function(name) if (name == "(Intercept)") rep(1, nrow(df)) else df[[name]]
  answer <- matrix(0, nrow(df), 0)
  for (name in tv) answer <- cbind(answer, B[at, , drop = FALSE] * column(name))
  for (name in constant) answer <- cbind(answer, column(name))
  answer
}

gauge_penalty <- function(omega, ls, tv, constant) {
  gauge_diag(c(rep(list(ls * omega), length(tv)), list(matrix(0, length(constant), length(constant)))))
}

gauge_reference <- function(df, groups, roles, ls, d = 2L, M = 1L,
                            global_drop = NULL, ind_drop = NULL, hats = FALSE,
                            time_grid = sort(unique(df$t)), omega = NULL) {
  df <- df[order(df$i, df$t), ]
  units <- sort(unique(df$i))
  i <- match(df$i, units)
  g <- as.integer(factor(groups))
  K <- max(g)
  B <- gauge_basis(length(time_grid), d, M)
  at <- match(df$t, time_grid)
  if (is.null(omega)) omega <- gauge_omega(d, M)
  Z <- gauge_within(gauge_design(df, B, at, roles$gtv, roles$gc), i)
  Q <- gauge_within(gauge_design(df, B, at, roles$qtv, roles$qc), i)
  W <- gauge_within(gauge_design(df, B, at, roles$wtv, roles$wc), i)
  pz <- ncol(Z); pq <- ncol(Q); pw <- ncol(W)
  Pz <- gauge_penalty(omega, ls, roles$gtv, roles$gc)
  Pq <- gauge_penalty(omega, ls, roles$qtv, roles$qc)
  Pw <- gauge_penalty(omega, ls, roles$wtv, roles$wc)
  Zgroup <- do.call(cbind, lapply(seq_len(K), function(k) Z * (g[i] == k)))
  U <- do.call(cbind, lapply(seq_along(units), function(unit) W * (i == unit)))
  if (is.null(global_drop) && "(Intercept)" %in% roles$qtv)
    global_drop <- (match("(Intercept)", roles$qtv) - 1L) * ncol(B) + 1L
  if (is.null(ind_drop) && "(Intercept)" %in% roles$wtv)
    ind_drop <- (match("(Intercept)", roles$wtv) - 1L) * ncol(B) + 1L
  udrop <- unlist(lapply(seq_along(units), function(unit) (unit - 1L) * pw + ind_drop))
  qkeep <- setdiff(seq_len(pq), global_drop)
  ukeep <- setdiff(seq_len(ncol(U)), udrop)
  Dfull <- cbind(Zgroup, Q, U)
  Pfull <- gauge_diag(c(rep(list(Pz), K), list(Pq), rep(list(Pw), length(units))))
  keep <- c(seq_len(ncol(Zgroup)), ncol(Zgroup) + qkeep,
            ncol(Zgroup) + pq + ukeep)
  D <- Dfull[, keep, drop = FALSE]
  P <- Pfull[keep, keep, drop = FALSE]
  yw <- df$y - stats::ave(df$y, i)
  gram <- crossprod(D)
  inverse <- solve(gram + P)
  beta <- numeric(ncol(Dfull))
  beta[keep] <- inverse %*% crossprod(D, yw)
  fitted <- c(Dfull %*% beta) + stats::ave(df$y, i)
  result <- list(
    fitted = fitted, residuals = df$y - fitted, msr = mean((df$y - fitted)^2),
    edf_total = sum(diag(inverse %*% gram)), B = B,
    theta = beta[ncol(Zgroup) + seq_len(pq)],
    alpha = matrix(beta[seq_len(ncol(Zgroup))], nrow = pz),
    psi = matrix(beta[ncol(Zgroup) + pq + seq_len(ncol(U))], nrow = pw),
    nominal = K * pz + pq + length(units) * pw, df = df
  )
  if (hats) {
    Ur <- U[, ukeep, drop = FALSE]
    Pur <- gauge_diag(rep(list(Pw), length(units)))[ukeep, ukeep, drop = FALSE]
    HW <- if (ncol(Ur)) Ur %*% solve(crossprod(Ur) + Pur, t(Ur)) else matrix(0, nrow(df), nrow(df))
    MW <- diag(nrow(df)) - HW
    HG <- MW %*% Zgroup %*% solve(crossprod(Zgroup, MW %*% Zgroup) +
                                  gauge_diag(rep(list(Pz), K)), t(Zgroup) %*% MW)
    L <- MW - HG
    Qr <- Q[, qkeep, drop = FALSE]
    HQ <- if (ncol(Qr)) L %*% Qr %*% solve(crossprod(Qr, L %*% Qr) +
                                           Pq[qkeep, qkeep, drop = FALSE], t(Qr) %*% L) else 0 * HW
    H <- D %*% inverse %*% t(D)
    result$hat_error <- max(abs(H - HW - HG - HQ))
    result$edf_ind <- setNames(vapply(seq_along(units), function(unit) {
      at <- which(i == unit)
      sum(diag(HW[at, at, drop = FALSE]))
    }, numeric(1)), as.character(units))
    result$edf_group <- vapply(seq_len(K), function(k) {
      at <- which(g[i] == k)
      sum(diag(HG[at, at, drop = FALSE]))
    }, numeric(1))
    result$edf_global <- sum(diag(HQ))
  }
  result
}

gauge_fit <- function(df, groups, roles, ls, d = 2L, M = 1L, rho = .03, ...) {
  names <- unique(c(roles$gtv, roles$gc, roles$qtv, roles$qc, roles$wtv, roles$wc))
  rhs <- setdiff(names, "(Intercept)")
  formula <- stats::reformulate(rhs, response = "y", intercept = "(Intercept)" %in% names)
  grouped_tv_plm(formula, df, groups = groups, index = c("i", "t"), d = d, M = M,
                 lambda_smooth = ls, const_coef = c(roles$gc, roles$qc, roles$wc),
                 global_coef = c(roles$qtv, roles$qc), ind_coef = c(roles$wtv, roles$wc),
                 rho = rho, verbose = FALSE, parallel = FALSE, ...)
}

gauge_native_fit <- function(df, groups, roles, ls, d = 2L, M = 1L, gamma = 0, omega = NULL) {
  df <- df[order(df$i, df$t), ]
  block <- function(names) {
    answer <- matrix(0, nrow(df), 0)
    for (name in names) answer <- cbind(answer, if (name == "(Intercept)") 1 else df[[name]])
    answer
  }
  if (is.null(omega)) omega <- gauge_omega(d, M)
  Pz <- gauge_penalty(omega, ls, roles$gtv, roles$gc)
  Pq <- gauge_penalty(omega, ls, roles$qtv, roles$qc)
  Pw <- gauge_penalty(omega, ls, roles$wtv, roles$wc)
  if (gamma) {
    j <- match("(Intercept)", roles$qtv)
    at <- (j - 1L) * ncol(omega) + seq_len(ncol(omega))
    Pq[at, at] <- Pq[at, at] + gamma / ncol(omega)
  }
  PAGFL:::tv_pagfl_oracle_routine(
    y = matrix(df$y), X = block(roles$gtv), X_const = block(roles$gc),
    X_global = block(roles$qtv), X_global_const = block(roles$qc),
    X_ind = block(roles$wtv), X_ind_const = block(roles$wc),
    groups = as.integer(factor(groups)), d = d, M = M,
    i_index = match(df$i, sort(unique(df$i))), t_index = as.integer(df$t),
    N = length(unique(df$i)), p_const = length(roles$gc),
    p_global = length(roles$qtv), p_global_const = length(roles$qc),
    p_ind = length(roles$wtv), p_ind_const = length(roles$wc),
    ind_names = c(roles$wtv, roles$wc), i_labels = as.character(sort(unique(df$i))),
    rho = .03, parallel = FALSE, verbose = FALSE,
    penalty_mat = Pz, penalty_mat_global = Pq, penalty_mat_ind = Pw
  )
}

gauge_roughness <- function(alpha, theta, psi, roles, d, M) {
  omega <- gauge_omega(d, M)
  Pz <- gauge_penalty(omega, 1, roles$gtv, roles$gc)
  Pq <- gauge_penalty(omega, 1, roles$qtv, roles$qc)
  Pw <- gauge_penalty(omega, 1, roles$wtv, roles$wc)
  answer <- sum((t(alpha) %*% Pz) * t(alpha))
  if (length(theta)) answer <- answer + c(crossprod(theta, Pq %*% theta))
  if (length(psi)) answer <- answer + sum((t(psi) %*% Pw) * t(psi))
  answer
}

gauge_data <- function(seed = 91L, N = 6L, T = 30L) {
  set.seed(seed)
  i <- rep(seq_len(N), each = T); t <- rep(seq_len(T), N)
  v <- (t - 1) / (T - 1)
  x <- stats::rnorm(N * T)
  z <- .7 * x + stats::rnorm(N * T)
  w <- .7 * x + .4 * z + stats::rnorm(N * T)
  c <- stats::rnorm(N * T)
  g <- stats::rnorm(N * T)
  y <- x * (rep(1:2, length.out = N)[i] + v) + z * sin(pi * v) + w * cos(pi * v) +
    c * .3 + g * .2 + rep(stats::rnorm(N), each = T) + stats::rnorm(N * T, sd = .2)
  data.frame(y, x, z, w, c, g, i, t)
}

gauge_expect_fit <- function(fit, ref, tolerance = 1e-8) {
  expect_equal(unname(fit$fitted), ref$fitted, tolerance = tolerance)
  expect_equal(unname(fit$residuals), ref$residuals, tolerance = tolerance)
  expect_equal(fit$IC$msr, ref$msr, tolerance = tolerance)
  expect_equal(fit$IC$IC, log(ref$msr) + fit$args$rho * ref$nominal, tolerance = tolerance)
  if (fit$args$lambda_smooth > 0)
    expect_equal(sum(fit$edf) + sum(fit$edf_global) + sum(fit$edf_ind), ref$edf_total,
                 tolerance = tolerance)
  if (!is.null(ref$hat_error)) {
    expect_lt(ref$hat_error, 1e-9)
    expect_equal(unname(fit$edf), ref$edf_group, tolerance = tolerance)
    if (!is.null(fit$edf_ind)) expect_equal(fit$edf_ind, ref$edf_ind, tolerance = tolerance)
    if (!is.null(fit$edf_global)) expect_equal(fit$edf_global, ref$edf_global, tolerance = tolerance)
  }
}

gauge_expect_reconstruction <- function(fit) {
  df <- fit$model
  coefs <- stats::coef(fit)
  i <- match(as.character(df$i), dimnames(coefs)[[3]])
  t <- match(as.character(df$t), dimnames(coefs)[[1]])
  structural <- numeric(nrow(df))
  for (j in seq_len(dim(coefs)[2])) {
    name <- dimnames(coefs)[[2]][j]
    x <- if (name == "(Intercept)") 1 else df[[name]]
    structural <- structural + x * coefs[cbind(t, j, i)]
  }
  fe <- stats::ave(df$y - structural, df$i)
  expect_equal(structural + fe, unname(fit$fitted), tolerance = 1e-9)
  expect_lt(max(abs(stats::ave(fit$residuals, df$i))), 1e-9)
}

test_that("an unbalanced common-trend fit satisfies identified joint equations", {
  df <- gauge_data(seed = 93L, N = 12L, T = 74L)
  df <- df[!(df$i %% 3 == 0 & df$t < 5), ]
  groups <- rep(1:2, 6)
  roles <- gauge_roles(gc = "c", qtv = "(Intercept)", qc = "g")
  fit <- gauge_fit(df, groups, roles, 20, M = 3L)
  ref <- gauge_reference(df, groups, roles, 20, M = 3L)
  gauge_expect_fit(fit, ref)
  path <- c(ref$B %*% ref$theta[seq_len(ncol(ref$B))])
  expect_equal(unname(fit$coefficients$tv_global[, 1]), path - mean(path), tolerance = 1e-8)
  expect_equal(mean(fit$coefficients$tv_global[, 1]), 0, tolerance = 1e-12)
  gauge_expect_reconstruction(fit)
})

test_that("native nuisance gauges preserve fitted values and scientific EDF", {
  df <- gauge_data(seed = 93L, N = 12L, T = 74L)
  df <- df[!(df$i %% 3 == 0 & df$t < 5), ]
  groups <- rep(1:2, 6)
  roles <- gauge_roles(gc = "c", qtv = "(Intercept)", qc = "g")
  ref <- gauge_reference(df, groups, roles, 20, M = 3L)
  roughness <- gauge_roughness(ref$alpha, ref$theta, ref$psi, roles, 2L, 3L)
  expected_path <- c(ref$B %*% ref$theta[seq_len(ncol(ref$B))])
  for (gamma in c(0, 1, 1000)) {
    native <- gauge_native_fit(df, groups, roles, 20, M = 3L, gamma = gamma)
    expect_equal(c(native$IC$fitted) + stats::ave(df$y, df$i), ref$fitted, tolerance = 1e-8)
    expect_equal(sum(native$edf) + native$edf_global, ref$edf_total, tolerance = 1e-8)
    expect_length(native$theta_hat, 7L)
    theta <- c(native$theta_hat)
    path <- c(ref$B %*% theta[seq_len(ncol(ref$B))])
    expect_equal(path - mean(path), expected_path - mean(expected_path), tolerance = 1e-8)
    expect_equal(gauge_roughness(t(native$estimOutput$alpha_hat), theta,
                                t(native$psi_hat), roles, 2L, 3L), roughness, tolerance = 1e-8)
  }
})

test_that("one and three groups preserve the identified level of global weather curves", {
  df <- gauge_data(seed = 13L)
  df$x <- 68.5 * df$x
  df$w <- 9.5 * df$w
  roles <- gauge_roles(gc = "c", qtv = c("(Intercept)", "w"), qc = "g")
  for (groups in list(rep(1L, 6), rep(1:3, 2))) {
    fit <- gauge_fit(df, groups, roles, 1000)
    ref <- gauge_reference(df, groups, roles, 1000, hats = TRUE)
    gauge_expect_fit(fit, ref)
    J <- ncol(ref$B)
    expect_equal(unname(fit$coefficients$tv_global[, "w"]),
                 c(ref$B %*% ref$theta[J + seq_len(J)]), tolerance = 1e-8)
    gauge_expect_reconstruction(fit)
  }
})

test_that("individual EDF is the full joint smoother contribution", {
  df <- gauge_data()
  groups <- rep(c("first", "second"), 3)
  for (roles in list(gauge_roles(wc = "z"), gauge_roles(wtv = "z"),
                     gauge_roles(gc = "c", qtv = c("(Intercept)", "w"), qc = "g", wtv = "z"))) {
    fit <- gauge_fit(df, groups, roles, 2.5, d = 3L, M = 2L)
    ref <- gauge_reference(df, groups, roles, 2.5, d = 3L, M = 2L, hats = TRUE)
    gauge_expect_fit(fit, ref)
    expect_named(fit$edf_ind, as.character(seq_len(6)))
    expect_true(all(fit$edf_ind >= -1e-9))
    expect_true(all(fit$edf_ind <= 6 + 1e-9))
    if (length(roles$wc)) expect_equal(unname(fit$edf_ind), rep(1, 6), tolerance = 1e-9)
    gauge_expect_reconstruction(fit)
  }
})

test_that("concentrated Gram roundoff does not reject a valid common-trend gauge", {
  # This design rejected the exact intercept gauge after taking sqrt of Gram roundoff.
  set.seed(79203)
  N <- 6L; T <- 42L
  i <- rep(seq_len(N), each = T); t <- rep(seq_len(T), N)
  x <- stats::rnorm(N * T); c <- stats::rnorm(N * T); g <- stats::rnorm(N * T)
  r <- .3 * x + stats::rnorm(N * T)
  w <- .5 * x + stats::rnorm(N * T); z <- stats::rnorm(N * T)
  y <- sin(i) + x * (.4 + .02 * t + .3 * i) + .3 * c + .2 * g +
    sin(t / T * 3) + .2 * r + .07 * w * t + .1 * z + stats::rnorm(N * T, sd = .1)
  df <- data.frame(y, x, c, g, w, z, i, t)
  df <- df[!(i == 1 & t < 5 | i == 4 & t > 37 | t == 19 & i %% 2 == 0), ]
  groups <- seq_len(N)
  roles <- gauge_roles(gc = "c", qtv = "(Intercept)", qc = "g", wtv = "w", wc = "z")
  # Degree-two curvature is constant on each knot interval: midpoint integration is exact.
  knots <- c(rep(0, 3), c(.25, .5, .75), rep(1, 3))
  second <- splines::splineDesign(knots, c(.125, .375, .625, .875), ord = 3L,
                                  derivs = rep(2L, 4))
  omega <- crossprod(second) / 4
  for (raw in c(FALSE, TRUE)) {
    panel <- df
    if (raw) {
      panel$x <- panel$x * 65; panel$c <- panel$c * 120; panel$g <- panel$g * 10
    }
    fit <- gauge_fit(panel, groups, roles, 20, M = 3L)
    ref <- gauge_reference(panel, groups, roles, 20, M = 3L, hats = TRUE)
    gauge_expect_fit(fit, ref)
    gauge_expect_reconstruction(fit)
    native <- gauge_native_fit(panel, groups, roles, 20, M = 3L, omega = omega)
    exact <- gauge_reference(panel, groups, roles, 20, M = 3L, hats = TRUE, omega = omega)
    expect_equal(c(native$IC$fitted) + stats::ave(panel$y, panel$i), exact$fitted, tolerance = 1e-8)
    expect_equal(c(native$edf_ind), unname(exact$edf_ind), tolerance = 1e-8)
    expect_equal(c(native$edf), exact$edf_group, tolerance = 1e-8)
    expect_equal(native$edf_global, exact$edf_global, tolerance = 1e-8)
    expect_equal(sum(native$edf_ind) + sum(native$edf) + native$edf_global,
                 exact$edf_total, tolerance = 1e-8)
    expect_lt(exact$hat_error, 1e-9)
  }
  # A larger rounding allowance must still reject genuine absorption of shapes or constants.
  bad <- df
  bad$a <- bad$i
  absorbed_shape <- gauge_roles(gtv = c("x", "a"), gc = "c", qtv = "(Intercept)",
                                 qc = "g", wtv = "w", wc = "z")
  expect_error(gauge_fit(bad, groups, absorbed_shape, 20, M = 3L), "not identified")
  bad <- df
  bad$g <- bad$c
  expect_error(gauge_fit(bad, groups, roles, 20, M = 3L), "not identified")
})

test_that("individual-intercept EDF excludes the unidentified unit levels", {
  df <- gauge_data(seed = 12L)
  df <- df[!(df$i == 1 & df$t < 5) & !(df$i == 3 & df$t > 26), ]
  groups <- rep(1:2, 3)
  roles <- gauge_roles(wtv = "(Intercept)")
  for (ls in c(.001, 20, 50000)) {
    fit <- gauge_fit(df, groups, roles, ls)
    ref <- gauge_reference(df, groups, roles, ls, hats = TRUE)
    gauge_expect_fit(fit, ref)
    expect_lt(max(fit$edf_ind), ncol(ref$B) - 1 + 1e-9)
    expect_equal(colMeans(fit$coefficients$tv_ind[, 1, ], na.rm = TRUE), rep(0, 6),
                 tolerance = 1e-12, ignore_attr = TRUE)
    gauge_expect_reconstruction(fit)
  }
})

test_that("concentrated and mixed global level gauges retain identified shapes", {
  df <- gauge_data(seed = 92L)
  groups <- rep(1:2, 3)
  df$z <- df$w
  roles <- gauge_roles(qtv = "w", wc = "z")
  fit <- gauge_fit(df, groups, roles, 2.5, d = 3L, M = 2L)
  ref <- gauge_reference(df, groups, roles, 2.5, d = 3L, M = 2L,
                         global_drop = 1L, hats = TRUE)
  gauge_expect_fit(fit, ref)
  expected <- c(ref$B %*% ref$theta)
  actual <- fit$coefficients$tv_global[, 1]
  expect_equal(unname(actual - mean(actual)), expected - mean(expected), tolerance = 1e-8)
  expect_equal(unname(fit$edf_ind), rep(1, 6), tolerance = 1e-9)
  gauge_expect_reconstruction(fit)

  df <- gauge_data(seed = 8L)
  df$w2 <- df$w + rep(seq(-2, 3), each = 30)
  roles <- gauge_roles(qtv = c("w", "w2"))
  fit <- gauge_fit(df, groups, roles, 20)
  ref <- gauge_reference(df, groups, roles, 20, global_drop = 1L, hats = TRUE)
  gauge_expect_fit(fit, ref)
  for (j in 1:2) {
    expected <- c(ref$B %*% ref$theta[(j - 1) * ncol(ref$B) + seq_len(ncol(ref$B))])
    actual <- fit$coefficients$tv_global[, j]
    expect_equal(unname(actual - mean(actual)), expected - mean(expected), tolerance = 1e-8)
  }
  expected_sum <- c(ref$B %*% rowSums(matrix(ref$theta, nrow = ncol(ref$B))))
  expect_equal(unname(rowSums(fit$coefficients$tv_global)), expected_sum, tolerance = 1e-8)
  gauge_expect_reconstruction(fit)
})

test_that("several within-unit-constant global regressors have separate benign levels", {
  df <- gauge_data(seed = 19L)
  df$a <- rep(seq(-2, 3), each = 30)
  groups <- rep(1:2, 3)
  roles <- gauge_roles(qtv = c("(Intercept)", "a"))
  fit <- gauge_fit(df, groups, roles, 20)
  ref <- gauge_reference(df, groups, roles, 20, global_drop = c(1L, 5L), hats = TRUE)
  gauge_expect_fit(fit, ref)
  expect_equal(unname(colMeans(fit$coefficients$tv_global)), c(0, 0), tolerance = 1e-12)
  gauge_expect_reconstruction(fit)
})

test_that("oracle grouped constants work with zero grouped time-varying regressors", {
  df <- gauge_data(seed = 7L)
  groups <- rep(c(10L, 90L), 3)
  roles <- gauge_roles(gtv = character(), gc = c("x", "c"), qtv = "(Intercept)", qc = "g")
  fit <- gauge_fit(df, groups, roles, 20)
  ref <- gauge_reference(df, groups, roles, 20, hats = TRUE)
  gauge_expect_fit(fit, ref)
  expect_equal(dim(fit$coefficients$tv), c(30L, 0L, 2L))
  expect_equal(dim(fit$coefficients$const), c(2L, 2L))
  expect_equal(dim(stats::coef(fit)), c(30L, 4L, 6L))
  expect_equal(stats::df.residual(fit), nrow(df) - 6 - 2 * 2 - 5)
  expect_no_error(summary(fit))
  expect_no_error(capture.output(print(summary(fit))))
  gauge_expect_reconstruction(fit)
  scaled <- df
  scaled$x <- scaled$x / 68.5; scaled$c <- scaled$c / 125.1; scaled$g <- scaled$g / 9.5
  rescaled <- gauge_fit(scaled, groups, roles, 20)
  expect_equal(fit$fitted, rescaled$fitted, tolerance = 1e-9)
  expect_equal(fit$edf, rescaled$edf, tolerance = 1e-9)
  expect_equal(fit$edf_global, rescaled$edf_global, tolerance = 1e-9)
  expect_equal(fit$coefficients$tv_global, rescaled$coefficients$tv_global, tolerance = 1e-9)

  roles <- gauge_roles(gtv = character(), gc = c("x", "c"), wtv = "z")
  individual <- gauge_fit(df, groups, roles, 20)
  individual_ref <- gauge_reference(df, groups, roles, 20, hats = TRUE)
  gauge_expect_fit(individual, individual_ref)
  expect_null(individual$edf_global)
  expect_equal(dim(individual$coefficients$tv), c(30L, 0L, 2L))
  gauge_expect_reconstruction(individual)
  expect_error(gauge_fit(df, groups, gauge_roles(gtv = character(), qtv = "w"), 20))
  expect_error(gauge_fit(df, groups, gauge_roles(gtv = character(), gc = "x"), 20))
})

test_that("EDF fields keep their smoothing gate and support unequal unit windows", {
  df <- gauge_data(seed = 6L)
  df <- df[!(df$i == 1 & df$t < 5) & !(df$i == 4 & df$t > 26) & df$t != 14, ]
  groups <- rep(1:2, 3)
  roles <- gauge_roles(gc = "c", qtv = "(Intercept)", wtv = "z", wc = "g")
  fit <- gauge_fit(df, groups, roles, 2.5)
  ref <- gauge_reference(df, groups, roles, 2.5, hats = TRUE)
  gauge_expect_fit(fit, ref)
  gauge_expect_reconstruction(fit)
  set.seed(3)
  unordered <- gauge_fit(df[sample(nrow(df)), ], groups, roles, 2.5)
  expect_equal(unordered$fitted, fit$fitted, tolerance = 1e-12)
  expect_equal(unordered$edf_ind, fit$edf_ind, tolerance = 1e-12)
  zero <- gauge_fit(df, groups, roles, 0)
  expect_null(zero$edf)
  expect_null(zero$edf_global)
  expect_null(zero$edf_ind)
  no_ind <- gauge_fit(df, groups, gauge_roles(qtv = "(Intercept)"), 2.5)
  expect_null(no_ind$edf_ind)
})

test_that("trimmed group windows and native calendar gaps retain the same joint model", {
  df <- gauge_data(seed = 18L)
  groups <- rep(1:2, 3)
  df <- df[!(groups[df$i] == 1 & df$t < 5) & !(groups[df$i] == 2 & df$t > 26), ]
  roles <- gauge_roles(gc = "c", qtv = "(Intercept)", qc = "g")
  fit <- gauge_fit(df, groups, roles, 20)
  ref <- gauge_reference(df, groups, roles, 20, hats = TRUE)
  gauge_expect_fit(fit, ref)
  expect_true(all(is.na(fit$coefficients$tv[1:4, , 1])))
  expect_true(all(is.na(fit$coefficients$tv[27:30, , 2])))
  gauge_expect_reconstruction(fit)
  df <- df[df$t != 14, ]
  native <- gauge_native_fit(df, groups, roles, 20)
  ref <- gauge_reference(df, groups, roles, 20, time_grid = 1:30)
  expect_equal(c(native$IC$fitted) + stats::ave(df$y, df$i), ref$fitted, tolerance = 1e-8)
  expect_equal(sum(native$edf) + native$edf_global, ref$edf_total, tolerance = 1e-8)
})

test_that("post-Lasso EDF agrees with the oracle for the discovered partition", {
  skip_on_cran()
  df <- gauge_data(seed = 15L, T = 24L)
  fit <- fuse_time(y ~ x + z, df, index = c("i", "t"), lambda = c(.005, .05, .5),
                   d = 2L, M = 1L, lambda_smooth = 2.5, global_coef = "(Intercept)",
                   ind_coef = "z", min_group_frac = 0, verbose = FALSE, parallel = FALSE)
  roles <- gauge_roles(qtv = "(Intercept)", wtv = "z")
  oracle <- gauge_fit(df, fit$groups$groups, roles, 2.5, rho = fit$args$rho)
  ref <- gauge_reference(df, fit$groups$groups, roles, 2.5, hats = TRUE)
  gauge_expect_fit(fit, ref)
  expect_equal(fit$fitted, oracle$fitted, tolerance = 1e-9)
  expect_equal(fit$edf, oracle$edf, tolerance = 1e-9)
  expect_equal(fit$edf_ind, oracle$edf_ind, tolerance = 1e-9)
  expect_equal(fit$edf_global, oracle$edf_global, tolerance = 1e-9)
})
