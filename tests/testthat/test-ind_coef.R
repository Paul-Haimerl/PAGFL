# The reference implementation below is deliberately independent of the package internals:
# the criterion is solved as ONE dense bordered system over (xi_1, ..., xi_K, theta,
# psi_1, ..., psi_N), never by profiling anything out. Agreement therefore checks the
# derivation, not just the arithmetic. Only osullivan_penalty / assemble_penalty_mat are
# borrowed, and those are pinned separately in test-smooth_penalty.R.
#
# The single falsifiable encoding of the penalty convention lives in `ref_joint_ind`:
# P_W enters kronecker(diag(N), P_W) with NO `stage` switch, because psi_i is a singleton
# group in both the ADMM and the post-Lasso stage. P_Q, by contrast, is N*P_Q then P_Q.

ref_pinv <- function(A, tol = NULL) {
  s <- svd(A)
  if (is.null(tol)) tol <- max(dim(A)) * max(s$d) * .Machine$double.eps
  pos <- s$d > tol
  if (!any(pos)) return(matrix(0, ncol(A), nrow(A)))
  s$v[, pos, drop = FALSE] %*% ((1 / s$d[pos]) * t(s$u[, pos, drop = FALSE]))
}

ref_basis <- function(n_periods, d, M) {
  knots <- seq(1, n_periods, length.out = M + 2)
  splines::splineDesign(
    knots = c(rep(knots[1], d), knots, rep(knots[length(knots)], d)),
    x = 1:n_periods, ord = d + 1, outer.ok = TRUE
  )
}

# Regressor-major, spline-minor: [x_it1 * b(v_t), ..., x_itp * b(v_t)]
ref_Z <- function(Xmat, B, t_index) {
  if (is.null(Xmat) || ncol(Xmat) == 0) return(matrix(0, length(t_index), 0))
  do.call(cbind, lapply(seq_len(ncol(Xmat)), function(j) Xmat[, j] * B[t_index, , drop = FALSE]))
}

ref_demean <- function(A, i_index) {
  if (is.null(A)) return(NULL)
  if (is.vector(A)) return(A - stats::ave(A, i_index))
  if (ncol(A) == 0) return(A)
  apply(A, 2, function(col) col - stats::ave(col, i_index))
}

ref_blkdiag <- function(mats) {
  mats <- Filter(function(m) !is.null(m) && nrow(m) > 0, mats)
  if (length(mats) == 0) return(matrix(0, 0, 0))
  nr <- sum(vapply(mats, nrow, 1L))
  nc <- sum(vapply(mats, ncol, 1L))
  out <- matrix(0, nr, nc)
  r <- 0
  cc <- 0
  for (m in mats) {
    out[r + seq_len(nrow(m)), cc + seq_len(ncol(m))] <- m
    r <- r + nrow(m)
    cc <- cc + ncol(m)
  }
  out
}

# THE ORACLE. One dense bordered solve; nothing is profiled out.
# `stage = "admm"` puts one P per UNIT and N*P_Q on the global block;
# `stage = "post"` puts one P per GROUP and P_Q once. P_W is once per unit in BOTH.
ref_joint_ind <- function(y, Z, Q, W, i_index, groups, P, P_Q, P_W, stage) {
  N <- length(groups)
  K <- max(groups)
  rows <- lapply(seq_len(N), function(i) which(i_index == i))
  ord <- unlist(rows)
  yg <- y[ord]
  n <- length(ord)
  ps <- ncol(Z)
  qs <- ncol(Q)
  rs <- ncol(W)
  Zg <- matrix(0, n, ps * K)
  Wg <- matrix(0, n, rs * N)
  pos <- 0
  for (i in seq_len(N)) {
    ni <- length(rows[[i]])
    idx <- pos + seq_len(ni)
    if (ps > 0) Zg[idx, (groups[i] - 1) * ps + seq_len(ps)] <- Z[rows[[i]], , drop = FALSE]
    if (rs > 0) Wg[idx, (i - 1) * rs + seq_len(rs)] <- W[rows[[i]], , drop = FALSE]
    pos <- pos + ni
  }
  Qg <- if (qs > 0) Q[ord, , drop = FALSE] else matrix(0, n, 0)
  A <- cbind(Zg, Qg, Wg)
  PQs <- if (stage == "admm") N * P_Q else P_Q
  Pgrp <- if (stage == "admm") kronecker(diag(N), P) else kronecker(diag(K), P)
  Rp <- ref_blkdiag(list(Pgrp, PQs, kronecker(diag(N), P_W)))
  if (nrow(Rp) == 0) Rp <- matrix(0, ncol(A), ncol(A))
  sol <- c(ref_pinv(crossprod(A) + Rp) %*% crossprod(A, yg))
  list(
    xi = if (ps > 0) matrix(sol[seq_len(ps * K)], nrow = ps) else NULL,
    theta = if (qs > 0) sol[ps * K + seq_len(qs)] else NULL,
    psi = if (rs > 0) matrix(sol[ps * K + qs + seq_len(rs * N)], nrow = rs) else NULL,
    A = A, yg = yg, Rp = Rp, ord = ord
  )
}

# ---------------------------------------------------------------------------
# DGPs. The individual regressor is deliberately CORRELATED with the grouped one:
# with orthogonal blocks the concentration is exact for the wrong reasons too, and
# every trap in the derivation becomes invisible.
# ---------------------------------------------------------------------------

stat_data <- function(N, T, seed = 7, rho_xz = 0.7) {
  set.seed(seed)
  i <- rep(1:N, each = T)
  t <- rep(1:T, N)
  grp <- rep(1:2, length.out = N)
  x <- stats::rnorm(N * T)
  z <- rho_xz * x + stats::rnorm(N * T, sd = .5)
  psi_i <- seq(-1, 1, length.out = N)
  y <- x * ifelse(grp[i] == 1, 1, -1.5) + z * psi_i[i] +
    stats::rnorm(N * T, sd = .3) + rep(stats::rnorm(N), each = T)
  list(df = data.frame(y = y, x = x, z = z, i = i, t = t), grp = grp, psi = psi_i)
}

tv_data <- function(N, T, seed = 11) {
  set.seed(seed)
  i <- rep(1:N, each = T)
  t <- rep(1:T, N)
  v <- (t - 1) / (T - 1)
  x <- stats::rnorm(N * T)
  z <- 0.6 * x + stats::rnorm(N * T, sd = .5) # individual, time-varying
  r <- stats::rnorm(N * T) # individual, time-constant
  cc <- stats::rnorm(N * T) # grouped, time-constant
  grp <- rep(1:2, length.out = N)
  psi_i <- seq(-1, 1, length.out = N)
  y <- x * ifelse(grp[i] == 1, sin(2 * pi * v), 1.5 * v) + cc * .3 +
    z * psi_i[i] * cos(pi * v) + r * psi_i[i] +
    stats::rnorm(N * T, sd = .4) + rep(stats::rnorm(N), each = T)
  list(df = data.frame(y = y, x = x, z = z, r = r, cc = cc, i = i, t = t), grp = grp, psi = psi_i)
}

# Demeaned design blocks exactly as the package builds them, for the tv case
tv_blocks <- function(df, d = 3, M = 2, ls = 0) {
  T <- length(unique(df$t))
  B <- ref_basis(T, d, M)
  Zt <- ref_demean(cbind(ref_Z(as.matrix(df[, "x", drop = FALSE]), B, df$t), df$cc), df$i)
  Wt <- ref_demean(cbind(ref_Z(as.matrix(df[, "z", drop = FALSE]), B, df$t), df$r), df$i)
  yt <- ref_demean(df$y, df$i)
  J <- M + d + 1
  if (ls > 0) {
    Om <- PAGFL:::osullivan_penalty(d = d, M = M)
    P <- PAGFL:::assemble_penalty_mat(Omega = Om, lambda_smooth = ls, p = 1, p_const = 1)
    P_W <- PAGFL:::assemble_penalty_mat(Omega = Om, lambda_smooth = ls, p = 1, p_const = 1)
  } else {
    P <- matrix(0, J + 1, J + 1)
    P_W <- matrix(0, J + 1, J + 1)
  }
  list(B = B, Zt = Zt, Wt = Wt, yt = yt, P = P, P_W = P_W, J = J)
}


test_that("ind_coef = NULL leaves every estimator untouched", {
  skip_on_cran()
  s <- stat_data(8, 25)
  a <- pagfl(y ~ x + z - 1, data = s$df, index = c("i", "t"), lambda = 2, verbose = FALSE)
  b <- pagfl(y ~ x + z - 1, data = s$df, index = c("i", "t"), lambda = 2, ind_coef = NULL, verbose = FALSE)
  a$call <- b$call <- NULL
  expect_identical(a, b)
  expect_null(a$coefficients_ind)

  tv <- tv_data(6, 25)
  f1 <- fuse_time(y ~ x + cc - 1, data = tv$df, index = c("i", "t"), lambda = 4, d = 3, M = 2,
                  const_coef = "cc", verbose = FALSE, parallel = FALSE)
  f2 <- fuse_time(y ~ x + cc - 1, data = tv$df, index = c("i", "t"), lambda = 4, d = 3, M = 2,
                  const_coef = "cc", ind_coef = NULL, verbose = FALSE, parallel = FALSE)
  f1$call <- f2$call <- NULL
  expect_identical(f1, f2)
  expect_named(f1$coefficients, c("tv", "const"))
})


test_that("static post-Lasso estimates match a dense bordered solve", {
  skip_on_cran()
  s <- stat_data(8, 25)
  est <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                     ind_coef = "z", verbose = FALSE)
  Zt <- ref_demean(as.matrix(s$df[, "x", drop = FALSE]), s$df$i)
  Wt <- ref_demean(as.matrix(s$df[, "z", drop = FALSE]), s$df$i)
  yt <- ref_demean(s$df$y, s$df$i)
  ref <- ref_joint_ind(yt, Zt, matrix(0, nrow(Zt), 0), Wt, s$df$i, s$grp,
                       matrix(0, 1, 1), matrix(0, 0, 0), matrix(0, 1, 1), "post")
  expect_equal(unname(c(t(est$coefficients))), c(ref$xi), tolerance = 1e-8)
  expect_equal(unname(c(est$coefficients_ind)), c(ref$psi), tolerance = 1e-8)

  # The joint first-order conditions must vanish in BOTH blocks, scaled
  sol <- c(c(ref$xi), c(ref$psi))
  grad <- crossprod(ref$A, ref$yg - ref$A %*% sol) - ref$Rp %*% sol
  sc <- max(1, max(abs(crossprod(ref$A, ref$yg))))
  expect_lt(max(abs(grad)) / sc, 1e-8)
})


test_that("the individual coefficients recover the truth as T grows", {
  skip_on_cran()
  err <- vapply(c(20, 120), function(T) {
    s <- stat_data(6, T, seed = 3)
    est <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                       ind_coef = "z", verbose = FALSE)
    max(abs(c(est$coefficients_ind) - s$psi))
  }, numeric(1))
  expect_lt(err[2], err[1])
  expect_lt(err[2], 0.15)
})


test_that("the penalized individual block uses the one-sided Gram, not M squared", {
  skip_on_cran()
  # Trap 2. M_i = I - W A_i W' is a ridge SMOOTHER, not a projector, once lambda_smooth > 0.
  # Residualising and re-cross-multiplying gives Z'M^2 Z, too small by exactly
  # Z'W A P_W A W'Z -- silently, and identically zero at lambda_smooth = 0, which is why an
  # unpenalized suite cannot see it.
  tv <- tv_data(6, 30)
  for (ls in c(0, 2.5)) {
    bl <- tv_blocks(tv$df, ls = ls)
    est <- grouped_tv_plm(y ~ x + z + r + cc - 1, data = tv$df, groups = tv$grp,
                          index = c("i", "t"), d = 3, M = 2, lambda_smooth = ls,
                          const_coef = c("cc", "r"), ind_coef = c("z", "r"),
                          verbose = FALSE, parallel = FALSE)
    ref <- ref_joint_ind(bl$yt, bl$Zt, matrix(0, nrow(bl$Zt), 0), bl$Wt, tv$df$i, tv$grp,
                         bl$P, matrix(0, 0, 0), bl$P_W, "post")
    # correct: one-sided
    got_const <- unname(c(est$coefficients$const_ind))
    ref_const <- ref$psi[bl$J + 1, ]
    expect_equal(got_const, ref_const, tolerance = 1e-8)

    # negative control: the M-squared variant, built here explicitly
    N <- length(tv$grp)
    A_i <- lapply(seq_len(N), function(i) {
      Wi <- bl$Wt[tv$df$i == i, , drop = FALSE]
      ref_pinv(crossprod(Wi) + bl$P_W)
    })
    one_sided <- m_squared <- 0
    for (i in seq_len(N)) {
      Wi <- bl$Wt[tv$df$i == i, , drop = FALSE]
      Zi <- bl$Zt[tv$df$i == i, , drop = FALSE]
      Mi <- diag(nrow(Wi)) - Wi %*% A_i[[i]] %*% t(Wi)
      one_sided <- one_sided + sum(abs(crossprod(Zi, Mi %*% Zi)))
      m_squared <- m_squared + sum(abs(crossprod(Zi, Mi %*% Mi %*% Zi)))
    }
    gap <- abs(one_sided - m_squared) / max(1, one_sided)
    if (ls == 0) {
      expect_lt(gap, 1e-10) # M is a projector, the two coincide
    } else {
      expect_gt(gap, 1e-6) # they must be distinguishable, or the test has no power
    }
  }
})


test_that("the individual curvature penalty is applied once per unit, not N times", {
  skip_on_cran()
  # The falsifiable encoding of the penalty convention. psi_i is a singleton group in BOTH
  # stages, so P_W never picks up an N -- unlike P_Q, which is N*P_Q then P_Q.
  tv <- tv_data(6, 30)
  bl <- tv_blocks(tv$df, ls = 2.5)
  est <- grouped_tv_plm(y ~ x + z + r + cc - 1, data = tv$df, groups = tv$grp,
                        index = c("i", "t"), d = 3, M = 2, lambda_smooth = 2.5,
                        const_coef = c("cc", "r"), ind_coef = c("z", "r"),
                        verbose = FALSE, parallel = FALSE)
  ok <- ref_joint_ind(bl$yt, bl$Zt, matrix(0, nrow(bl$Zt), 0), bl$Wt, tv$df$i, tv$grp,
                      bl$P, matrix(0, 0, 0), bl$P_W, "post")
  N <- length(tv$grp)
  bad <- ref_joint_ind(bl$yt, bl$Zt, matrix(0, nrow(bl$Zt), 0), bl$Wt, tv$df$i, tv$grp,
                       bl$P, matrix(0, 0, 0), N * bl$P_W, "post")
  got <- unname(c(est$coefficients$const_ind))
  expect_equal(got, ok$psi[bl$J + 1, ], tolerance = 1e-8)
  # the wrong scaling must be distinguishable
  expect_gt(max(abs(ok$psi - bad$psi)), 1e-4)
})


test_that("ind_coef and global_coef compose, and match the joint solve", {
  skip_on_cran()
  set.seed(21)
  N <- 8
  T <- 30
  i <- rep(1:N, each = T)
  grp <- rep(1:2, length.out = N)
  x <- stats::rnorm(N * T)
  z <- 0.6 * x + stats::rnorm(N * T, sd = .5)
  w <- 0.5 * x + 0.4 * z + stats::rnorm(N * T, sd = .5) # correlated with BOTH
  psi_i <- seq(-1, 1, length.out = N)
  y <- x * ifelse(grp[i] == 1, 1, -1.5) + z * psi_i[i] + w * 0.8 +
    stats::rnorm(N * T, sd = .3) + rep(stats::rnorm(N), each = T)
  df <- data.frame(y = y, x = x, z = z, w = w, i = i, t = rep(1:T, N))

  est <- grouped_plm(y ~ x + z + w - 1, data = df, groups = grp, index = c("i", "t"),
                     global_coef = "w", ind_coef = "z", verbose = FALSE)
  Zt <- ref_demean(as.matrix(df[, "x", drop = FALSE]), df$i)
  Qt <- ref_demean(as.matrix(df[, "w", drop = FALSE]), df$i)
  Wt <- ref_demean(as.matrix(df[, "z", drop = FALSE]), df$i)
  yt <- ref_demean(df$y, df$i)
  ref <- ref_joint_ind(yt, Zt, Qt, Wt, df$i, grp,
                       matrix(0, 1, 1), matrix(0, 1, 1), matrix(0, 1, 1), "post")
  expect_equal(unname(c(t(est$coefficients))), c(ref$xi), tolerance = 1e-8)
  expect_equal(unname(c(est$coefficients_global)), c(ref$theta), tolerance = 1e-8)
  expect_equal(unname(c(est$coefficients_ind)), c(ref$psi), tolerance = 1e-8)

  # gradient must vanish in all THREE blocks
  sol <- c(c(ref$xi), c(ref$theta), c(ref$psi))
  grad <- crossprod(ref$A, ref$yg - ref$A %*% sol)
  sc <- max(1, max(abs(crossprod(ref$A, ref$yg))))
  expect_lt(max(abs(grad)) / sc, 1e-8)
})


test_that("the individual correction is block diagonal across units", {
  skip_on_cran()
  # The mirror of Trap 1: the GLOBAL correction couples units, the INDIVIDUAL one must not.
  # Copying the stacked-U shape would manufacture -WtZ_i' A WtZ_j off-diagonal blocks.
  s <- stat_data(6, 25)
  Zt <- ref_demean(as.matrix(s$df[, "x", drop = FALSE]), s$df$i)
  Wt <- ref_demean(as.matrix(s$df[, "z", drop = FALSE]), s$df$i)
  N <- 6
  off <- 0
  for (a in seq_len(N)) {
    for (b in seq_len(N)) {
      if (a == b) next
      Wa <- Wt[s$df$i == a, , drop = FALSE]
      Za <- Zt[s$df$i == a, , drop = FALSE]
      Wb <- Wt[s$df$i == b, , drop = FALSE]
      Zb <- Zt[s$df$i == b, , drop = FALSE]
      off <- off + abs(crossprod(Za, Wa) %*% ref_pinv(crossprod(Wa)) %*% crossprod(Wb, Zb))
    }
  }
  # W is block diagonal by unit, so cross-unit terms never enter the criterion at all:
  # the value above is what a WRONG (stacked) implementation would subtract
  expect_gt(off, 1e-6) # the wrong implementation is genuinely different
  # and the estimator agrees with the block-diagonal reference
  ref <- ref_joint_ind(ref_demean(s$df$y, s$df$i), Zt, matrix(0, nrow(Zt), 0), Wt,
                       s$df$i, s$grp, matrix(0, 1, 1), matrix(0, 0, 0), matrix(0, 1, 1), "post")
  est <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                     ind_coef = "z", verbose = FALSE)
  expect_equal(unname(c(est$coefficients_ind)), c(ref$psi), tolerance = 1e-8)
})


test_that("a singleton group structure makes ind_coef and grouped coefficients identical", {
  skip_on_cran()
  # Independent of ref_joint_ind: with every unit its own group, one P per group IS one P
  # per unit, so declaring a regressor `ind_coef` must equal leaving it grouped -- at ANY
  # lambda_smooth. This pins the once-per-unit convention from a second direction.
  tv <- tv_data(5, 30)
  N <- 5
  for (ls in c(0, 3)) {
    a <- grouped_tv_plm(y ~ x + z - 1, data = tv$df, groups = seq_len(N), index = c("i", "t"),
                        d = 3, M = 2, lambda_smooth = ls, ind_coef = "z",
                        verbose = FALSE, parallel = FALSE)
    b <- grouped_tv_plm(y ~ x + z - 1, data = tv$df, groups = seq_len(N), index = c("i", "t"),
                        d = 3, M = 2, lambda_smooth = ls, verbose = FALSE, parallel = FALSE)
    expect_equal(unname(a$coefficients$tv_ind[, 1, ]), unname(b$coefficients$tv[, 2, ]),
                 tolerance = 1e-7)
  }
  # Control: at K < N the two are NOT the same estimator, so the equivalence above is
  # genuinely about the singleton case and not a vacuous identity
  a2 <- grouped_tv_plm(y ~ x + z - 1, data = tv$df, groups = tv$grp, index = c("i", "t"),
                       d = 3, M = 2, lambda_smooth = 0, ind_coef = "z",
                       verbose = FALSE, parallel = FALSE)
  b2 <- grouped_tv_plm(y ~ x + z - 1, data = tv$df, groups = tv$grp, index = c("i", "t"),
                       d = 3, M = 2, lambda_smooth = 0, verbose = FALSE, parallel = FALSE)
  expect_gt(max(abs(a2$coefficients$tv_ind[, 1, ] - b2$coefficients$tv[, 2, tv$grp])), 1e-4)
})


test_that("the reported fit genuinely carries the individual contribution", {
  skip_on_cran()
  # `est$fitted + est$residuals == y` and `IC$msr == mean(residuals^2)` are TAUTOLOGIES:
  # ICGlobal defines resid = y - fit and msr from that same vector, so both hold whatever
  # `fit` contains -- even with the W~ psi term dropped from it entirely. They are kept
  # below only as a cheap consistency check on how the slots are populated (NA leakage,
  # length mismatch), never as evidence about psi.
  #
  # The real check compares the residuals against an INDEPENDENT joint solve, which is the
  # only thing that can distinguish a fit assembled from alpha and theta alone.
  tv <- tv_data(6, 30)
  bl <- tv_blocks(tv$df, ls = 2.5)
  est <- grouped_tv_plm(y ~ x + z + r + cc - 1, data = tv$df, groups = tv$grp,
                        index = c("i", "t"), d = 3, M = 2, lambda_smooth = 2.5,
                        const_coef = c("cc", "r"), ind_coef = c("z", "r"),
                        verbose = FALSE, parallel = FALSE)
  expect_equal(c(est$fitted + est$residuals), tv$df$y, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(est$IC$msr, mean(est$residuals^2), tolerance = 1e-8)

  ref <- ref_joint_ind(bl$yt, bl$Zt, matrix(0, nrow(bl$Zt), 0), bl$Wt, tv$df$i, tv$grp,
                       bl$P, matrix(0, 0, 0), bl$P_W, "post")
  sol <- c(c(ref$xi), c(ref$psi))
  resid_ref <- ref$yg - ref$A %*% sol
  # tv_data is already laid out unit-blocked, so ref$ord is the identity
  expect_identical(ref$ord, seq_along(ref$ord))
  expect_equal(unname(est$residuals), c(resid_ref), tolerance = 1e-8)

  # Negative control: residuals that drop the individual contribution are a different and
  # much larger quantity, so the comparison above has power
  n_xi <- length(c(ref$xi))
  resid_no_ind <- ref$yg - ref$A[, seq_len(n_xi), drop = FALSE] %*% c(ref$xi)
  expect_gt(max(abs(resid_no_ind - resid_ref)), 1e-3)

  # The concentrated criterion is NOT the residual sum: it exceeds it by sum_i psi'P_W psi,
  # and the two coincide only at lambda_smooth = 0
  pen <- sum(vapply(seq_len(ncol(ref$psi)),
                    function(k) c(crossprod(ref$psi[, k], bl$P_W %*% ref$psi[, k])), numeric(1)))
  expect_gt(pen, 1e-6)
})


test_that("the output carries the individual block in the documented shape", {
  skip_on_cran()
  tv <- tv_data(6, 30)
  est <- grouped_tv_plm(y ~ x + z + r + cc - 1, data = tv$df, groups = tv$grp,
                        index = c("i", "t"), d = 3, M = 2, lambda_smooth = 2.5,
                        const_coef = c("cc", "r"), ind_coef = c("z", "r"),
                        verbose = FALSE, parallel = FALSE)
  expect_named(est$coefficients, c("tv", "const", "tv_ind", "const_ind"))
  expect_equal(dim(est$coefficients$tv_ind), c(30L, 1L, 6L))
  expect_equal(dim(est$coefficients$const_ind), c(6L, 1L))
  expect_equal(dimnames(est$coefficients$const_ind)[[2]], "r")
  # coef() slots the per-unit columns in directly; no broadcast across units
  cf <- coef(est)
  expect_equal(dim(cf), c(30L, 4L, 6L))
  expect_gt(diff(range(cf[1, "r", ])), 1e-8) # genuinely unit-specific

  s <- stat_data(8, 25)
  st <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                    ind_coef = "z", verbose = FALSE)
  expect_equal(dim(st$coefficients_ind), c(8L, 1L))
  expect_equal(rownames(st$coefficients_ind), as.character(1:8))
  expect_equal(unname(coef(st)[, "z"]), unname(c(st$coefficients_ind)), tolerance = 1e-12)
  expect_equal(df.residual(st), nrow(s$df) - 8 - 1 * 2 - 8 * 1)
})


test_that("the individual coefficients are matched to units by name", {
  skip_on_cran()
  # A positional mismatch would attach unit j's coefficients to unit i silently
  s <- stat_data(6, 25)
  s$df$i <- c("north", "south", "east", "west", "up", "down")[s$df$i]
  est <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                     ind_coef = "z", verbose = FALSE)
  cf <- coef(est)
  expect_setequal(rownames(cf), rownames(est$coefficients_ind))
  for (nm in rownames(cf)) {
    expect_equal(unname(cf[nm, "z"]), unname(est$coefficients_ind[nm, 1]), tolerance = 1e-12)
  }
})


test_that("an idiosyncratic time-varying intercept is permitted and centred", {
  skip_on_cran()
  tv <- tv_data(6, 30)
  est <- grouped_tv_plm(y ~ x, data = tv$df, groups = tv$grp, index = c("i", "t"),
                        d = 3, M = 2, lambda_smooth = 5, ind_coef = "(Intercept)",
                        verbose = FALSE, parallel = FALSE)
  expect_equal(dim(est$coefficients$tv_ind), c(30L, 1L, 6L))
  # the level is absorbed by the unit's own fixed effect, so each curve is centred
  for (i in 1:6) expect_lt(abs(mean(est$coefficients$tv_ind[, 1, i])), 1e-8)
  # the curves genuinely differ across units, or the test proves nothing
  expect_gt(diff(range(est$coefficients$tv_ind[1, 1, ])), 1e-6)

  # Statically the same regressor carries no information at all: it IS the fixed effect
  s <- stat_data(6, 25)
  s$df$const <- 1
  expect_error(
    grouped_plm(y ~ x + const - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                ind_coef = "const", verbose = FALSE),
    "time-invariant"
  )
})


test_that("a grouped intercept alongside an idiosyncratic one is rejected", {
  skip_on_cran()
  # The guard that makes the benign branch safe: free unit-specific time paths would
  # otherwise swallow the grouped time-varying intercept whole
  tv <- tv_data(6, 30)
  # A GROUPED regressor that is constant within each unit spans the same B-spline space
  # per unit as an idiosyncratic intercept does, so concentrating psi out annihilates it
  tv$df$unitvar <- as.numeric(tv$df$i)
  expect_error(
    grouped_tv_plm(y ~ x + unitvar, data = tv$df, groups = tv$grp, index = c("i", "t"),
                   d = 3, M = 2, lambda_smooth = 5, ind_coef = "(Intercept)",
                   verbose = FALSE, parallel = FALSE),
    "not identified"
  )
  # Control: without the within-unit-constant grouped regressor the same idiosyncratic
  # intercept is perfectly estimable, so the guard is not firing for an unrelated reason
  expect_no_error(
    grouped_tv_plm(y ~ x, data = tv$df, groups = tv$grp, index = c("i", "t"),
                   d = 3, M = 2, lambda_smooth = 5, ind_coef = "(Intercept)",
                   verbose = FALSE, parallel = FALSE)
  )
})


test_that("unidentified and malformed individual specifications are rejected", {
  skip_on_cran()
  s <- stat_data(6, 25)
  expect_error(
    grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                ind_coef = "nope", verbose = FALSE), "not part of the formula")
  expect_error(
    grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                global_coef = "z", ind_coef = "z", verbose = FALSE), "cannot be both")
  expect_error(
    grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                ind_coef = 1, verbose = FALSE), "character")
  expect_error(
    grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                ind_coef = c("z", "z"), verbose = FALSE), "duplicated")
  expect_error(
    grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                ind_coef = c("x", "z"), verbose = FALSE), "group-specific")
  # PGMM has no least-squares Gram to concentrate over
  set.seed(5)
  s$df$inst <- stats::rnorm(nrow(s$df))
  expect_error(
    grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                method = "PGMM", Z = as.matrix(s$df[, "inst", drop = FALSE]),
                ind_coef = "z", verbose = FALSE), "PLS")
  # too few periods of a unit's own to identify its own block
  short <- s$df[!(s$df$i == 3 & s$df$t > 2), ]
  expect_error(
    grouped_tv_plm(y ~ x + z - 1, data = short, groups = s$grp, index = c("i", "t"),
                   d = 3, M = 2, ind_coef = "z", verbose = FALSE, parallel = FALSE),
    "Not enough observations")
})


test_that("within-unit collinearity is caught per unit, not pooled", {
  skip_on_cran()
  s <- stat_data(6, 25)
  s$df$z2 <- s$df$z
  # exactly collinear within EVERY unit
  expect_error(
    grouped_plm(y ~ x + z + z2 - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                ind_coef = c("z", "z2"), verbose = FALSE), "collinear")
  # control: perturbing z2 makes the same specification estimable, so the check above
  # is not firing for an unrelated reason
  set.seed(9)
  s$df$z2 <- s$df$z + stats::rnorm(nrow(s$df), sd = .4)
  expect_no_error(
    grouped_plm(y ~ x + z + z2 - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                ind_coef = c("z", "z2"), verbose = FALSE))
})


test_that("the split-panel jackknife corrects the individual block jointly", {
  skip_on_cran()
  s <- stat_data(8, 40, seed = 13)
  full <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                      ind_coef = "z", verbose = FALSE)
  corr <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                      ind_coef = "z", bias_correc = TRUE, verbose = FALSE)
  expect_true(corr$args$bias_correc)
  halves <- lapply(1:2, function(h) {
    keep <- if (h == 1) s$df$t <= 20 else s$df$t > 20
    grouped_plm(y ~ x + z - 1, data = s$df[keep, ], groups = s$grp, index = c("i", "t"),
                ind_coef = "z", verbose = FALSE)
  })
  expect_equal(
    unname(c(corr$coefficients_ind)),
    unname(2 * c(full$coefficients_ind) -
             (c(halves[[1]]$coefficients_ind) + c(halves[[2]]$coefficients_ind)) / 2),
    tolerance = 1e-8
  )
  # control: the correction is not a no-op
  expect_gt(max(abs(c(corr$coefficients_ind) - c(full$coefficients_ind))), 1e-6)
})


test_that("the jackknife is skipped, with a warning, when a half cannot identify a unit", {
  skip_on_cran()
  s <- stat_data(8, 40, seed = 13)
  # unit 3's individual regressor is constant over the second half
  s$df$z[s$df$i == 3 & s$df$t > 20] <- 1
  expect_warning(
    est <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                       ind_coef = "z", bias_correc = TRUE, verbose = FALSE),
    "not identified"
  )
  expect_false(est$args$bias_correc)
  plain <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                       ind_coef = "z", verbose = FALSE)
  expect_equal(est$coefficients_ind, plain$coefficients_ind, tolerance = 1e-12)
})


test_that("the serial and parallel paths agree", {
  skip_on_cran()
  tv <- tv_data(6, 30)
  a <- fuse_time(y ~ x + z + cc - 1, data = tv$df, index = c("i", "t"), lambda = c(2, 4, 8),
                 d = 3, M = 2, const_coef = "cc", ind_coef = "z",
                 verbose = FALSE, parallel = FALSE)
  b <- fuse_time(y ~ x + z + cc - 1, data = tv$df, index = c("i", "t"), lambda = c(2, 4, 8),
                 d = 3, M = 2, const_coef = "cc", ind_coef = "z",
                 verbose = FALSE, parallel = TRUE)
  expect_equal(a$coefficients, b$coefficients)
  expect_equal(a$groups$groups, b$groups$groups)
})


test_that("the oracle routine reproduces the post-Lasso stage of the penalized one", {
  skip_on_cran()
  tv <- tv_data(6, 30)
  pen <- fuse_time(y ~ x + z + cc - 1, data = tv$df, index = c("i", "t"), lambda = 4,
                   d = 3, M = 2, lambda_smooth = 2.5, const_coef = "cc", ind_coef = "z",
                   verbose = FALSE, parallel = FALSE)
  orc <- grouped_tv_plm(y ~ x + z + cc - 1, data = tv$df, groups = pen$groups$groups,
                        index = c("i", "t"), d = 3, M = 2, lambda_smooth = 2.5,
                        const_coef = "cc", ind_coef = "z", verbose = FALSE, parallel = FALSE)
  expect_equal(pen$coefficients$tv_ind, orc$coefficients$tv_ind, tolerance = 1e-10)
  expect_equal(pen$coefficients$tv, orc$coefficients$tv, tolerance = 1e-10)
})


test_that("a singleton partition matches the joint solve under both penalties", {
  skip_on_cran()
  # grouped_tv_plm is the ORACLE routine: it has no ADMM stage, so this checks the
  # post-Lasso solve at K = N, where one P per group IS one P per unit. Named for what it
  # actually exercises -- the genuine ADMM coverage is the grouping-recovery test below.
  tv <- tv_data(5, 30)
  N <- 5
  bl <- tv_blocks(tv$df, ls = 2.5)
  est <- grouped_tv_plm(y ~ x + z + r + cc - 1, data = tv$df, groups = seq_len(N),
                        index = c("i", "t"), d = 3, M = 2, lambda_smooth = 2.5,
                        const_coef = c("cc", "r"), ind_coef = c("z", "r"),
                        verbose = FALSE, parallel = FALSE)
  ref <- ref_joint_ind(bl$yt, bl$Zt, matrix(0, nrow(bl$Zt), 0), bl$Wt, tv$df$i, seq_len(N),
                       bl$P, matrix(0, 0, 0), bl$P_W, "post")
  expect_equal(unname(c(est$coefficients$const_ind)), ref$psi[bl$J + 1, ], tolerance = 1e-8)
})


test_that("the S3 methods render the individual block as a pointer", {
  skip_on_cran()
  s <- stat_data(8, 25)
  est <- grouped_plm(y ~ x + z - 1, data = s$df, groups = s$grp, index = c("i", "t"),
                     ind_coef = "z", verbose = FALSE)
  out <- utils::capture.output(summary(est))
  expect_true(any(grepl("Individual coefficients: 8 x 1", out, fixed = TRUE)))
  # constant size in N: the block ITSELF is never printed, only the pointer
  vals <- format(round(c(est$coefficients_ind), 5), nsmall = 5, trim = TRUE)
  for (v in vals) expect_false(any(grepl(v, out, fixed = TRUE)))
  s2 <- stat_data(8, 25)
  est0 <- grouped_plm(y ~ x + z - 1, data = s2$df, groups = s2$grp, index = c("i", "t"),
                      verbose = FALSE)
  out0 <- utils::capture.output(summary(est0))
  expect_false(any(grepl("Individual", out0)))
  expect_snapshot_output(summary(est))
})


test_that("individual curves are blanked outside each unit's own observed periods", {
  skip_on_cran()
  # beta_i(v) is supported only where unit i is observed, which is TIGHTER than the
  # group-level blanking delete_missing_t applies to the grouped block. Without this the
  # reported curve is a silent extrapolation of the spline basis
  tv <- tv_data(6, 30)
  df <- tv$df[!(tv$df$i == 2 & tv$df$t < 4) & !(tv$df$i == 5 & tv$df$t > 27), ]
  est <- grouped_tv_plm(y ~ x + z - 1, data = df, groups = tv$grp, index = c("i", "t"),
                        d = 3, M = 2, lambda_smooth = 2, ind_coef = "z",
                        verbose = FALSE, parallel = FALSE)
  tvi <- est$coefficients$tv_ind
  expect_equal(dim(tvi), c(30L, 1L, 6L))
  expect_equal(unname(which(is.na(tvi[, 1, 2]))), 1:3)
  expect_equal(unname(which(is.na(tvi[, 1, 5]))), 28:30)
  # units with full support keep every period, or the blanking is over-eager
  expect_equal(sum(is.na(tvi[, 1, 1])), 0L)
  expect_equal(sum(is.na(tvi[, 1, 3])), 0L)
})


test_that("the trivial-group merge stays consistent with an individual block", {
  skip_on_cran()
  # mergeTrivialGroupsGlobal re-solves psi for every candidate grouping, because psi depends
  # on the grouping through alpha_{g(i)} and merge decisions are near-ties by construction.
  # The default min_group_frac never reaches this path at small N, so force it.
  set.seed(4)
  N <- 12
  T <- 30
  i <- rep(1:N, each = T)
  grp <- c(rep(1, 5), rep(2, 6), 3) # one deliberately tiny group
  x <- stats::rnorm(N * T)
  z <- 0.6 * x + stats::rnorm(N * T, sd = .5)
  psi_i <- seq(-1, 1, length.out = N)
  y <- x * c(1, -1.5, 4)[grp[i]] + z * psi_i[i] +
    stats::rnorm(N * T, sd = .3) + rep(stats::rnorm(N), each = T)
  df <- data.frame(y = y, x = x, z = z, i = i, t = rep(1:T, N))

  limit <- floor(0.25 * N)
  expect_gte(limit, 1)
  # Guard the guard: without a group below the threshold this test exercises nothing
  loose <- pagfl(y ~ x + z - 1, data = df, index = c("i", "t"), lambda = 0.5,
                 min_group_frac = 0, ind_coef = "z", verbose = FALSE, parallel = FALSE)
  expect_lt(min(table(loose$groups$groups)), limit)

  merged <- pagfl(y ~ x + z - 1, data = df, index = c("i", "t"), lambda = 0.5,
                  min_group_frac = 0.25, ind_coef = "z", verbose = FALSE, parallel = FALSE)
  expect_gte(min(table(merged$groups$groups)), limit)
  expect_gt(stats::cor(c(merged$coefficients_ind), psi_i), 0.8)
})


test_that("the per-unit degrees-of-freedom rule charges q_ind, not p* + q_ind", {
  skip_on_cran()
  # p* is group-shared post-Lasso and regularized by the fusion penalty in the ADMM, so a
  # unit shorter than p* is carried by its group. Charging p* per unit would reject
  # full-rank designs, and would impose on the oracle routines a rule they never had
  # without `ind_coef`.
  set.seed(2)
  N <- 40
  T <- 5
  i <- rep(1:N, each = T)
  X <- matrix(stats::rnorm(N * T * 3), ncol = 3)
  R <- matrix(stats::rnorm(N * T * 2), ncol = 2)
  psi <- matrix(stats::rnorm(N * 2), N, 2)
  grp <- rep(1:2, length.out = N)
  y <- X %*% c(1, -.5, .3) + rowSums(R * psi[i, ]) +
    stats::rnorm(N * T, sd = .2) + rep(stats::rnorm(N), each = T)
  df <- data.frame(y = y, x1 = X[, 1], x2 = X[, 2], x3 = X[, 3],
                   r1 = R[, 1], r2 = R[, 2], i = i, t = rep(1:T, N))
  # T - 1 = 4 < p* + q_ind = 5, yet the joint design has full column rank
  expect_no_error(
    grouped_plm(y ~ x1 + x2 + x3 + r1 + r2 - 1, data = df, groups = grp,
                index = c("i", "t"), ind_coef = c("r1", "r2"), verbose = FALSE))
  # the same estimator without `ind_coef` was always permitted at T - 1 < p, so the
  # individual block must not retro-actively impose a grouped-block rule
  expect_no_error(
    grouped_plm(y ~ x1 + x2 + x3 + r1 + r2 - 1, data = df, groups = grp,
                index = c("i", "t"), verbose = FALSE))
  # but T_i - 1 <= q_ind IS fatal: M_i = 0 and the unit contributes nothing at all
  short <- df[!(df$i == 3 & df$t > 3), ]
  expect_error(
    grouped_plm(y ~ x1 + x2 + x3 + r1 + r2 - 1, data = short, groups = grp,
                index = c("i", "t"), ind_coef = c("r1", "r2"), verbose = FALSE),
    "Not enough observations")
})


test_that("a single unit's collinearity does not reject an identified latent-group model", {
  skip_on_cran()
  # The latent routines pass regspace(1, N) as a PROXY partition: their ADMM stage is
  # regularized by the fusion penalty and their post-Lasso stage aggregates units, so one
  # unit whose own corrected Gram is singular is routinely fine. Only the POOLED Gram,
  # which no grouping can repair, is fatal.
  set.seed(6)
  N <- 12
  T <- 30
  i <- rep(1:N, each = T)
  grp <- rep(1:2, length.out = N)
  x1 <- stats::rnorm(N * T)
  r1 <- stats::rnorm(N * T)
  r1[i == 1] <- x1[i == 1] # collinear for unit 1 ONLY
  psi_i <- seq(-1, 1, length.out = N)
  y <- x1 * ifelse(grp[i] == 1, 1, -1.5) + r1 * psi_i[i] +
    stats::rnorm(N * T, sd = .3) + rep(stats::rnorm(N), each = T)
  df <- data.frame(y = y, x1 = x1, r1 = r1, i = i, t = rep(1:T, N))

  expect_no_error(
    grouped_plm(y ~ x1 + r1 - 1, data = df, groups = grp, index = c("i", "t"),
                ind_coef = "r1", verbose = FALSE))
  expect_no_error(suppressWarnings(
    pagfl(y ~ x1 + r1 - 1, data = df, index = c("i", "t"), lambda = 2,
          ind_coef = "r1", verbose = FALSE, parallel = FALSE)))
  # Control: when EVERY unit is collinear the pooled Gram is annihilated and no grouping
  # can repair it, so this must still be fatal
  df2 <- df
  df2$r1 <- df2$x1
  expect_error(
    pagfl(y ~ x1 + r1 - 1, data = df2, index = c("i", "t"), lambda = 2,
          ind_coef = "r1", verbose = FALSE, parallel = FALSE),
    "not identified")
})


test_that("individual concentration compares rank on the original information scale", {
  skip_on_cran()
  set.seed(1)
  N <- 6
  T <- 25
  i <- rep(1:N, each = T)
  grp <- rep(1:2, each = 3)
  x <- stats::rnorm(N * T)
  y <- x + stats::rnorm(N * T) + rep(stats::rnorm(N), each = T)
  z <- stats::rnorm(N * T)
  df <- data.frame(y = y, x = x, r = x, i = i, t = rep(1:T, N))

  for (scale in c(1e-6, 1, 1e6)) {
    df$x <- scale * x
    df$r <- 3 * df$x
    expect_error(
      pagfl(y ~ x + r - 1, data = df, index = c("i", "t"), lambda = 2,
            ind_coef = "r", verbose = FALSE, parallel = FALSE), "not identified")
    expect_error(
      grouped_plm(y ~ x + r - 1, data = df, groups = grp, index = c("i", "t"),
                  ind_coef = "r", verbose = FALSE), "not identified")

    df$r[i > 3] <- scale * z[i > 3]
    expect_error(
      grouped_plm(y ~ x + r - 1, data = df, groups = grp, index = c("i", "t"),
                  ind_coef = "r", verbose = FALSE), "within a group")

    df$r <- scale * (3 * x + 1e-3 * z)
    expect_no_error(
      grouped_plm(y ~ x + r - 1, data = df, groups = grp, index = c("i", "t"),
                  ind_coef = "r", verbose = FALSE))
  }
})


test_that("the centring rule compares against each unit's own column norm", {
  skip_on_cran()
  # A regressor can be O(1e-4) for one unit and O(1e3) for the rest. A panel-wide
  # threshold would centre away a level that the small unit genuinely identifies.
  set.seed(31)
  N <- 4
  T <- 30
  i <- rep(1:N, each = T)
  t <- rep(1:T, N)
  x <- stats::rnorm(N * T)
  r <- stats::rnorm(N * T) * 1e3
  r[i == 1] <- 1e-4 * (1 + 0.005 * stats::rnorm(T)) # tiny, but genuinely varying
  r[i == 2] <- 7 # exactly constant within the unit
  y <- x + r * 1e-3 + stats::rnorm(N * T, sd = .1) + rep(stats::rnorm(N), each = T)
  df <- data.frame(y = y, x = x, r = r, i = i, t = t)
  est <- grouped_tv_plm(y ~ x + r - 1, data = df, groups = rep(1:2, length.out = N),
                        index = c("i", "t"), d = 3, M = 2, lambda_smooth = 2,
                        ind_coef = "r", verbose = FALSE, parallel = FALSE)
  tvi <- est$coefficients$tv_ind
  # unit 2 IS within-unit constant, so its level is absorbed and the curve is centred
  expect_lt(abs(mean(tvi[, 1, 2])), 1e-8)
  # unit 1 is not, so its level is identified and must be left alone
  expect_gt(abs(mean(tvi[, 1, 1])), 1e-8)
})


test_that("a level non-identification spanning several individual blocks is announced", {
  skip_on_cran()
  # Neither r1 nor r2 is within-unit constant, but r1 + r2 is, so the direction
  # (1_J, 1_J) is null: the fit is unaffected and the SHAPES are identified, but the two
  # LEVELS are only jointly pinned down and no per-curve centring convention applies.
  # Staying silent would report pinv's min-norm choice as an estimate.
  set.seed(17)
  N <- 6
  T <- 30
  i <- rep(1:N, each = T)
  a <- stats::rnorm(N)
  b <- stats::rnorm(N)
  u <- stats::rnorm(N * T)
  x <- stats::rnorm(N * T)
  df <- data.frame(y = 0, x = x, r1 = a[i] + u, r2 = b[i] - u, i = i, t = rep(1:T, N))
  df$y <- x + df$r1 * 0.5 + df$r2 * 0.3 +
    stats::rnorm(N * T, sd = .2) + rep(stats::rnorm(N), each = T)
  grp <- rep(1:2, length.out = N)

  expect_warning(
    est <- grouped_tv_plm(y ~ x + r1 + r2 - 1, data = df, groups = grp, index = c("i", "t"),
                          d = 3, M = 2, ind_coef = c("r1", "r2"), verbose = TRUE,
                          parallel = FALSE),
    "LEVELS"
  )
  # exactly one warning, not one per unit: on a large panel the per-unit form is unusable
  cnt <- 0
  withCallingHandlers(
    { grouped_tv_plm(y ~ x + r1 + r2 - 1, data = df, groups = grp, index = c("i", "t"),
                     d = 3, M = 2, ind_coef = c("r1", "r2"), verbose = TRUE,
                     parallel = FALSE); NULL },
    warning = function(cond) { cnt <<- cnt + 1; invokeRestart("muffleWarning") })
  expect_equal(cnt, 1L)
  # the fit itself is unaffected by the unidentified level
  expect_equal(c(est$fitted + est$residuals), df$y, tolerance = 1e-8, ignore_attr = TRUE)

  # Control: with r2 independent there is no such direction and no warning
  df2 <- df
  df2$r2 <- stats::rnorm(N * T)
  expect_no_warning(
    grouped_tv_plm(y ~ x + r1 + r2 - 1, data = df2, groups = grp, index = c("i", "t"),
                   d = 3, M = 2, ind_coef = c("r1", "r2"), verbose = TRUE, parallel = FALSE))
})


test_that("a grouped time-varying intercept is not mistaken for an absorbed direction", {
  skip_on_cran()
  # A clamped B-spline basis is a partition of unity, so B*1_J = 1_T and a GROUPED
  # time-varying intercept is exactly singular in the 1_J direction with or without
  # `ind_coef` -- a supported, benign level non-identification that fuse_time_output
  # centres away. An absolute rank test on the corrected Gram would reject the DEFAULT
  # time-varying specification, and would do so nondeterministically, because rounding
  # puts the smallest eigenvalue of an exactly singular matrix on either side of zero.
  run <- function(seed, f) {
    set.seed(seed)
    N <- 6
    T <- 30
    d <- data.frame(id = rep(1:N, each = T), t = rep(1:T, N), x1 = stats::rnorm(N * T),
                    w1 = stats::rnorm(N * T), y = stats::rnorm(N * T))
    tryCatch({ f(d, rep(1:2, each = 3)); "OK" }, error = function(e) "ERROR")
  }
  orc <- function(d, g) grouped_tv_plm(y ~ x1 + w1, data = d, index = c("id", "t"), groups = g,
                                       d = 3, M = 2, ind_coef = "w1", verbose = FALSE,
                                       parallel = FALSE)
  pen <- function(d, g) fuse_time(y ~ x1 + w1, data = d, index = c("id", "t"), lambda = 4,
                                  d = 3, M = 2, ind_coef = "w1", verbose = FALSE,
                                  parallel = FALSE)
  # every seed, both routines: the intercept is grouped, so nothing is absorbed
  expect_true(all(vapply(1:12, run, character(1), f = orc) == "OK"))
  expect_true(all(vapply(1:8, run, character(1), f = pen) == "OK"))

  # Control: a grouped regressor that IS time-invariant within units genuinely loses its
  # direction to an idiosyncratic intercept, and must still be fatal
  set.seed(11)
  N <- 6
  T <- 30
  i <- rep(1:N, each = T)
  d2 <- data.frame(y = stats::rnorm(N * T), x = stats::rnorm(N * T),
                   unitvar = as.numeric(i), i = i, t = rep(1:T, N))
  expect_error(
    grouped_tv_plm(y ~ x + unitvar, data = d2, groups = rep(1:2, length.out = N),
                   index = c("i", "t"), d = 3, M = 2, lambda_smooth = 5,
                   ind_coef = "(Intercept)", verbose = FALSE, parallel = FALSE),
    "not identified")
})


test_that("individual curves are centred over each unit's support, not the whole window", {
  skip_on_cran()
  # Outside its support the B-spline extrapolates and diverges, so centring before the
  # out-of-support blanking averages over pure extrapolation and shifts the curve by an
  # arbitrary amount -- and only for the SHORT units, leaving the normalisation
  # inconsistent within one fit.
  set.seed(23)
  T <- 60
  labs <- paste0("u", 1:6)
  df <- do.call(rbind, lapply(1:6, function(k) {
    data.frame(id = labs[k], t = if (k == 1) 1:36 else 1:T)
  }))
  n <- nrow(df)
  df$x1 <- stats::rnorm(n)
  df$x2 <- stats::rnorm(n)
  df$r1 <- stats::rnorm(n)
  df$y <- stats::rnorm(n)
  fit <- grouped_tv_plm(y ~ x1 + x2 + r1, data = df, groups = c(1, 1, 1, 2, 2, 2),
                        index = c("id", "t"), d = 3, M = 1,
                        ind_coef = c("(Intercept)", "r1"), verbose = FALSE, parallel = FALSE)
  mu <- colMeans(fit$coefficients$tv_ind[, "(Intercept)", ], na.rm = TRUE)
  # every unit, short or not, is centred over the periods it actually has
  expect_lt(max(abs(mu)), 1e-8)
  # and the short unit is genuinely short, or this proves nothing
  expect_gt(sum(is.na(fit$coefficients$tv_ind[, "(Intercept)", 1])), 0)
  expect_equal(sum(is.na(fit$coefficients$tv_ind[, "(Intercept)", 2])), 0L)
})


test_that("psi attaches to the right unit regardless of input row order", {
  skip_on_cran()
  # psi is q_ind x N in C++, column i <-> i_index == i+1, and the R boundary attaches
  # dimnames POSITIONALLY. That is only safe because every entry point sorts the data by
  # index and derives i_index by as.integer(factor(...)) under the same collation. A row
  # permutation must therefore change nothing at all.
  set.seed(41)
  N <- 6
  T <- 25
  labs <- c("delta", "charlie", "alpha", "echo", "bravo", "foxtrot")
  i <- rep(1:N, each = T)
  x <- stats::rnorm(N * T)
  z <- 0.6 * x + stats::rnorm(N * T, sd = .5)
  psi_i <- seq(-1.5, 1.5, length.out = N)
  grp <- rep(1:2, length.out = N)
  y <- x * ifelse(grp[i] == 1, 1, -1.5) + z * psi_i[i] +
    stats::rnorm(N * T, sd = .2) + rep(stats::rnorm(N), each = T)
  df <- data.frame(y = y, x = x, z = z, i = labs[i], t = rep(1:T, N),
                   stringsAsFactors = FALSE)
  # `groups` is indexed by SORTED unit label order, the package-wide convention
  ord <- sort(unique(df$i))
  grp_ord <- grp[match(ord, labs)]

  a <- grouped_plm(y ~ x + z - 1, data = df, groups = grp_ord, index = c("i", "t"),
                   ind_coef = "z", verbose = FALSE)
  set.seed(99)
  b <- grouped_plm(y ~ x + z - 1, data = df[sample(nrow(df)), ], groups = grp_ord,
                   index = c("i", "t"), ind_coef = "z", verbose = FALSE)
  nm <- rownames(a$coefficients_ind)
  expect_setequal(nm, labs)
  expect_equal(a$coefficients_ind,
               b$coefficients_ind[match(nm, rownames(b$coefficients_ind)), , drop = FALSE])
  # and the labels carry the RIGHT unit's coefficient, not merely a consistent one
  expect_lt(max(abs(c(a$coefficients_ind) - stats::setNames(psi_i, labs)[nm])), 0.2)
})


test_that("the profiled ADMM recovers the grouping both blocks imply", {
  skip_on_cran()
  # The only end-to-end exercise of the ADMM stage with an individual block: pagfl(), not
  # the oracle routine. The individual and global corrections are folded into the ADMM
  # system before the loop, so a fold that coupled units that the criterion does not
  # couple, or that dropped either correction, would corrupt beta and hence the grouping.
  mk <- function(seed, N = 10, T = 25) {
    set.seed(seed)
    i <- rep(1:N, each = T)
    grp <- rep(1:2, length.out = N)
    x <- stats::rnorm(N * T)
    z <- 0.85 * x + stats::rnorm(N * T, sd = .4)        # individual, correlated with x
    w <- 0.85 * x + 0.85 * z + stats::rnorm(N * T, sd = .4) # global, correlated with both
    psi_i <- seq(-1, 1, length.out = N)
    y <- x * ifelse(grp[i] == 1, 1, -1.2) + z * psi_i[i] + w * 0.8 +
      stats::rnorm(N * T, sd = .5) + rep(stats::rnorm(N), each = T)
    list(df = data.frame(y = y, x = x, z = z, w = w, i = i, t = rep(1:T, N)),
         grp = grp, psi = psi_i)
  }
  ok <- vapply(1:8, function(s) {
    d <- mk(s)
    f <- pagfl(y ~ x + z + w - 1, data = d$df, index = c("i", "t"),
               lambda = c(0.5, 1, 2, 4), global_coef = "w", ind_coef = "z",
               verbose = FALSE, parallel = FALSE)
    g <- as.integer(factor(f$groups$groups))
    tr <- as.integer(factor(d$grp))
    identical(g, tr) || identical(g, 3L - tr)
  }, logical(1))
  expect_true(all(ok))

  # and the blocks it profiled out are themselves recovered
  d <- mk(1)
  f <- pagfl(y ~ x + z + w - 1, data = d$df, index = c("i", "t"),
             lambda = c(0.5, 1, 2, 4), global_coef = "w", ind_coef = "z",
             verbose = FALSE, parallel = FALSE)
  expect_lt(abs(c(f$coefficients_global) - 0.8), 0.15)
  expect_gt(stats::cor(c(f$coefficients_ind), d$psi), 0.9)
})


test_that("the IC charges the individual block flat, N * q_ind, not per group", {
  skip_on_cran()
  # The individual block holds one coefficient vector per UNIT regardless of the grouping,
  # so the term is constant over the lambda grid and selection-neutral. Charging it per
  # group (N * q_ind * K) would bias K_hat downward -- with no error and no NaN, and
  # detectable otherwise only through a printed-output snapshot.
  s <- stat_data(10, 30, seed = 8)
  s$df$w <- 0.5 * s$df$x + stats::rnorm(nrow(s$df), sd = .5)
  s$df$y <- s$df$y + s$df$w * 0.8
  est <- pagfl(y ~ x + z + w - 1, data = s$df, index = c("i", "t"), lambda = c(1, 2, 4),
               global_coef = "w", ind_coef = "z", verbose = FALSE, parallel = FALSE)
  N <- 10
  n_obs <- nrow(s$df)
  rho <- .07 * log(n_obs) / sqrt(n_obs)
  p_grouped <- ncol(est$coefficients)
  K <- est$groups$n_groups
  q_star <- ncol(est$coefficients_global)
  q_ind <- ncol(est$coefficients_ind)
  # pagfl uses the LEVEL form of the IC, msr + penalty
  expect_equal(est$IC$IC,
               est$IC$msr + rho * (p_grouped * K + q_star + N * q_ind),
               tolerance = 1e-8)
  # Negative control: the per-group charge is a different number, so the check has power
  expect_gt(abs(rho * N * q_ind * K - rho * N * q_ind), 1e-6)

  # flat means constant over the grid: every row of the IC path obeys the same identity
  grid <- est$IC$lambda_grid
  expect_equal(unname(grid[, "IC"]),
               unname(grid[, "msr"] + rho * (p_grouped * grid[, "K"] + q_star + N * q_ind)),
               tolerance = 1e-8)
})
