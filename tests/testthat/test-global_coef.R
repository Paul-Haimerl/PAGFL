# Tests for the `global_coef` extension of fuse_time().
#
# The reference implementations below are deliberately independent of the package
# internals: the criterion is solved as ONE dense bordered system over
# (pi_1, ..., pi_N, theta), never by profiling theta out. Agreement therefore checks the
# derivation, not just the arithmetic. Only osullivan_penalty / assemble_penalty_mat are
# borrowed, and those are pinned separately in test-smooth_penalty.R.

# --- file-local reference machinery -----------------------------------------

# arma::pinv with its default tolerance, max(m, n) * max_singular_value * eps
ref_pinv <- function(A, tol = NULL) {
  s <- svd(A)
  if (is.null(tol)) tol <- max(dim(A)) * max(s$d) * .Machine$double.eps
  s$v %*% (ifelse(s$d > tol, 1 / s$d, 0) * t(s$u))
}

ref_basis <- function(n_periods, d, M) {
  v <- (0:(n_periods - 1)) / (n_periods - 1)
  knots <- c(rep(0, d + 1), seq(0, 1, length.out = M + 2)[-c(1, M + 2)], rep(1, d + 1))
  splines::splineDesign(knots = knots, x = v, ord = d + 1)
}

# row it becomes [x_it1 * b(v_t), ..., x_itp * b(v_t)]; regressor-major, spline-minor
ref_Z <- function(Xmat, B, t_index) {
  if (is.null(Xmat) || ncol(Xmat) == 0) return(matrix(0, length(t_index), 0))
  t(vapply(seq_len(nrow(Xmat)),
           function(r) c(kronecker(Xmat[r, , drop = TRUE], B[t_index[r], ])),
           numeric(ncol(Xmat) * ncol(B))))
}

ref_demean <- function(A, i_index) {
  if (is.null(dim(A))) return(A - stats::ave(A, i_index))
  if (ncol(A) == 0) return(A)
  apply(A, 2, function(col) col - stats::ave(col, i_index))
}

ref_blkdiag <- function(mats) {
  out <- matrix(0, sum(vapply(mats, nrow, 1L)), sum(vapply(mats, ncol, 1L)))
  r <- 0; cc <- 0
  for (m in mats) {
    if (nrow(m) > 0 && ncol(m) > 0) out[r + seq_len(nrow(m)), cc + seq_len(ncol(m))] <- m
    r <- r + nrow(m); cc <- cc + ncol(m)
  }
  out
}

# Solve the penalized criterion jointly over (pi, theta) as one dense system.
# `stage` picks the penalty convention: "admm" puts one P per UNIT and N * P_Q on the
# global block, "post" one P per GROUP and P_Q once.
ref_joint <- function(y, Z, Q, i_index, groups, P, P_Q, stage) {
  N <- length(groups)
  K <- max(groups)
  rows <- lapply(seq_len(N), function(i) which(i_index == i))
  Zg <- lapply(seq_len(K), function(k) do.call(rbind, lapply(rows[groups == k], function(r) Z[r, , drop = FALSE])))
  Qg <- lapply(seq_len(K), function(k) do.call(rbind, lapply(rows[groups == k], function(r) Q[r, , drop = FALSE])))
  yg <- unlist(lapply(seq_len(K), function(k) unlist(lapply(rows[groups == k], function(r) y[r]))))
  A <- cbind(ref_blkdiag(Zg), do.call(rbind, Qg))
  PQs <- if (stage == "admm") N * P_Q else P_Q
  R <- ref_blkdiag(list(kronecker(diag(K), P), PQs))
  sol <- ref_pinv(crossprod(A) + R) %*% crossprod(A, yg)
  ps <- ncol(Z)
  list(xi = matrix(sol[seq_len(K * ps)], nrow = ps, ncol = K),
       theta = sol[K * ps + seq_len(ncol(Q))])
}

# A small panel with one grouped time-varying regressor, one grouped time-constant one,
# one global time-varying regressor CORRELATED with the grouped one, and one global
# time-constant one. With G = 0 every trap in the derivation is invisible, so the
# correlation is load bearing.
ref_data <- function(N, T, seed = 11, theta_fun = function(v) cos(pi * v)) {
  set.seed(seed)
  i <- rep(1:N, each = T); t <- rep(1:T, N)
  v <- (t - 1) / (T - 1)
  x <- stats::rnorm(N * T)
  w <- 0.7 * x + stats::rnorm(N * T, sd = .5)
  g <- stats::rnorm(N * T)
  cc <- stats::rnorm(N * T)
  grp <- rep(1:2, length.out = N)
  y <- x * ifelse(grp[i] == 1, sin(2 * pi * v), 1.5 * v) + cc * .3 +
    w * theta_fun(v) + g * (-.6) + stats::rnorm(N * T, sd = .4) + rep(stats::rnorm(N), each = T)
  data.frame(y = y, x = x, cc = cc, w = w, g = g, i = i, t = t)
}

ref_fml <- y ~ x + cc + w + g - 1

ref_fit <- function(df, ls, lambda = 4, d = 3, M = 2, ...) {
  fuse_time(ref_fml, data = df, index = c("i", "t"), lambda = lambda, d = d, M = M,
            lambda_smooth = ls, const_coef = c("cc", "g"), global_coef = c("w", "g"),
            verbose = FALSE, ...)
}

# Rebuild the demeaned design blocks the package sees, for a fitted model
ref_blocks <- function(df, d = 3, M = 2, ls = 0) {
  T <- length(unique(df$t))
  B <- ref_basis(T, d, M)
  Zt <- ref_demean(cbind(ref_Z(cbind(df$x), B, df$t), df$cc), df$i)
  Qt <- ref_demean(cbind(ref_Z(cbind(df$w), B, df$t), df$g), df$i)
  Om <- PAGFL:::osullivan_penalty(d = d, M = M)
  list(B = B, Zt = Zt, Qt = Qt, yt = ref_demean(df$y, df$i),
       P = if (ls > 0) PAGFL:::assemble_penalty_mat(Om, ls, 1, 1) else matrix(0, ncol(Zt), ncol(Zt)),
       P_Q = if (ls > 0) PAGFL:::assemble_penalty_mat(Om, ls, 1, 1) else matrix(0, ncol(Qt), ncol(Qt)))
}

# ---------------------------------------------------------------------------

test_that("global_coef = NULL leaves the estimator untouched", {
  skip_on_cran()
  df <- ref_data(6, 30)
  a <- fuse_time(y ~ x + cc - 1, data = df, index = c("i", "t"), lambda = 4, d = 3, M = 2,
                 const_coef = "cc", verbose = FALSE, parallel = FALSE)
  b <- fuse_time(y ~ x + cc - 1, data = df, index = c("i", "t"), lambda = 4, d = 3, M = 2,
                 const_coef = "cc", global_coef = NULL, verbose = FALSE, parallel = FALSE)
  a$call <- b$call <- NULL
  expect_identical(a, b)
  # the object keeps its old shape: no tv_global / const_global / edf_global
  expect_length(a$coefficients, 2)
  expect_named(a$coefficients, c("tv", "const"))
  expect_null(a$edf_global)
})

test_that("preliminary and post-Lasso estimates match a dense bordered solve", {
  skip_on_cran()
  for (ls in c(0, 2.5)) {
    df <- ref_data(6, 30)
    est <- ref_fit(df, ls, parallel = FALSE)
    bl <- ref_blocks(df, ls = ls)
    J <- 2 + 3 + 1

    # post-Lasso, conditional on the grouping the package found
    ref <- ref_joint(bl$yt, bl$Zt, bl$Qt, df$i, est$groups$groups, bl$P, bl$P_Q, "post")
    expect_equal(unname(est$coefficients$tv_global[, 1]),
                 unname(as.vector(bl$B %*% ref$theta[seq_len(J)])), tolerance = 1e-8)
    expect_equal(unname(est$coefficients$const_global[1, 1]),
                 unname(ref$theta[J + 1]), tolerance = 1e-8)
    for (k in seq_len(est$groups$n_groups)) {
      expect_equal(unname(est$coefficients$tv[, 1, k]),
                   unname(as.vector(bl$B %*% ref$xi[seq_len(J), k])), tolerance = 1e-8)
      expect_equal(unname(est$coefficients$const[k, 1]),
                   unname(ref$xi[J + 1, k]), tolerance = 1e-8)
    }

    # the joint normal equations must vanish in BOTH blocks. This is the airtight
    # discriminator: the once-projected shortcut of Trap 1 fails the first block by
    # exactly the omitted cross-unit coupling, so it cannot pass by coincidence.
    N <- 6
    rows <- lapply(seq_len(N), function(i) which(df$i == i))
    gh <- est$groups$groups
    K <- est$groups$n_groups
    Zg <- lapply(seq_len(K), function(k) do.call(rbind, lapply(rows[gh == k], function(r) bl$Zt[r, , drop = FALSE])))
    Qg <- do.call(rbind, lapply(seq_len(K), function(k) do.call(rbind, lapply(rows[gh == k], function(r) bl$Qt[r, , drop = FALSE]))))
    yg <- unlist(lapply(seq_len(K), function(k) unlist(lapply(rows[gh == k], function(r) bl$yt[r]))))
    A <- cbind(ref_blkdiag(Zg), Qg)
    R <- ref_blkdiag(list(kronecker(diag(K), bl$P), bl$P_Q))
    grad <- (crossprod(A) + R) %*% c(as.vector(ref$xi), ref$theta) - crossprod(A, yg)
    sc <- max(1, max(abs(crossprod(A, yg))))
    expect_lt(max(abs(grad[seq_len(K * ncol(bl$Zt))])) / sc, 1e-8)   # pi block
    expect_lt(max(abs(grad[K * ncol(bl$Zt) + seq_len(ncol(bl$Qt))])) / sc, 1e-8) # theta block
  }
})

test_that("the once-projected shortcut of Trap 1 differs from the joint solution", {
  skip_on_cran()
  # Heterogeneous Q-on-Z covariance across units. Under a HOMOGENEOUS design the
  # shortcut's error decays like T^(-1/2) toward zero, so a homogeneous large-T guard
  # would silently weaken into noise.
  for (ls in c(0, 2.5)) {
    N <- 6; T <- 30
    set.seed(4)
    i <- rep(1:N, each = T); t <- rep(1:T, N); v <- (t - 1) / (T - 1)
    x <- stats::rnorm(N * T)
    a_i <- seq(0.1, 1.5, length.out = N)
    w <- a_i[i] * x + stats::rnorm(N * T, sd = .5)
    cc <- stats::rnorm(N * T); g <- stats::rnorm(N * T)
    y <- x * sin(2 * pi * v) + cc * .3 + w * cos(pi * v) + g * (-.6) +
      stats::rnorm(N * T, sd = .4) + rep(stats::rnorm(N), each = T)
    df <- data.frame(y = y, x = x, cc = cc, w = w, g = g, i = i, t = t)
    bl <- ref_blocks(df, ls = ls)

    correct <- ref_joint(bl$yt, bl$Zt, bl$Qt, df$i, seq_len(N), bl$P, bl$P_Q, "admm")
    # the forbidden shortcut: project once, then reuse the unit-wise routine
    A <- ref_pinv(crossprod(bl$Qt) + N * bl$P_Q)
    Mm <- diag(length(bl$yt)) - bl$Qt %*% A %*% t(bl$Qt)
    y_dd <- Mm %*% bl$yt
    Z_dd <- Mm %*% bl$Zt
    shortcut <- vapply(seq_len(N), function(k) {
      r <- which(df$i == k)
      Zd <- Z_dd[r, , drop = FALSE]
      as.vector(ref_pinv(crossprod(Zd) + bl$P) %*% crossprod(Zd, y_dd[r]))
    }, numeric(ncol(bl$Zt)))
    expect_gt(max(abs(shortcut - correct$xi)) / max(1, max(abs(correct$xi))), 1e-6)
  }
})

test_that("the joint minimiser satisfies the first-order conditions in theta", {
  skip_on_cran()
  for (ls in c(0, 2.5)) {
    df <- ref_data(6, 30)
    est <- ref_fit(df, ls, parallel = FALSE)
    bl <- ref_blocks(df, ls = ls)
    J <- 2 + 3 + 1
    th <- c(solve(crossprod(bl$B), crossprod(bl$B, est$coefficients$tv_global[, 1])),
            est$coefficients$const_global[1, 1])
    sc <- max(1, max(abs(crossprod(bl$Qt, bl$yt))))
    # FOC: -Q'(y - Zbar xi - Q theta) + P_Q theta = 0, i.e. Q'resid = P_Q theta_hat.
    # A MINUS. The two signs coincide only at lambda_smooth = 0, where P_Q vanishes.
    expect_lt(max(abs(crossprod(bl$Qt, est$residuals) - bl$P_Q %*% th)) / sc, 1e-8)
    if (ls > 0) {
      expect_gt(max(abs(crossprod(bl$Qt, est$residuals) + bl$P_Q %*% th)) / sc, 1e-4)
    }
  }
})

test_that("a single group reproduces plain least squares with global columns", {
  skip_on_cran()
  df <- ref_data(6, 30)
  est <- ref_fit(df, ls = 0, lambda = 1e6, parallel = FALSE)
  expect_equal(est$groups$n_groups, 1L, ignore_attr = TRUE)
  bl <- ref_blocks(df, ls = 0)
  fit <- stats::lm.fit(cbind(bl$Zt, bl$Qt), bl$yt)
  J <- 2 + 3 + 1
  expect_equal(unname(est$coefficients$tv[, 1, 1]),
               unname(as.vector(bl$B %*% stats::coef(fit)[seq_len(J)])), tolerance = 1e-7)
  expect_equal(unname(est$coefficients$tv_global[, 1]),
               unname(as.vector(bl$B %*% stats::coef(fit)[ncol(bl$Zt) + seq_len(J)])),
               tolerance = 1e-7)
  expect_equal(unname(est$coefficients$const_global[1, 1]),
               unname(stats::coef(fit)[ncol(bl$Zt) + J + 1]), tolerance = 1e-7)
})

test_that("theta_hat recovers a known coefficient function as T grows", {
  skip_on_cran()
  err <- vapply(c(40, 160), function(T) {
    df <- ref_data(8, T, seed = 3)
    est <- ref_fit(df, ls = 0, lambda = .5, parallel = FALSE)
    v <- (seq_len(T) - 1) / (T - 1)
    mean(abs(est$coefficients$tv_global[, 1] - cos(pi * v)))
  }, numeric(1))
  expect_lt(err[2], err[1])
  expect_lt(err[2], 0.15)
})

test_that("a large smoothness penalty drives the global curve to linearity", {
  skip_on_cran()
  df <- ref_data(6, 30)
  est <- ref_fit(df, ls = 1e8, parallel = FALSE)
  expect_lt(max(abs(diff(diff(est$coefficients$tv_global[, 1])))), 1e-6)
})

test_that("the serial and parallel paths agree", {
  skip_on_cran()
  df <- ref_data(6, 30)
  for (ls in c(0, 2.5)) {
    a <- ref_fit(df, ls, parallel = FALSE)
    b <- ref_fit(df, ls, parallel = TRUE)
    expect_equal(a$coefficients, b$coefficients)
    # the outer-parallel branch engages once the lambda grid has more than two values
    g1 <- ref_fit(df, ls, lambda = c(1, 4, 8), parallel = FALSE)
    g2 <- ref_fit(df, ls, lambda = c(1, 4, 8), parallel = TRUE)
    expect_equal(g1$coefficients, g2$coefficients)
    expect_equal(g1$IC$lambda, g2$IC$lambda)
  }
})

test_that("the output carries the global block in the documented shape", {
  skip_on_cran()
  df <- ref_data(6, 30)
  est <- ref_fit(df, ls = 2.5, parallel = FALSE)
  J <- 2 + 3 + 1
  expect_named(est$coefficients, c("tv", "const", "tv_global", "const_global"))
  expect_equal(dim(est$coefficients$tv_global), c(30L, 1L))
  expect_equal(colnames(est$coefficients$tv_global), "w")
  expect_equal(dim(est$coefficients$const_global), c(1L, 1L))
  expect_equal(dimnames(est$coefficients$const_global), list("Global", "g"))
  # edf_global lies in [0, q*] and is withheld when unpenalized
  expect_true(est$edf_global >= 0 && est$edf_global <= J + 1)
  expect_null(ref_fit(df, ls = 0, parallel = FALSE)$edf_global)
  # coef() broadcasts the globals across every unit
  cf <- coef(est)
  expect_equal(dimnames(cf)[[2]], c("x", "cc", "w", "g"))
  expect_true(all(apply(cf[, "w", ], 1, function(z) diff(range(z))) < 1e-12))
  # df.residual subtracts the global block once, not once per group
  expect_equal(df.residual(est),
               nrow(df) - 6 - (J + 1) * est$groups$n_groups - (J + 1))
})

test_that("the trivial-group merge stays consistent with a global block", {
  skip_on_cran()
  # At lambda_smooth > 0 the usable lambda is far smaller: smoothing shrinks the
  # preliminary differences, which inflates the adaptive weights and strengthens fusion.
  df <- ref_data(12, 30, seed = 2)
  mgf <- 0.34
  limit <- floor(mgf * 12)
  # The merge only engages when floor(min_group_frac * N) >= 1 AND the partition holds
  # both trivial and non-trivial groups. At the default min_group_frac = 0.05 the limit
  # is 0 for any N <= 19, so a merge test written without this assertion silently
  # exercises nothing. Recover the pre-merge partition by disabling the merge.
  pre <- table(ref_fit(df, ls = 0.5, lambda = 0.06, min_group_frac = 0,
                       parallel = FALSE)$groups$groups)
  expect_gte(limit, 1)
  expect_true(any(pre < limit))    # at least one trivial group to reassign
  expect_true(any(pre >= limit))   # and somewhere to put it
  est <- ref_fit(df, ls = 0.5, lambda = 0.06, min_group_frac = mgf, parallel = FALSE)
  expect_lt(est$groups$n_groups, length(pre))   # the merge really reduced K
  expect_true(all(table(est$groups$groups) >= 1))
  bl <- ref_blocks(df, ls = 0.5)
  ref <- ref_joint(bl$yt, bl$Zt, bl$Qt, df$i, est$groups$groups, bl$P, bl$P_Q, "post")
  J <- 2 + 3 + 1
  expect_equal(unname(est$coefficients$tv_global[, 1]),
               unname(as.vector(bl$B %*% ref$theta[seq_len(J)])), tolerance = 1e-8)
})

test_that("the theta slice boundary is right with several global blocks", {
  skip_on_cran()
  # With p3 = p4 = 1 an off-by-J in the split of theta into
  #   [J*p3 spline coefficients | p4 constants]
  # still lands on a plausible-looking number. Two of each makes it unmistakable.
  set.seed(5)
  N <- 8; T <- 40
  i <- rep(1:N, each = T); t <- rep(1:T, N); v <- (t - 1) / (T - 1)
  x1 <- stats::rnorm(N * T); x2 <- stats::rnorm(N * T)
  w1 <- 0.7 * x1 + stats::rnorm(N * T, sd = .5)
  w2 <- stats::rnorm(N * T)
  g1 <- stats::rnorm(N * T); g2 <- stats::rnorm(N * T)
  cc <- stats::rnorm(N * T)
  grp <- rep(1:2, length.out = N)
  y <- x1 * ifelse(grp[i] == 1, sin(2 * pi * v), 1.5 * v) + x2 * .4 + cc * .3 +
    w1 * cos(pi * v) + w2 * (0.8 - v) + g1 * (-.6) + g2 * 1.3 +
    stats::rnorm(N * T, sd = .4) + rep(stats::rnorm(N), each = T)
  df <- data.frame(y = y, x1 = x1, x2 = x2, cc = cc,
                   w1 = w1, w2 = w2, g1 = g1, g2 = g2, i = i, t = t)
  J <- 2 + 3 + 1

  for (ls in c(0, 2.5)) {
    est <- fuse_time(y ~ x1 + x2 + cc + w1 + w2 + g1 + g2 - 1, data = df,
                     index = c("i", "t"), lambda = 4, d = 3, M = 2, lambda_smooth = ls,
                     const_coef = c("cc", "g1", "g2"),
                     global_coef = c("w1", "w2", "g1", "g2"),
                     verbose = FALSE, parallel = FALSE)
    expect_equal(dim(est$coefficients$tv_global), c(T, 2L))
    expect_equal(colnames(est$coefficients$tv_global), c("w1", "w2"))
    expect_equal(dimnames(est$coefficients$const_global), list("Global", c("g1", "g2")))
    # the constants must land near their true values, not near a spline coefficient
    expect_equal(unname(est$coefficients$const_global[1, 1]), -0.6, tolerance = 0.1)
    expect_equal(unname(est$coefficients$const_global[1, 2]), 1.3, tolerance = 0.1)

    B <- ref_basis(T, 3, 2)
    Zt <- ref_demean(cbind(ref_Z(cbind(x1, x2), B, t), cc), i)
    Qt <- ref_demean(cbind(ref_Z(cbind(w1, w2), B, t), g1, g2), i)
    Om <- PAGFL:::osullivan_penalty(d = 3, M = 2)
    P <- if (ls > 0) PAGFL:::assemble_penalty_mat(Om, ls, 2, 1) else matrix(0, ncol(Zt), ncol(Zt))
    PQ <- if (ls > 0) PAGFL:::assemble_penalty_mat(Om, ls, 2, 2) else matrix(0, ncol(Qt), ncol(Qt))
    ref <- ref_joint(ref_demean(y, i), Zt, Qt, i, est$groups$groups, P, PQ, "post")
    expect_equal(unname(est$coefficients$tv_global),
                 unname(B %*% matrix(ref$theta[seq_len(2 * J)], nrow = J)), tolerance = 1e-8)
    expect_equal(unname(c(est$coefficients$const_global)),
                 unname(ref$theta[2 * J + seq_len(2)]), tolerance = 1e-8)
  }
})

test_that("an empty grouped-constant block is handled", {
  skip_on_cran()
  # The four-way split manufactures character(0) for the grouped-constant names whenever
  # every const_coef name is also global. character(0) is not NULL, so a naming guard
  # written as is.null() fires on an absent block.
  df <- ref_data(8, 40)
  est <- fuse_time(y ~ x + w + g - 1, data = df, index = c("i", "t"), lambda = 5,
                   d = 3, M = 2, const_coef = "g", global_coef = c("w", "g"),
                   verbose = FALSE, parallel = FALSE)
  expect_null(est$coefficients$const)
  expect_equal(dim(est$coefficients$tv_global), c(40L, 1L))
  expect_equal(dimnames(est$coefficients$const_global), list("Global", "g"))
  expect_equal(unname(est$coefficients$const_global[1, 1]), -0.6, tolerance = 0.15)
  # coef() must still bind the global columns onto a design with no grouped constants
  expect_equal(dimnames(coef(est))[[2]], c("x", "w", "g"))
  # and an explicitly empty const_coef must behave like NULL
  expect_no_error(fuse_time(y ~ x + w + g - 1, data = df, index = c("i", "t"), lambda = 5,
                            d = 3, M = 2, const_coef = character(0), global_coef = "w",
                            verbose = FALSE, parallel = FALSE))
})

test_that("the S3 methods render the global block", {
  skip_on_cran()
  df <- ref_data(6, 30)
  est <- ref_fit(df, ls = 2.5, parallel = FALSE)
  # print.summary gains a "Global constant coefficients:" block, guarded so that a model
  # without global coefficients prints exactly as before
  expect_snapshot_output(summary(est))
  out <- utils::capture.output(print(summary(ref_fit(df, ls = 2.5, parallel = FALSE))))
  expect_true(any(grepl("Global constant coefficients", out, fixed = TRUE)))
  e0 <- fuse_time(y ~ x + cc - 1, data = df, index = c("i", "t"), lambda = 4, d = 3, M = 2,
                  lambda_smooth = 2.5, const_coef = "cc", verbose = FALSE, parallel = FALSE)
  out0 <- utils::capture.output(print(summary(e0)))
  expect_false(any(grepl("Global", out0, fixed = TRUE)))
})

test_that("edf_global uses M squared, not M", {
  skip_on_cran()
  # The gap between the M^2 form and the single-M form is
  #   tr(Sbar^+ sum_k Gbar_k' Dbar_k^+ P Dbar_k^+ Gbar_k),
  # which SHRINKS as lambda_smooth grows because Dbar_k^+ -> 0 (measured: 1.9e-1 at
  # lambda_smooth = 0.02, 2.3e-5 at 200). A test pinned at a large lambda_smooth has
  # almost no power against the single-M bug, so discriminate at a SMALL positive value.
  ls <- 0.05
  N <- 6
  df <- ref_data(N, 30)
  est <- ref_fit(df, ls, parallel = FALSE)
  bl <- ref_blocks(df, ls = ls)
  gh <- est$groups$groups
  K <- est$groups$n_groups
  rows <- lapply(seq_len(N), function(k) which(df$i == k))
  Zg <- lapply(seq_len(K), function(k)
    do.call(rbind, lapply(rows[gh == k], function(r) bl$Zt[r, , drop = FALSE])))
  ord <- unlist(lapply(seq_len(K), function(k) unlist(rows[gh == k])))
  Zbar <- ref_blkdiag(Zg)
  Qs <- bl$Qt[ord, , drop = FALSE]
  H <- Zbar %*% ref_pinv(crossprod(Zbar) + kronecker(diag(K), bl$P)) %*% t(Zbar)
  Mm <- diag(nrow(H)) - H
  Sbar <- t(Qs) %*% Mm %*% Qs + bl$P_Q
  edf_M2 <- sum(diag(ref_pinv(Sbar) %*% (t(Qs) %*% Mm %*% Mm %*% Qs)))
  edf_M1 <- sum(diag(ref_pinv(Sbar) %*% (t(Qs) %*% Mm %*% Qs)))
  expect_equal(est$edf_global, edf_M2, tolerance = 1e-7)
  expect_gt(abs(edf_M1 - edf_M2), 1e-3)   # the wrong form is genuinely distinguishable here
})

test_that("identification does not depend on the units a regressor is measured in", {
  skip_on_cran()
  # Thresholds referenced to an aggregate scale over all global columns let the LARGEST
  # column decide: a healthy block gets rejected when another column carries more
  # variance, and an absorbed direction slips through when it carries less.
  build <- function(w2fun, s, N = 8, T = 40, seed = 3) {
    set.seed(seed)
    i <- rep(1:N, each = T); t <- rep(1:T, N); v <- (t - 1) / (T - 1)
    x1 <- stats::rnorm(N * T)
    w1 <- 0.7 * x1 + stats::rnorm(N * T, sd = .5)
    w2 <- s * w2fun(x1, i, N, T)
    y <- x1 * sin(2 * pi * v) + w1 * cos(pi * v) + stats::rnorm(N * T, sd = .3) +
      rep(stats::rnorm(N), each = T)
    data.frame(y = y, x1 = x1, w1 = w1, w2 = w2, i = i, t = t)
  }
  run <- function(df) fuse_time(y ~ x1 + w1 + w2 - 1, data = df, index = c("i", "t"),
                                lambda = 4, d = 3, M = 2, global_coef = c("w1", "w2"),
                                verbose = FALSE, parallel = FALSE)
  indep <- function(x1, i, N, T) stats::rnorm(N * T)
  absorbed <- function(x1, i, N, T) seq(0.5, 3, length.out = N)[i] * x1

  # a genuinely identified block stays accepted however w2 is scaled
  for (s in c(1, 1e4, 1e6, 1e8)) expect_no_error(run(build(indep, s)))
  # and a unit-wise absorbed block stays rejected however small it is made
  for (s in c(1, 1e-6, 1e-8, 1e-12)) {
    expect_error(run(build(absorbed, s)), "not identified")
  }
  # the estimate itself tracks the rescaling, so acceptance is not vacuous. Exact
  # agreement is not expected: a 1e6 rescaling changes the conditioning of the solve,
  # so the two differ in the fourth digit.
  a <- run(build(indep, 1))$coefficients$tv_global[, 2]
  b <- run(build(indep, 1e6))$coefficients$tv_global[, 2]
  expect_equal(max(abs(b)) * 1e6, max(abs(a)), tolerance = 1e-2)
})

test_that("unidentified and malformed global specifications are rejected", {
  skip_on_cran()
  df <- ref_data(6, 30)
  # every unit can absorb the global regressor with its own coefficient
  df_abs <- df
  df_abs$w <- seq(0.5, 3, length.out = 6)[df$i] * df$x
  expect_error(ref_fit(df_abs, 0, parallel = FALSE), "not identified")
  # a global time-constant regressor that is constant within units carries no information
  df_zero <- df
  df_zero$g <- as.numeric(df$i)
  expect_error(ref_fit(df_zero, 0, parallel = FALSE), "collinear")
  # degrees-of-freedom shortfall: p* = q* = 7 here, so each unit contributes only
  # max(T_i - 1 - p*, 0) = 1 and the panel total of 6 falls short of q* = 7
  expect_error(ref_fit(ref_data(6, 9), 0, parallel = FALSE), "degrees of freedom")
  # at least one grouped time-varying coefficient must survive
  expect_error(fuse_time(y ~ x + w - 1, data = df, index = c("i", "t"), lambda = 4,
                         global_coef = c("x", "w"), verbose = FALSE, parallel = FALSE))
  # malformed vectors
  expect_error(fuse_time(ref_fml, data = df, index = c("i", "t"), lambda = 4,
                         global_coef = 1, verbose = FALSE, parallel = FALSE), "character")
  expect_error(fuse_time(ref_fml, data = df, index = c("i", "t"), lambda = 4,
                         global_coef = c("w", "w"), verbose = FALSE, parallel = FALSE),
               "duplicated")
  expect_error(fuse_time(ref_fml, data = df, index = c("i", "t"), lambda = 4,
                         global_coef = "nope", verbose = FALSE, parallel = FALSE),
               "not part of the formula")
})


# =============================================================================
# global_coef for pagfl(), grouped_plm() and grouped_tv_plm()
#
# The static pair has no spline expansion and no curvature penalty, so ref_joint()
# above applies unchanged with Z = X~, P = 0 and P_Q = 0.
# =============================================================================

# A static panel with one grouped regressor, one further grouped regressor and one
# global regressor CORRELATED with the first. With G = 0 every trap is invisible,
# so the correlation is load bearing.
stat_data <- function(N, T, seed = 7, rho_xw = 0.7, a = NULL) {
  set.seed(seed)
  i <- rep(1:N, each = T)
  t <- rep(1:T, N)
  x <- stats::rnorm(N * T)
  v <- stats::rnorm(N * T)
  # `a` lets a caller make the Q-on-X covariance heterogeneous ACROSS units, which is
  # what the trap-1 control needs -- an i.i.d. fixture is covariance homogeneous and
  # would make the assertion vacuous
  mult <- if (is.null(a)) rep(1, N) else a
  w <- rho_xw * mult[i] * x + stats::rnorm(N * T, sd = .5)
  grp <- rep(1:2, length.out = N)
  y <- x * ifelse(grp[i] == 1, 1, -1.5) + v * .4 + w * 0.8 +
    stats::rnorm(N * T, sd = .3) + rep(stats::rnorm(N), each = T)
  list(df = data.frame(y = y, x = x, v = v, w = w, i = i, t = t), grp = grp)
}

stat_fml <- y ~ x + v + w - 1

# The demeaned design blocks the static backend sees
stat_blocks <- function(df) {
  list(
    Zt = ref_demean(cbind(x = df$x, v = df$v), df$i),
    Qt = ref_demean(cbind(w = df$w), df$i),
    yt = ref_demean(df$y, df$i),
    P = matrix(0, 2, 2), P_Q = matrix(0, 1, 1)
  )
}


test_that("global_coef = NULL leaves the static estimators untouched", {
  skip_on_cran()
  d <- stat_data(8, 30)
  df <- d$df
  a <- pagfl(y ~ x + v - 1, data = df, index = c("i", "t"), lambda = 2,
             verbose = FALSE, parallel = FALSE)
  b <- pagfl(y ~ x + v - 1, data = df, index = c("i", "t"), lambda = 2,
             global_coef = NULL, verbose = FALSE, parallel = FALSE)
  a$call <- b$call <- NULL
  expect_identical(a, b)
  expect_null(a$coefficients_global)
  a <- grouped_plm(y ~ x + v - 1, data = df, groups = d$grp, index = c("i", "t"),
                   verbose = FALSE)
  b <- grouped_plm(y ~ x + v - 1, data = df, groups = d$grp, index = c("i", "t"),
                   global_coef = NULL, verbose = FALSE)
  a$call <- b$call <- NULL
  expect_identical(a, b)
  expect_null(a$coefficients_global)
  # and the time-varying oracle
  e <- grouped_tv_plm(y ~ x + v - 1, data = df, groups = d$grp, index = c("i", "t"),
                      d = 3, M = 2, verbose = FALSE)
  expect_named(e$coefficients, c("tv", "const"))
  expect_null(e$edf_global)
})


test_that("static post-Lasso estimates match a dense bordered solve", {
  skip_on_cran()
  d <- stat_data(8, 30)
  df <- d$df
  bl <- stat_blocks(df)
  ref <- ref_joint(bl$yt, bl$Zt, bl$Qt, df$i, d$grp, bl$P, bl$P_Q, "post")

  est <- grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                     global_coef = "w", verbose = FALSE)
  expect_equal(c(est$coefficients_global), c(ref$theta), tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(t(est$coefficients), ref$xi, tolerance = 1e-8, ignore_attr = TRUE)

  # The gradient of the JOINT system must vanish in BOTH blocks. This is the airtight
  # discriminator: the once-projected shortcut fails the pi block by exactly the omitted
  # coupling, so it cannot pass by coincidence
  K <- max(d$grp)
  rows <- lapply(seq_len(8), function(i) which(df$i == i))
  Zg <- lapply(seq_len(K), function(k) do.call(rbind, lapply(rows[d$grp == k], function(r) bl$Zt[r, , drop = FALSE])))
  Qg <- lapply(seq_len(K), function(k) do.call(rbind, lapply(rows[d$grp == k], function(r) bl$Qt[r, , drop = FALSE])))
  yg <- unlist(lapply(seq_len(K), function(k) unlist(lapply(rows[d$grp == k], function(r) bl$yt[r]))))
  A <- cbind(ref_blkdiag(Zg), do.call(rbind, Qg))
  grad <- crossprod(A) %*% c(as.vector(ref$xi), ref$theta) - crossprod(A, yg)
  sc <- max(1, max(abs(crossprod(A, yg))))
  expect_lt(max(abs(grad[seq_len(K * ncol(bl$Zt))])) / sc, 1e-8)
  expect_lt(max(abs(grad[K * ncol(bl$Zt) + seq_len(ncol(bl$Qt))])) / sc, 1e-8)
})


test_that("the joint minimiser satisfies the first-order condition in theta", {
  skip_on_cran()
  # Deliberately ill conditioned: this is the ONLY check that detects a pinv/Cholesky
  # mismatch between thetaGlobal and getGroupwiseOLS on the same Gram
  d <- stat_data(8, 30)
  df <- d$df
  # sd = 1e-8 gives cond(Dbar_k) ~ 6e15. That is load bearing: arma::pinv only diverges
  # from ols_chol once it actually truncates a singular value, i.e. once cond > 1/eps.
  # At sd = 1e-4 (cond ~ 5e8) both legs agree and this test has NO power
  df$v <- df$x + stats::rnorm(nrow(df), sd = 1e-8)
  bl <- stat_blocks(df)
  est <- grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                     global_coef = "w", verbose = FALSE)
  # P_Q = 0 statically, so the FOC reduces to Q'resid = 0
  sc <- max(1, max(abs(crossprod(bl$Qt, bl$yt))))
  expect_lt(max(abs(crossprod(bl$Qt, est$residuals))) / sc, 1e-8)
})


test_that("the once-projected shortcut of Trap 1 differs from the joint solution", {
  skip_on_cran()
  # Heterogeneous Q-on-X covariance across units and a SHORT panel. With homogeneous
  # cross-moments the shortcut agrees in the plim and the assertion decays into noise
  N <- 6
  d <- stat_data(N, 8, seed = 3, a = seq(0.2, 2.5, length.out = N))
  df <- d$df
  bl <- stat_blocks(df)
  correct <- ref_joint(bl$yt, bl$Zt, bl$Qt, df$i, d$grp, bl$P, bl$P_Q, "post")
  # the forbidden shortcut: residualise once on the panel-wide projection, then run the
  # group-wise routine on the residualised data
  A <- ref_pinv(crossprod(bl$Qt))
  M <- diag(nrow(bl$Qt)) - bl$Qt %*% A %*% t(bl$Qt)
  yy <- M %*% bl$yt
  ZZ <- M %*% bl$Zt
  short <- vapply(seq_len(max(d$grp)), function(k) {
    r <- which(d$grp[df$i] == k)
    c(ref_pinv(crossprod(ZZ[r, , drop = FALSE])) %*% crossprod(ZZ[r, , drop = FALSE], yy[r]))
  }, numeric(ncol(bl$Zt)))
  expect_gt(max(abs(short - correct$xi)) / max(1, max(abs(correct$xi))), 1e-2)
  # and the package must agree with the JOINT solution, not the shortcut. Without these
  # two lines the block compares a reference against a reference and never touches the
  # code under test
  est <- grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                     global_coef = "w", verbose = FALSE)
  expect_equal(t(est$coefficients), correct$xi, tolerance = 1e-8, ignore_attr = TRUE)
  expect_gt(max(abs(t(est$coefficients) - t(short))), 1e-2)
})


test_that("one theta per group is a different estimator than the joint solve", {
  skip_on_cran()
  # Trap 4. NOTE the obvious guards do NOT work: the per-group variant satisfies BOTH
  # blocks of the joint normal equations by construction, because its own FOCs give
  # Q_k'r_k = 0 for each k and those sum to Q'r = 0. Discriminate on fit and on the
  # heterogeneity of the theta_k instead
  d <- stat_data(8, 30)
  df <- d$df
  bl <- stat_blocks(df)
  K <- max(d$grp)
  joint <- ref_joint(bl$yt, bl$Zt, bl$Qt, df$i, d$grp, bl$P, bl$P_Q, "post")

  per_group <- lapply(seq_len(K), function(k) {
    r <- which(d$grp[df$i] == k)
    A <- cbind(bl$Zt[r, , drop = FALSE], bl$Qt[r, , drop = FALSE])
    sol <- c(ref_pinv(crossprod(A)) %*% crossprod(A, bl$yt[r]))
    list(xi = sol[seq_len(ncol(bl$Zt))], theta = sol[ncol(bl$Zt) + seq_len(ncol(bl$Qt))], r = r, A = A)
  })
  thetas <- vapply(per_group, function(z) z$theta, numeric(ncol(bl$Qt)))
  # K distinct global vectors, where thetaGlobal produces exactly one
  expect_gt(max(abs(thetas - thetas[1])), 1e-6)
  # the larger model always fits strictly better; equality would mean the trap was not
  # actually implemented in this test
  ssq <- function(fit) sum(fit^2)
  res_joint <- bl$yt - (vapply(seq_along(df$i), function(r) {
    bl$Zt[r, , drop = FALSE] %*% joint$xi[, d$grp[df$i[r]]] + bl$Qt[r, , drop = FALSE] %*% joint$theta
  }, numeric(1)))
  res_pg <- bl$yt
  for (z in per_group) res_pg[z$r] <- bl$yt[z$r] - c(z$A %*% c(z$xi, z$theta))
  expect_lt(ssq(res_pg), ssq(res_joint))
  # and the package must reproduce the JOINT solution, not the per-group one
  est <- grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                     global_coef = "w", verbose = FALSE)
  expect_equal(c(est$coefficients_global), c(joint$theta), tolerance = 1e-8, ignore_attr = TRUE)
})


test_that("the static IC keeps the level form, not the log form", {
  skip_on_cran()
  # Trap 6. ICGlobal defaults to log(msr) + penalty for fuse_time; pagfl and grouped_plm
  # use msr + penalty. Getting it wrong changes lambda_hat and K_hat with no error and no
  # NaN, so pin the IC against a hand-rolled level-form value
  d <- stat_data(8, 30)
  df <- d$df
  est <- grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                     global_coef = "w", verbose = FALSE)
  rho <- .07 * log(nrow(df)) / sqrt(nrow(df))
  # p * K + q, the global block charged ONCE and never per group
  expect_equal(est$IC$IC, est$IC$msr + rho * (2 * 2 + 1), tolerance = 1e-6)
  expect_gt(abs(est$IC$IC - (log(est$IC$msr) + rho * (2 * 2 + 1))), 1e-3)
})


test_that("the oracle routines reproduce the post-Lasso stage of the penalized ones", {
  skip_on_cran()
  # The sharpest available cross-check, and it exercises the group-wise guardrail
  d <- stat_data(8, 30)
  df <- d$df
  pf <- pagfl(stat_fml, data = df, index = c("i", "t"), lambda = 2, global_coef = "w",
              verbose = FALSE, parallel = FALSE)
  gp <- grouped_plm(stat_fml, data = df, groups = pf$groups$groups, index = c("i", "t"),
                    global_coef = "w", verbose = FALSE)
  expect_equal(gp$coefficients, pf$coefficients, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(gp$coefficients_global, pf$coefficients_global, tolerance = 1e-10, ignore_attr = TRUE)
})


test_that("a single group reproduces plain least squares with global columns", {
  skip_on_cran()
  d <- stat_data(8, 30)
  df <- d$df
  bl <- stat_blocks(df)
  est <- grouped_plm(stat_fml, data = df, groups = rep(1, 8), index = c("i", "t"),
                     global_coef = "w", verbose = FALSE)
  ref <- stats::lm.fit(cbind(bl$Zt, bl$Qt), bl$yt)$coefficients
  expect_equal(c(est$coefficients), unname(ref[1:2]), tolerance = 1e-8)
  expect_equal(c(est$coefficients_global), unname(ref[3]), tolerance = 1e-8)
})


test_that("theta_hat recovers a known coefficient value as T grows", {
  skip_on_cran()
  err <- vapply(c(20, 120), function(T) {
    d <- stat_data(10, T, seed = 5)
    est <- grouped_plm(stat_fml, data = d$df, groups = d$grp, index = c("i", "t"),
                       global_coef = "w", verbose = FALSE)
    abs(c(est$coefficients_global) - 0.8)
  }, numeric(1))
  expect_lt(err[2], err[1])
  expect_lt(err[2], 0.05)
})


test_that("the serial and parallel paths agree with a global block", {
  skip_on_cran()
  d <- stat_data(8, 30)
  a <- pagfl(stat_fml, data = d$df, index = c("i", "t"), lambda = 2, global_coef = "w",
             verbose = FALSE, parallel = FALSE)
  b <- pagfl(stat_fml, data = d$df, index = c("i", "t"), lambda = 2, global_coef = "w",
             verbose = FALSE, parallel = TRUE)
  expect_equal(a$coefficients_global, b$coefficients_global)
  expect_equal(a$coefficients, b$coefficients)
  # the outer-parallel branch fires only for a grid of more than two values
  cser <- pagfl(stat_fml, data = d$df, index = c("i", "t"), lambda = c(1, 2, 8),
                global_coef = "w", verbose = FALSE, parallel = FALSE)
  cpar <- pagfl(stat_fml, data = d$df, index = c("i", "t"), lambda = c(1, 2, 8),
                global_coef = "w", verbose = FALSE, parallel = TRUE)
  expect_equal(cser$coefficients_global, cpar$coefficients_global)
  expect_equal(cser$IC$lambda, cpar$IC$lambda)
})


test_that("the split-panel jackknife corrects both blocks jointly", {
  skip_on_cran()
  # The global regressor must be PREDETERMINED for this to bite: with a strictly exogenous
  # white-noise global, theta_full has no O(1/T) bias and a frozen-theta variant would be
  # numerically fine, making the assertion vacuous
  set.seed(4)
  N <- 10; T <- 24
  i <- rep(1:N, each = T)
  grp <- rep(1:2, length.out = N)
  y <- x <- w <- numeric(N * T)
  for (u in seq_len(N)) {
    r <- which(i == u)
    yl <- 0
    mu <- stats::rnorm(1)
    for (s in seq_along(r)) {
      x[r[s]] <- stats::rnorm(1)
      w[r[s]] <- yl # predetermined: last period's outcome
      y[r[s]] <- mu + x[r[s]] * ifelse(grp[u] == 1, 1, -1) + 0.5 * w[r[s]] + stats::rnorm(1, sd = .5)
      yl <- y[r[s]]
    }
  }
  df <- data.frame(y = y, x = x, w = w, i = i, t = rep(1:T, N))
  plain <- grouped_plm(y ~ x + w - 1, data = df, groups = grp, index = c("i", "t"),
                       global_coef = "w", verbose = FALSE)
  corr <- grouped_plm(y ~ x + w - 1, data = df, groups = grp, index = c("i", "t"),
                      global_coef = "w", bias_correc = TRUE, verbose = FALSE)
  expect_true(corr$args$bias_correc)
  # both blocks must move
  expect_gt(abs(c(corr$coefficients_global) - c(plain$coefficients_global)), 1e-6)
  expect_gt(max(abs(corr$coefficients - plain$coefficients)), 1e-6)

  # 2*full - mean(halves) applied to BOTH blocks, with each half re-solved JOINTLY.
  # T is even here, so the halves are t in 1..12 and t in 13..24. A single-draw
  # comparison against the truth would only measure noise; this identity is exact
  half <- function(keep) {
    grouped_plm(y ~ x + w - 1, data = df[keep, ], groups = grp, index = c("i", "t"),
                global_coef = "w", verbose = FALSE)
  }
  h1 <- half(df$t <= T / 2)
  h2 <- half(df$t > T / 2)
  expect_equal(c(corr$coefficients_global),
               2 * c(plain$coefficients_global) - mean(c(h1$coefficients_global, h2$coefficients_global)),
               tolerance = 1e-8)
  expect_equal(corr$coefficients,
               2 * plain$coefficients - (h1$coefficients + h2$coefficients) / 2,
               tolerance = 1e-8, ignore_attr = TRUE)

  # Trap 7b: freezing theta at its full-panel value is NOT the jackknife of this
  # estimator. Build that variant explicitly -- half-panel alphas from a group-wise OLS on
  # y~ - Q~ theta_full -- and assert it differs. The theta channel does not scale with the
  # half-panel length, so the jackknife weights pass it through intact instead of
  # differencing it away, and theta itself would keep its full O(1/T) bias
  theta_full <- c(plain$coefficients_global)
  alpha_frozen <- function(keep) {
    sub <- df[keep, ]
    yt <- ref_demean(sub$y, sub$i)
    Zt <- ref_demean(cbind(sub$x), sub$i)
    Qt <- ref_demean(cbind(sub$w), sub$i)
    adj <- yt - Qt %*% theta_full
    res <- vapply(seq_len(max(grp)), function(k) {
      r <- which(grp[sub$i] == k)
      c(ref_pinv(crossprod(Zt[r, , drop = FALSE])) %*% crossprod(Zt[r, , drop = FALSE], adj[r]))
    }, numeric(ncol(Zt)))
    # vapply gives p x K; a single grouped regressor would collapse it to a vector
    matrix(res, nrow = max(grp), ncol = ncol(Zt), byrow = TRUE)
  }
  frozen_jk <- 2 * plain$coefficients -
    (alpha_frozen(df$t <= T / 2) + alpha_frozen(df$t > T / 2)) / 2
  expect_gt(max(abs(frozen_jk - corr$coefficients)), 1e-6)
  # and the frozen variant leaves theta entirely uncorrected, which the joint one does not
  expect_gt(abs(c(corr$coefficients_global) - theta_full), 1e-6)
})


test_that("an unidentifiable half panel skips the jackknife instead of returning garbage", {
  skip_on_cran()
  # w varies over the first half and is within-unit constant over the second. pinv would
  # silently return theta_2 = 0 as the min-norm solution and the correction would be junk
  d <- stat_data(8, 30, seed = 9)
  df <- d$df
  second <- df$t > 15
  df$w[second] <- as.numeric(df$i[second])
  expect_warning(
    est <- grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                       global_coef = "w", bias_correc = TRUE, verbose = TRUE),
    "jackknife was skipped"
  )
  # the object must NOT claim a correction it did not apply, and a skip must leave the
  # fit exactly where the uncorrected one is rather than perturbing it
  expect_false(est$args$bias_correc)
  plain <- grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                       global_coef = "w", verbose = FALSE)
  expect_equal(est$coefficients, plain$coefficients)
  expect_equal(est$coefficients_global, plain$coefficients_global)
  # the warning is NOT gated on `verbose`: a scripted caller passing verbose = FALSE is
  # exactly the one who would not notice a silently dropped correction
  expect_warning(
    grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                global_coef = "w", bias_correc = TRUE, verbose = FALSE),
    "jackknife was skipped"
  )
})


test_that("a half panel that is merely weak, not singular, is also skipped", {
  skip_on_cran()
  # A rank test alone is knife-edge. Here the second half retains full rank but only a
  # fraction s of its variation; before the information-loss test these returned
  # theta = -38, -3754, -375321 and -37532077 with no error, no NaN and no warning
  for (sc in c(1e-2, 1e-4, 1e-6)) {
    d <- stat_data(8, 30, seed = 9)
    df <- d$df
    second <- df$t > 15
    df$w[second] <- as.numeric(df$i[second]) + sc * df$w[second]
    est <- suppressWarnings(
      grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                  global_coef = "w", bias_correc = TRUE, verbose = FALSE))
    expect_false(est$args$bias_correc)
    expect_lt(abs(c(est$coefficients_global)), 10)
  }
})


test_that("the jackknife feasibility gate uses the estimator's own partition", {
  skip_on_cran()
  # w_it = a_i x_it with a_i varying WITHIN group: every unit could absorb the global with
  # its own coefficient, but a known grouping with K < N constrains them equal, so theta is
  # identified and the correction must be kept. A unit-wise gate would drop it
  N <- 8
  d <- stat_data(N, 30, seed = 2)
  df <- d$df
  df$w <- seq(0.4, 2.6, length.out = N)[df$i] * df$x
  expect_no_warning(
    est <- grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                       global_coef = "w", bias_correc = TRUE, verbose = FALSE))
  expect_true(est$args$bias_correc)
  # and a short panel, where the unit-wise surplus is 0 but the group-wise one is ample
  d6 <- stat_data(8, 6, seed = 3)
  expect_no_warning(
    est6 <- grouped_plm(stat_fml, data = d6$df, groups = d6$grp, index = c("i", "t"),
                        global_coef = "w", bias_correc = TRUE, verbose = FALSE))
  expect_true(est6$args$bias_correc)
})


test_that("pagfl applies the joint jackknife, on an odd-T panel and in parallel", {
  skip_on_cran()
  # The pagfl path is the harder one: spjCorrecGlobal runs from inside the lambda worker,
  # on shared X / y references, with a lambda-dependent grouping. T = 25 is odd, so the
  # even-T truncation and the row re-blocking are exercised too
  d <- stat_data(10, 25, seed = 13)
  df <- d$df
  pf <- pagfl(stat_fml, data = df, index = c("i", "t"), lambda = 2, global_coef = "w",
              bias_correc = TRUE, verbose = FALSE, parallel = FALSE)
  expect_true(pf$args$bias_correc)
  g <- pf$groups$groups
  plain <- grouped_plm(stat_fml, data = df, groups = g, index = c("i", "t"),
                       global_coef = "w", verbose = FALSE)
  # the last period of an odd-T unit is used by neither half
  h <- function(keep) grouped_plm(stat_fml, data = df[keep, ], groups = g,
                                  index = c("i", "t"), global_coef = "w", verbose = FALSE)
  h1 <- h(df$t <= 12)
  h2 <- h(df$t > 12 & df$t <= 24)
  expect_equal(c(pf$coefficients_global),
               2 * c(plain$coefficients_global) -
                 mean(c(h1$coefficients_global, h2$coefficients_global)),
               tolerance = 1e-8)
  expect_equal(pf$coefficients,
               2 * plain$coefficients - (h1$coefficients + h2$coefficients) / 2,
               tolerance = 1e-8, ignore_attr = TRUE)
  # the outer-parallel branch must agree exactly
  ser <- pagfl(stat_fml, data = df, index = c("i", "t"), lambda = c(1, 3, 8),
               global_coef = "w", bias_correc = TRUE, verbose = FALSE, parallel = FALSE)
  par <- pagfl(stat_fml, data = df, index = c("i", "t"), lambda = c(1, 3, 8),
               global_coef = "w", bias_correc = TRUE, verbose = FALSE, parallel = TRUE)
  expect_equal(ser$coefficients_global, par$coefficients_global)
  expect_equal(ser$IC$lambda, par$IC$lambda)
})


test_that("the profiled ADMM recovers the grouping the global block implies", {
  skip_on_cran()
  # End-to-end pin on the static Schur correction and prelimGlobal, neither of which the
  # post-Lasso reference test can reach: a corrupted ADMM yields a different grouping, and
  # grouped_plm is then handed THAT grouping, so the two would still agree
  set.seed(21)
  N <- 12; T <- 20
  i <- rep(1:N, each = T)
  grp <- rep(1:2, each = N / 2)
  x <- stats::rnorm(N * T)
  # heterogeneous Q-on-X covariance, which is what makes the coupling bite
  w <- seq(0.2, 2.0, length.out = N)[i] * x + stats::rnorm(N * T, sd = .4)
  y <- x * ifelse(grp[i] == 1, 2, -2) + w * 0.8 + stats::rnorm(N * T, sd = .3) +
    rep(stats::rnorm(N), each = T)
  df <- data.frame(y = y, x = x, w = w, i = i, t = rep(1:T, N))
  pf <- pagfl(y ~ x + w - 1, data = df, index = c("i", "t"), lambda = 5,
              global_coef = "w", verbose = FALSE, parallel = FALSE)
  expect_equal(pf$groups$n_groups, 2)
  expect_equal(as.integer(factor(pf$groups$groups)), grp, ignore_attr = TRUE)
})


test_that("static identification does not depend on the units a regressor is measured in", {
  skip_on_cran()
  N <- 8
  d <- stat_data(N, 30, seed = 2)
  build <- function(absorbed, sc) {
    df <- d$df
    df$w <- if (absorbed) seq(0.5, 3, length.out = N)[df$i] * df$x else df$w
    df$w <- sc * df$w
    df
  }
  # a healthy block stays accepted however large the column is
  for (sc in c(1, 1e4, 1e6, 1e8)) {
    expect_no_error(pagfl(stat_fml, data = build(FALSE, sc), index = c("i", "t"),
                          lambda = 2, global_coef = "w", verbose = FALSE, parallel = FALSE))
  }
  # and an absorbed one stays rejected however small it is
  for (sc in c(1, 1e-6, 1e-8, 1e-12)) {
    expect_error(pagfl(stat_fml, data = build(TRUE, sc), index = c("i", "t"),
                       lambda = 2, global_coef = "w", verbose = FALSE, parallel = FALSE),
                 "not identified")
  }
})


test_that("the group-wise guardrail accepts what the unit-wise one must reject", {
  skip_on_cran()
  # w_it = a_i x_it: every UNIT can absorb the global with its own coefficient, so the
  # unit-wise condition fails. Under a known grouping with K < N those coefficients are
  # constrained equal within group, so theta IS identified. The a_i must vary WITHIN
  # group -- group-constant a_i reproduces the failure group-wise too
  N <- 8
  d <- stat_data(N, 30, seed = 2)
  df <- d$df
  a <- seq(0.4, 2.6, length.out = N)
  df$w <- a[df$i] * df$x
  expect_error(pagfl(stat_fml, data = df, index = c("i", "t"), lambda = 2,
                     global_coef = "w", verbose = FALSE, parallel = FALSE), "not identified")
  expect_no_error(grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                              global_coef = "w", verbose = FALSE))
  # a_i constant WITHIN group: now even the group-wise design cannot identify theta
  df$w <- c(0.5, 2.0)[d$grp[df$i]] * df$x
  expect_error(grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                           global_coef = "w", verbose = FALSE), "not identified")
})


test_that("malformed and unsupported static global specifications are rejected", {
  skip_on_cran()
  d <- stat_data(8, 30)
  df <- d$df
  # PGMM is out of scope: the global block concentrates over a least squares Gram
  expect_error(pagfl(stat_fml, data = df, index = c("i", "t"), lambda = 2, method = "PGMM",
                     Z = as.matrix(df[, c("x", "v", "w")]), global_coef = "w", verbose = FALSE),
               "PLS")
  expect_error(grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                           method = "PGMM", Z = as.matrix(df[, c("x", "v", "w")]),
                           global_coef = "w", verbose = FALSE), "PLS")
  # at least one regressor must keep a group-specific coefficient
  expect_error(pagfl(y ~ x + w - 1, data = df, index = c("i", "t"), lambda = 2,
                     global_coef = c("x", "w"), verbose = FALSE), "group-specific")
  # exactly collinear globals: statically there is no shape/level split, so this is an
  # error rather than a benign direction
  df$w2 <- df$w
  expect_error(grouped_plm(y ~ x + v + w + w2 - 1, data = df, groups = d$grp,
                           index = c("i", "t"), global_coef = c("w", "w2"), verbose = FALSE),
               "collinear")
  # name hygiene
  expect_error(pagfl(stat_fml, data = df, index = c("i", "t"), lambda = 2,
                     global_coef = "nope", verbose = FALSE), "not part of the formula")
  expect_error(pagfl(stat_fml, data = df, index = c("i", "t"), lambda = 2,
                     global_coef = c("w", "w"), verbose = FALSE), "duplicated")
  expect_error(grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                           global_coef = 1, verbose = FALSE), "character")
})


test_that("the static S3 methods render and size the global block", {
  skip_on_cran()
  d <- stat_data(8, 30)
  df <- d$df
  est <- grouped_plm(stat_fml, data = df, groups = d$grp, index = c("i", "t"),
                     global_coef = "w", verbose = FALSE)
  expect_equal(dim(est$coefficients), c(2L, 2L))
  expect_equal(dim(est$coefficients_global), c(1L, 1L))
  expect_equal(dimnames(est$coefficients_global), list("Global", "w"))
  cf <- coef(est)
  expect_equal(colnames(cf), c("x", "v", "w"))
  # the global column is identical for every unit
  expect_lt(diff(range(cf[, "w"])), 1e-12)
  # df.residual subtracts the global block once, not once per group
  expect_equal(df.residual(est), nrow(df) - 8 - 2 * 2 - 1)
  out <- capture.output(print(summary(est)))
  expect_true(any(grepl("Global coefficients", out, fixed = TRUE)))
  # and a model without globals prints exactly as before
  out0 <- capture.output(print(summary(
    grouped_plm(y ~ x + v - 1, data = df, groups = d$grp, index = c("i", "t"), verbose = FALSE)
  )))
  expect_false(any(grepl("Global", out0, fixed = TRUE)))
})


test_that("grouped_tv_plm reproduces the post-Lasso stage of fuse_time", {
  skip_on_cran()
  df <- ref_data(6, 30)
  for (ls in c(0, 2.5)) {
    ft <- ref_fit(df, ls, parallel = FALSE)
    og <- grouped_tv_plm(ref_fml, data = df, groups = ft$groups$groups, index = c("i", "t"),
                         d = 3, M = 2, lambda_smooth = ls,
                         const_coef = c("cc", "g"), global_coef = c("w", "g"), verbose = FALSE)
    expect_equal(og$coefficients$tv_global, ft$coefficients$tv_global, tolerance = 1e-10)
    expect_equal(og$coefficients$const_global, ft$coefficients$const_global, tolerance = 1e-10)
    expect_equal(og$coefficients$tv, ft$coefficients$tv, tolerance = 1e-10)
    expect_equal(og$coefficients$const, ft$coefficients$const, tolerance = 1e-10)
    if (ls > 0) expect_equal(og$edf_global, ft$edf_global, tolerance = 1e-8)
  }
})


test_that("grouped_tv_plm carries the global block in the documented shape", {
  skip_on_cran()
  df <- ref_data(6, 30)
  est <- grouped_tv_plm(ref_fml, data = df, groups = rep(1:2, 3), index = c("i", "t"),
                        d = 3, M = 2, lambda_smooth = 2.5,
                        const_coef = c("cc", "g"), global_coef = c("w", "g"), verbose = FALSE)
  expect_named(est$coefficients, c("tv", "const", "tv_global", "const_global"))
  expect_equal(dim(est$coefficients$tv_global), c(30L, 1L))
  expect_equal(dimnames(est$coefficients$const_global), list("Global", "g"))
  J <- 2 + 3 + 1
  expect_true(est$edf_global >= 0 && est$edf_global <= J + 1)
  expect_null(grouped_tv_plm(ref_fml, data = df, groups = rep(1:2, 3), index = c("i", "t"),
                             d = 3, M = 2, const_coef = c("cc", "g"),
                             global_coef = c("w", "g"), verbose = FALSE)$edf_global)
  cf <- coef(est)
  expect_equal(dimnames(cf)[[2]], c("x", "cc", "w", "g"))
  expect_equal(df.residual(est), nrow(df) - 6 - (J + 1) * 2 - (J + 1))
})


test_that("only e_b (x) 1_J null directions count as benign", {
  skip_on_cran()
  # A per-model flag ("some global tv regressor is present, so allow benign directions")
  # silently accepts genuine collinearity. Only a direction that is constant within one
  # time-varying block and zero on the time-constant tail is an unidentified LEVEL
  df <- ref_data(6, 30)
  grp <- rep(1:2, 3)
  fit <- function(d, fml, const, glob) {
    grouped_tv_plm(fml, data = d, groups = grp, index = c("i", "t"), d = 3, M = 2,
                   const_coef = const, global_coef = glob, verbose = FALSE)
  }
  # two collinear global TIME-VARYING regressors: the null space is J-dimensional and only
  # one of its directions has the benign shape, so the block is not identified
  d1 <- df
  d1$g2 <- 3 * d1$w
  expect_error(fit(d1, y ~ x + cc + w + g2 - 1, "cc", c("w", "g2")), "collinear")
  # collinear global TIME-CONSTANT regressors, alongside an unrelated global tv one. There
  # is no shape/level split in the constant block at all, so this must never be benign --
  # and it must not become benign merely because `w` is in the model
  d2 <- df
  d2$h1 <- stats::rnorm(nrow(df))
  d2$h2 <- 2 * d2$h1
  expect_error(fit(d2, y ~ x + w + h1 + h2 - 1, c("h1", "h2"), c("w", "h1", "h2")),
               "collinear")
  # the legitimate case must still pass: w2 differs from w by a unit-specific constant, so
  # only the LEVEL of one coefficient function is unidentified and the fixed effects absorb
  # it. The null direction here IS constant within its block
  d3 <- df
  d3$w2 <- d3$w + rep(stats::rnorm(6), each = 30)
  expect_no_error(fit(d3, y ~ x + cc + w + w2 - 1, "cc", c("w", "w2")))
  expect_no_error(fit(df, y ~ x + cc + w + g - 1, c("cc", "g"), c("w", "g")))
})


test_that("a fully global time-varying specification names global_coef in the error", {
  skip_on_cran()
  df <- ref_data(6, 30)
  # the generic "No explanatory variable is supplied" would be actively misleading here
  expect_error(fuse_time(y ~ x + w - 1, data = df, index = c("i", "t"), lambda = 4,
                         global_coef = c("x", "w"), verbose = FALSE, parallel = FALSE),
               "time-varying and group-specific")
  expect_error(grouped_tv_plm(y ~ x + w - 1, data = df, groups = rep(1:2, 3),
                              index = c("i", "t"), d = 3, M = 2,
                              global_coef = c("x", "w"), verbose = FALSE),
               "time-varying and group-specific")
})

test_that("global-only post-Lasso reuse agrees with an independent bordered solve", {
  skip_on_cran()
  tv <- ref_data(6, 30)
  fit_tv <- ref_fit(tv, ls = 2.5, lambda = 4, parallel = FALSE)
  bl_tv <- ref_blocks(tv, ls = 2.5)
  joint_tv <- ref_joint(bl_tv$yt, bl_tv$Zt, bl_tv$Qt, tv$i,
                        fit_tv$groups$groups, bl_tv$P, bl_tv$P_Q, "post")
  J <- ncol(bl_tv$B)
  expect_equal(unname(c(fit_tv$coefficients$tv_global[, 1])),
               c(bl_tv$B %*% joint_tv$theta[seq_len(J)]), tolerance = 1e-8)
  expect_equal(c(fit_tv$coefficients$const_global),
               joint_tv$theta[J + 1], tolerance = 1e-8)
  for (k in seq_len(fit_tv$groups$n_groups)) {
    expect_equal(unname(c(fit_tv$coefficients$tv[, 1, k])),
                 c(bl_tv$B %*% joint_tv$xi[seq_len(J), k]), tolerance = 1e-8)
  }

  for (noise_sd in c(0.5, 1e-3)) {
    st <- stat_data(8, 30)
    set.seed(28)
    st$df$v <- st$df$x + rnorm(nrow(st$df), sd = noise_sd)
    fit_st <- pagfl(stat_fml, data = st$df, index = c("i", "t"), lambda = 2,
                    global_coef = "w", verbose = FALSE, parallel = FALSE)
    bl_st <- stat_blocks(st$df)
    joint_st <- ref_joint(bl_st$yt, bl_st$Zt, bl_st$Qt, st$df$i,
                          fit_st$groups$groups, bl_st$P, bl_st$P_Q, "post")
    expect_equal(c(fit_st$coefficients_global), c(joint_st$theta), tolerance = 1e-8)
    expect_equal(t(fit_st$coefficients), joint_st$xi,
                 tolerance = 1e-8, ignore_attr = TRUE)
  }
})
