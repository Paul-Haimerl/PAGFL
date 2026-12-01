test_that("pagfl inputs", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "pagfl_pls_sim.rds"))
  y <- sim$y
  X <- sim$X
  colnames(X) <- c("a", "b")
  data <- as.data.frame(cbind(y = c(y), X))
  # Wrong number of time periods
  expect_error(pagfl(y ~ ., data = data, n_periods = 151, lambda = 1, verbose = F))
  # No data
  expect_error(pagfl(y ~ ., n_periods = 151, lambda = 1, verbose = F))
  # Char matrix for y
  data_star <- as.data.frame(cbind(y = as.character(c(y)), X))
  expect_error(pagfl(y_star ~ ., data = data_star, n_periods = 150, lambda = 1, verbose = F))
  # Wrong index variables
  data$i <- as.character(rep(1:20, each = 150))
  data$t <- rep(1:150, 20)
  expect_error(pagfl(y ~ a + b, data = data, index = c("a", "t"), lambda = 1, verbose = F))
  expect_error(pagfl(y ~ i, data = data, index = c("i", "t"), lambda = 1, verbose = F))
  expect_error(pagfl(y ~ a + b, data = data, index = c("c", "t"), lambda = 1, verbose = F))
  expect_error(pagfl(y ~ a + b, data = data, index = c("i"), lambda = 1, verbose = F))
  # Index as y
  expect_error(pagfl(i ~ a + b, data = data, index = c("i", "t"), lambda = 1, verbose = F))
  # y as part of x
  expect_error(pagfl(y ~ y + b, data = data, index = c("i", "t"), lambda = 1, verbose = F))
  # Nonexistent regressor
  expect_error(pagfl(y ~ a + c, data = data, index = c("i", "t"), lambda = 1, verbose = F))
  # PGMM but no instruments
  expect_error(pagfl(y ~ a + b, data = data, index = c("i", "t"), method = "PGMM", lambda = 1, verbose = F))
  # To few instruments
  expect_error(pagfl(y ~ a + b, data = data, index = c("i", "t"), method = "PGMM", Z = as.matrix(X[, -1]), lambda = 1, verbose = F))
  # Plain PGMM
  expect_no_error(pagfl(y ~ a + b, data = data, index = c("i", "t"), method = "PGMM", lambda = 1, Z = X, verbose = F))
  # Plain PGMM and bias correction
  expect_no_error(pagfl(y ~ a + b, data = data, index = c("i", "t"), method = "PGMM", lambda = 1, Z = X, bias_correc = T, verbose = F))
  # No method
  expect_error(pagfl(y ~ a + b, data = data, index = c("i", "t"), method = "A", lambda = 1, verbose = F))
  # Incorrect argument
  expect_error(pagfl(y ~ a + b, data = data, index = c("i", "t"), kappa = -1, lambda = 1, verbose = F))
  expect_error(pagfl(y ~ a + b, data = data, index = c("i", "t"), rho = -1, lambda = 1, verbose = F))
  # No index or n_periods
  expect_error(pagfl(y ~ ., data = data, lambda = 1, verbose = F))
  # Both index and n_periods
  expect_warning(pagfl(y ~ ., data = data, index = c("i", "t"), n_periods = 150, lambda = 1, verbose = TRUE))
  # No dependent variable
  expect_error(pagfl(~., data = data, index = c("i", "t"), lambda = 1, verbose = F))
  # Large min_group_frac
  expect_warning(pagfl(y ~ ., data = data, index = c("i", "t"), lambda = 1, verbose = TRUE, min_group_frac = .5))
  # 0 ming_group_frac
  expect_no_error(pagfl(y ~ ., data = data, index = c("i", "t"), lambda = 1, verbose = F, min_group_frac = NULL))
  # Negative ming_group_frac
  expect_error(pagfl(y ~ ., data = data, index = c("i", "t"), lambda = 1, verbose = F, min_group_frac = -.5))
  # Force some trivial groups
  sim_smallNk <- readRDS(test_path("fixtures", "pagfl_pls_sim_smallNk.rds"))
  expect_no_error(pagfl(y ~ ., data = sim_smallNk$data, n_periods = 75, lambda = 2, min_group_frac = .3, verbose = F))
  # Intercept
  data_star_2 <- data
  data_star_2$c <- 1
  expect_error(pagfl(y ~ c, data = data_star_2, index = c("i", "t"), lambda = 1, verbose = F))
  # Force only one group
  expect_no_error(pagfl(y ~ ., data = data, index = c("i", "t"), lambda = 1e6, verbose = F))
})

test_that("Unbalanced panel pagfl", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "pagfl_pls_sim.rds"))
  y <- sim$y
  X <- sim$X
  data <- as.data.frame(cbind(y = c(y), X))
  data$i <- as.character(rep(1:20, each = 150))
  data$t <- rep(1:150, 20)
  set.seed(1)
  delete_index <- as.logical(rbinom(n = nrow(data), prob = 0.75, size = 1))
  data[delete_index, "y"] <- NA
  expect_no_error(pagfl(y ~ V2 + V3, data = data, index = c("i", "t"), lambda = 1, verbose = F))
  expect_error(pagfl(y ~ V2 + V3, data = data, n_periods = 150, lambda = 1, verbose = F))
})

test_that("grouped_plm inputs", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "pagfl_pls_sim.rds"))
  y <- sim$y
  data <- as.data.frame(cbind(y = c(y)))
  groups_0 <- sim$groups
  # Wrong number of time periods
  expect_error(grouped_plm(y ~ 1, data = data, groups = groups_0, n_periods = 151, verbose = F))
  # Wrong group vector
  groups_0_star <- c(groups_0, 1)
  expect_error(grouped_plm(y ~ 1, data = data, groups = groups_0_star, n_periods = 150, verbose = F))
})

test_that("fuse_time inputs", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim.rds"))
  y <- sim$y
  data <- as.data.frame(cbind(y = c(y)))
  data$i <- as.character(rep(1:20, each = 100))
  data$t <- rep(1:100, 20)
  # Wrong number of time periods
  expect_error(fuse_time(y ~ 1, data = data, n_periods = 101, lambda = 1, verbose = F))
  # Char matrix for y
  data_star <- data.frame(y = as.character(c(y)))
  expect_error(fuse_time(y ~ 1, data = data_star, n_periods = 100, lambda = 1, verbose = F))
  # Wrong index variables
  data$a <- stats::rnorm(length(y))
  expect_error(fuse_time(y ~ 1 + a, data = data, index = c("a", "t"), lambda = 1, verbose = F))
  expect_error(fuse_time(y ~ 1, data = data, index = c("c", "t"), lambda = 1, verbose = F))
  # Nonexistent regressor
  expect_error(fuse_time(y ~ 1 + b, data = data, index = c("i", "t"), lambda = 1, verbose = F))
  # Wrong argument
  expect_error(fuse_time(y ~ 1, data = data, index = c("i", "t"), lambda = 1, verbose = F, d = -1))
  # Const_coef not in data
  expect_error(fuse_time(y ~ 1, data = data, index = c("i", "t"), lambda = 1, verbose = F, const_coef = "a"))
  # Force only one group with const coef
  expect_no_error(fuse_time(y ~ 1 + a, data = data, index = c("i", "t"), lambda = 1e4, verbose = F, const_coef = "a"))
  # Global_coef not in the formula
  expect_error(fuse_time(y ~ 1, data = data, index = c("i", "t"), lambda = 1, verbose = F, global_coef = "a"),
               "not part of the formula")
  # No grouped time-varying coefficient left
  expect_error(fuse_time(y ~ 1 + a - 1, data = data, index = c("i", "t"), lambda = 1, verbose = F, global_coef = "a"))
  # Malformed global_coef
  expect_error(fuse_time(y ~ 1 + a, data = data, index = c("i", "t"), lambda = 1, verbose = F, global_coef = 1),
               "character")
  expect_error(fuse_time(y ~ 1 + a, data = data, index = c("i", "t"), lambda = 1, verbose = F, global_coef = NA_character_),
               "NA")
  expect_error(fuse_time(y ~ 1 + a, data = data, index = c("i", "t"), lambda = 1, verbose = F, global_coef = c("a", "a")),
               "duplicated")
  # Malformed const_coef is now rejected too, rather than indexing by position
  expect_error(fuse_time(y ~ 1 + a, data = data, index = c("i", "t"), lambda = 1, verbose = F, const_coef = 1),
               "character")
})

test_that("tv_grouped_plm inputs", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim.rds"))
  y <- sim$y
  data <- as.data.frame(cbind(y = c(y)))
  groups_0 <- sim$groups
  # Wrong number of time periods
  expect_error(tv_grouped_plm(y ~ 1, data = data, groups = groups_0, n_periods = 101, verbose = F))
  # Wrong group vector
  groups_0_star <- c(groups_0, 1)
  expect_error(tv_grouped_plm(y ~ 1, data = data, groups = groups_0_star, n_periods = 100, verbose = F))
})

test_that("grouped_tv_plm lambda_smooth inputs", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim.rds"))
  y <- sim$y
  data <- as.data.frame(cbind(y = c(y)))
  set.seed(1)
  data$a <- stats::rnorm(length(y))
  groups_0 <- sim$groups
  # Invalid lambda_smooth values
  expect_error(grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = -1, verbose = F), "lambda_smooth")
  expect_error(grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = "a", verbose = F), "lambda_smooth")
  expect_error(grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = c(1, 2), verbose = F), "lambda_smooth")
  expect_error(grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = Inf, verbose = F), "lambda_smooth")
  expect_error(grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = NA_real_, verbose = F), "lambda_smooth")
  # The curvature penalty requires d >= 2
  expect_error(
    grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = 1, d = 1, verbose = F),
    "d.*>= 2"
  )
  expect_no_error(grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = 1, d = 2, verbose = F))
  # d = 1 remains valid without the penalty
  expect_no_error(grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = 0, d = 1, verbose = F))
  # Invalid scale_smooth values
  for (s in list(NA, "yes", c(TRUE, TRUE))) {
    expect_error(grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = 1, scale_smooth = s, verbose = F), "scale_smooth")
  }
  # A mean square that overflows is rejected by name
  data$a <- data$a * 1e160
  expect_error(grouped_tv_plm(y ~ 1 + a, data = data, groups = groups_0, n_periods = 100, lambda_smooth = 1, scale_smooth = TRUE, verbose = F), "Mean square of a")
})

test_that("fuse_time lambda_smooth inputs", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim.rds"))
  y <- sim$y
  data <- as.data.frame(cbind(y = c(y)))
  set.seed(1)
  data$a <- stats::rnorm(length(y))
  # Invalid lambda_smooth values
  expect_error(fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = -1, verbose = F, parallel = F), "lambda_smooth")
  expect_error(fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = "a", verbose = F, parallel = F), "lambda_smooth")
  expect_error(fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = c(1, 2), verbose = F, parallel = F), "lambda_smooth")
  expect_error(fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = Inf, verbose = F, parallel = F), "lambda_smooth")
  expect_error(fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = NA_real_, verbose = F, parallel = F), "lambda_smooth")
  # The curvature penalty requires d >= 2
  expect_error(
    fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = 1, d = 1, verbose = F, parallel = F),
    "d.*>= 2"
  )
  expect_no_error(fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = 1, d = 2, verbose = F, parallel = F))
  # d = 1 remains valid without the penalty
  expect_no_error(fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = 0, d = 1, verbose = F, parallel = F))
  # Invalid scale_smooth values
  for (s in list(NA, "yes", c(TRUE, TRUE))) {
    expect_error(fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = 1, scale_smooth = s, verbose = F, parallel = F), "scale_smooth")
  }
  # A mean square that overflows is rejected by name
  data$a <- data$a * 1e160
  expect_error(fuse_time(y ~ 1 + a, data = data, n_periods = 100, lambda = 1, lambda_smooth = 1, scale_smooth = TRUE, verbose = F, parallel = F), "Mean square of a")
})


test_that("global_coef inputs", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "pagfl_pls_sim.rds"))
  X <- sim$X
  colnames(X) <- c("a", "b")
  data <- as.data.frame(cbind(y = c(sim$y), X))
  groups_0 <- sim$groups
  # Not part of the formula
  expect_error(pagfl(y ~ a + b, data = data, n_periods = 150, lambda = 1, verbose = F, global_coef = "zz"),
               "not part of the formula")
  expect_error(grouped_plm(y ~ a + b, data = data, groups = groups_0, n_periods = 150, verbose = F, global_coef = "zz"),
               "not part of the formula")
  # No grouped coefficient left
  expect_error(pagfl(y ~ a + b, data = data, n_periods = 150, lambda = 1, verbose = F, global_coef = c("a", "b")),
               "group-specific")
  # Malformed global_coef
  expect_error(pagfl(y ~ a + b, data = data, n_periods = 150, lambda = 1, verbose = F, global_coef = 1),
               "character")
  expect_error(pagfl(y ~ a + b, data = data, n_periods = 150, lambda = 1, verbose = F, global_coef = NA_character_),
               "NA")
  expect_error(pagfl(y ~ a + b, data = data, n_periods = 150, lambda = 1, verbose = F, global_coef = c("a", "a")),
               "duplicated")
  # PGMM is out of scope
  expect_error(pagfl(y ~ a + b, data = data, n_periods = 150, lambda = 1, verbose = F,
                     method = "PGMM", Z = X, global_coef = "a"), "PLS")
})


test_that("grouped_tv_plm global_coef inputs", {
  skip_on_cran()
  sim <- readRDS(test_path("fixtures", "fuse_time_sim.rds"))
  # this fixture is intercept-only, so add regressors the way the other tv blocks do
  data <- as.data.frame(cbind(y = c(sim$y)))
  data$a <- stats::rnorm(length(sim$y))
  data$b <- stats::rnorm(length(sim$y))
  groups_0 <- sim$groups
  expect_error(grouped_tv_plm(y ~ a + b, data = data, groups = groups_0, n_periods = 100,
                              verbose = F, global_coef = "zz"), "not part of the formula")
  # Nothing left that is both time-varying and group-specific
  expect_error(grouped_tv_plm(y ~ a + b - 1, data = data, groups = groups_0, n_periods = 100,
                              verbose = F, global_coef = c("a", "b")),
               "time-varying and group-specific")
  expect_error(grouped_tv_plm(y ~ a + b, data = data, groups = groups_0, n_periods = 100,
                              verbose = F, global_coef = c("a", "a")), "duplicated")
  # An NA group label used to reach the backend as an NA index and crash the session
  groups_na <- groups_0
  groups_na[1] <- NA
  expect_error(grouped_tv_plm(y ~ a + b, data = data, groups = groups_na, n_periods = 100,
                              verbose = F), "NA")
})

test_that("index takes precedence over n_periods for unbalanced panels", {
  set.seed(1)
  sim <- sim_DGP(N = 8, n_periods = 40, p = 2, n_groups = 2)
  data <- cbind(y = c(sim$y), sim$X, i = rep(1:8, each = 40), t = rep(1:40, 8))
  data[20, 1] <- NA
  data[60, 2] <- NA

  for (estimator in c("pagfl", "fuse_time", "grouped_plm", "grouped_tv_plm")) {
    args <- list(formula = y ~ ., data = data, index = c("i", "t"), verbose = FALSE, parallel = FALSE)
    if (estimator %in% c("pagfl", "fuse_time")) args$lambda <- 0.5
    if (estimator %in% c("grouped_plm", "grouped_tv_plm")) args$groups <- sim$groups
    if (estimator %in% c("fuse_time", "grouped_tv_plm")) args$M <- 1
    reference <- do.call(estimator, args)
    expect_equal(nrow(reference$model), nrow(data) - 2L)

    args$n_periods <- 40
    args$verbose <- TRUE
    expect_warning(with_n <- do.call(estimator, args),
                   "Both index variables and `n_periods` are supplied. `n_periods` is ignored")
    fields <- c("coefficients", "fitted", "model", "args", "IC", "groups")
    expect_equal(with_n[fields], reference[fields], info = estimator)

    args$n_periods <- 41
    args$verbose <- FALSE
    expect_no_warning(with_n <- do.call(estimator, args))
    expect_equal(with_n[fields], reference[fields], info = estimator)

    args$index <- NULL
    expect_error(do.call(estimator, args), "supply cross-sectional and temporal index variables")
    args$index <- c("missing", "t")
    expect_error(do.call(estimator, args), "is not part of `data`")
    args$index <- "i"
    expect_error(do.call(estimator, args), "two strings")
  }
})
