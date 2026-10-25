#' @name fuse_time
#' @param object An object of class \code{fusetime}.
#' @method summary fusetime
#' @export
summary.fusetime <- function(object, ...) {
  tmp <- object[c("call", "residuals", "coefficients", "groups", "IC", "convergence", "args", "model")]
  k_tv <- ncol(tmp$coefficients$tv) * (tmp$args$d + tmp$args$M + 1)
  k_const <- ifelse(is.null(ncol(tmp$coefficients$const)), 0, ncol(tmp$coefficients$const))
  # The global block is estimated once for the whole panel, so it is charged once
  k_global <- global_dim(tmp$coefficients, tmp$args$d, tmp$args$M)
  # The individual block holds one coefficient vector per unit, so it is charged N times
  N <- length(unique(object$args$labs$i))
  k <- k_tv + k_const + k_global + N * ind_dim(tmp$coefficients, tmp$args$d, tmp$args$M)
  i_index <- as.numeric(factor(object$args$labs$i))
  measures_vec <- fitMeasures(N = N, k = k, y = object$model[[1]], i_index = i_index, method = "PLS", msr = tmp$IC$msr)
  out <- c(tmp, r.df = round(measures_vec[1]), r.squared = measures_vec[2], adj.r.squared = measures_vec[3], r.se = measures_vec[4], msr = tmp$IC$msr)
  class(out) <- "summary.fusetime"
  return(out)
}

#' @name fuse_time
#' @param x An object of class \code{fusetime}.
#' @method formula fusetime
#' @export
formula.fusetime <- function(x, ...) {
  x$args$formula
}

#' @name fuse_time
#' @param object An object of class \code{fusetime}.
#' @method df.residual fusetime
#' @export
df.residual.fusetime <- function(object, ...) {
  M <- object$args$M + object$args$d + 1
  df_fe <- length(unique(object$args$labs$i))
  p <- max(ncol(object$coefficients$tv), 0)
  p_const <- max(ncol(object$coefficients$const), 0)
  # The global coefficients are common to all units, so they are subtracted once
  q_star <- global_dim(object$coefficients, object$args$d, object$args$M)
  # The individual coefficients are one set per unit, so they are subtracted N times
  q_ind <- ind_dim(object$coefficients, object$args$d, object$args$M)
  length(object$args$labs$t) - df_fe - (p * M + p_const) * object$groups$n_groups - q_star - df_fe * q_ind
}

# Size of the global block, q* = (M + d + 1) * p3 + p4. Zero when no global
# coefficients were declared, so every caller reduces to its previous behaviour.
global_dim <- function(coefs, d, M) {
  q <- 0
  if (!is.null(coefs$tv_global)) q <- q + ncol(coefs$tv_global) * (M + d + 1)
  if (!is.null(coefs$const_global)) q <- q + ncol(coefs$const_global)
  q
}

#' @name fuse_time
#' @param x An object of class \code{fusetime}.
#' @method print fusetime
#' @export
print.fusetime <- function(x, ...) {
  cat(paste("Groups:", x$groups$n_groups), "\n")
  cat("\nCall:\n")
  print(x$call)
}

#' @export
print.summary.fusetime <- function(x, ...) {
  cat("Call:\n")
  print(x$call)
  unique_i <- unique(x$args$labs$i)
  N <- length(unique_i)
  n_periods <- length(unique(x$args$labs$t))
  lab_mat <- cbind(i = x$args$labs$i, t = x$args$labs$t)
  min_max_t <- stats::quantile(sapply(unique_i, function(i) length(lab_mat[lab_mat[, 1] == i, 2])), probs = c(0, 1))
  if (min_max_t[1] == min_max_t[2]) {
    balanced <- "Balanced"
    t_range <- min_max_t[2]
  } else {
    balanced <- "Unbalanced"
    t_range <- paste0(min_max_t, collapse = "-")
  }
  cat(paste0("\n", balanced, " panel: N = ", N, ", T = ", t_range, ", obs = ", length(x$residuals), "\n\n"))
  cat("Convergence reached:\n")
  cat(x$convergence$convergence, paste0("(", x$convergence$iter, " iterations)\n"))
  cat("\nInformation criterion:\n")
  ic_vec <- c(IC = x$IC$IC, lambda = x$IC$lambda)
  print(round(ic_vec, 5))
  cat("\nResiduals:\n")
  resid_vec <- x$residuals
  quantile_vec <- round(stats::quantile(resid_vec, probs = c(0, .25, .5, .75, 1)), 5)
  names(quantile_vec) <- c("Min", "1Q", "Median", "3Q", "Max")
  print(quantile_vec)
  if (x$groups$n_groups > 1) {
    cat(paste0("\n", x$groups$n_groups), "groups:\n")
    print(x$groups$groups)
  } else {
    cat("\n1 group\n")
  }
  if (!is.null(x$coefficients$const)) {
    cat("\nConstant coefficients:\n ")
    print(round(x$coefficients$const, 5))
  }
  if (!is.null(x$coefficients$const_global)) {
    cat("\nGlobal constant coefficients:\n ")
    print(round(x$coefficients$const_global, 5))
  }
  # A pointer, not the block: tv_ind is T x q x N and const_ind is N x q, so printing
  # either would scale with the number of cross-sectional units
  q_ind <- ind_dim(x$coefficients, x$args$d, x$args$M)
  if (q_ind > 0) {
    n_i <- length(unique(x$args$labs$i))
    cat("\nIndividual coefficients:", n_i, "x", q_ind, "\n")
    cat("(see $coefficients$tv_ind / $coefficients$const_ind)\n")
  }
  cat("\nResidual standard error:", round(x$r.se, 5), "on", x$r.df, "degrees of freedom\n")
  cat("Mean squared error:", round(x$IC$msr, 5))
  cat("\nMultiple R-squared:", paste0(round(x$r.squared, 5), ","), "Adjusted R-squared:", round(x$adj.r.squared, 5), "\n")
  # Plot of the functional coefficient
  p <- dim(x$coefficients$tv)[2]
  var_names <- colnames(x$coefficients$tv)
  if (is.null(var_names)) var_names <- paste0("X", 1:p)
  n_periods <- dim(x$coefficients$tv)[1]
  group_names <- factor(as.numeric(gsub("Group\\s+", "", unlist(dimnames(x$coefficients$tv)[3]))))
  t_index <- rownames(x$coefficients$tv)
  suppressWarnings(t_index <- as.numeric(t_index))
  if (all(is.na(t_index))) t_index <- rep(1:n_periods, x$groups$n_groups * p)
  coef_df <- data.frame(
    coef = c(x$coefficients$tv),
    var_name = rep(rep(var_names, each = n_periods), x$groups$n_groups),
    index = t_index,
    Group = rep(group_names, each = p * n_periods)
  )
  legend_position <- ifelse(x$groups$n_groups <= 10, "bottom", "none")
  coef_plot <- gen_coef_plot_fusetime(coef_df, legend_position)
  print(coef_plot)
}

gen_coef_plot_fusetime <- function(coef_df, legend_position) {
  coef <- coef_df$coef
  index <- coef_df$index
  Group <- coef_df$Group
  var_name <- coef_df$var_name
  ggplot2::ggplot(coef_df, ggplot2::aes(x = index, y = coef)) +
    ggplot2::geom_line(ggplot2::aes(color = Group), na.rm = TRUE) +
    ggplot2::facet_grid(rows = ggplot2::vars(var_name), scales = "free") +
    ggplot2::xlab("") +
    ggplot2::ylab("") +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(colour = NA, fill = NA),
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(colour = "black"),
      axis.text = ggplot2::element_text(size = ggplot2::rel(1), colour = "black"),
      axis.ticks.length = ggplot2::unit(-6, "pt"),
      legend.position = legend_position,
      strip.background = ggplot2::element_rect(colour = NA, fill = NA),
      strip.text = ggplot2::element_text(face = "bold", size = ggplot2::rel(1)),
      legend.margin = ggplot2::margin(t = -25),
      legend.title = ggplot2::element_text(face = "italic", colour = "black", size = ggplot2::rel(1)),
      legend.text = ggplot2::element_text(size = ggplot2::rel(1), colour = "black")
    )
}



# Size of the individual block PER UNIT, (M + d + 1) * p5 + p6. Zero when no individual
# coefficients were declared, so every caller reduces to its previous behaviour. Charged N
# times wherever the global block is charged once: there is one psi_i per unit
ind_dim <- function(coefs, d, M) {
  q <- 0
  if (!is.null(coefs$tv_ind)) q <- q + dim(coefs$tv_ind)[2] * (M + d + 1)
  if (!is.null(coefs$const_ind)) q <- q + ncol(coefs$const_ind)
  q
}

# Append the individual coefficients to a per-individual coefficient array. Unlike the
# global block there is nothing to broadcast across units: unit i gets its own slice, and
# only const_ind broadcasts across time. Joined BY NAME along the third dimension -- a
# positional mismatch would attach unit j's curve to unit i silently
bind_ind <- function(out, coefs) {
  tvi <- coefs$tv_ind
  ci <- coefs$const_ind
  if (is.null(tvi) && is.null(ci)) return(out)
  n_t <- dim(out)[1]
  units <- dimnames(out)[[3]]
  add <- NULL
  nms <- NULL
  if (!is.null(tvi)) {
    idx <- match(units, dimnames(tvi)[[3]])
    if (anyNA(idx)) stop("Internal error: `tv_ind` cannot be matched to the cross-sectional units\n")
    add <- tvi[, , idx, drop = FALSE]
    nms <- dimnames(tvi)[[2]]
  }
  if (!is.null(ci)) {
    idx <- match(units, rownames(ci))
    if (anyNA(idx)) stop("Internal error: `const_ind` cannot be matched to the cross-sectional units\n")
    cm <- ci[idx, , drop = FALSE]
    const_block <- array(rep(c(t(cm)), each = n_t), dim = c(n_t, ncol(ci), length(units)))
    if (is.null(add)) {
      add <- const_block
    } else {
      tmp <- array(NA_real_, dim = c(n_t, dim(add)[2] + ncol(ci), length(units)))
      tmp[, seq_len(dim(add)[2]), ] <- add
      tmp[, dim(add)[2] + seq_len(ncol(ci)), ] <- const_block
      add <- tmp
    }
    nms <- c(nms, colnames(ci))
  }
  res <- array(NA_real_, dim = dim(out) + c(0, dim(add)[2], 0))
  res[, seq_len(dim(out)[2]), ] <- out
  res[, dim(out)[2] + seq_len(dim(add)[2]), ] <- add
  dimnames(res) <- list(dimnames(out)[[1]], c(dimnames(out)[[2]], nms), dimnames(out)[[3]])
  res
}

# Append the global coefficients to a per-individual coefficient array. They are common
# to every unit, so tv_global repeats across individuals, and const_global repeats across
# time as well -- the same broadcast the grouped constant coefficients already use.
bind_global <- function(out, coefs) {
  tvg <- coefs$tv_global
  cg <- coefs$const_global
  if (is.null(tvg) && is.null(cg)) return(out)
  n_t <- dim(out)[1]
  n_i <- dim(out)[3]
  add <- NULL
  nms <- NULL
  if (!is.null(tvg)) {
    add <- tvg
    nms <- colnames(tvg)
  }
  if (!is.null(cg)) {
    const_block <- matrix(rep(c(cg), each = n_t), nrow = n_t)
    add <- if (is.null(add)) const_block else cbind(add, const_block)
    nms <- c(nms, colnames(cg))
  }
  arr <- array(rep(c(add), times = n_i), dim = c(n_t, ncol(add), n_i))
  res <- array(NA_real_, dim = dim(out) + c(0, ncol(add), 0))
  res[, seq_len(dim(out)[2]), ] <- out
  res[, dim(out)[2] + seq_len(ncol(add)), ] <- arr
  dimnames(res) <- list(dimnames(out)[[1]], c(dimnames(out)[[2]], nms), dimnames(out)[[3]])
  res
}

#' @name fuse_time
#' @param object An object of class \code{fusetime}.
#' @method coef fusetime
#' @export
coef.fusetime <- function(object, ...) {
  tv <- object$coefficients$tv
  if (!is.null(object$coefficients$const)) {
    const <- object$coefficients$const
    tmp <- array(NA, dim = dim(tv) + c(0, ncol(const), 0))
    tmp[, 1:dim(tv)[2], ] <- tv
    const_array <- array(rep(c(t(const)), each = dim(tv)[1]), dim = c(dim(tv)[1], ncol(const), dim(tv)[3]))
    tmp[, (dim(tv)[2] + 1):(dim(tv)[2] + ncol(const)), ] <- const_array
    out <- tmp[, , object$groups$groups]
    dimnames(out) <- list(dimnames(tv)[[1]], c(dimnames(tv)[[2]], colnames(const)), names(object$groups$groups))
  } else {
    out <- tv[, , object$groups$groups]
    if (is.matrix(out)) out <- array(c(out), dim = c(nrow(out), 1, ncol(out)))
    dimnames(out) <- list(dimnames(tv)[[1]], dimnames(tv)[[2]], names(object$groups$groups))
  }
  # Global coefficients are identical for every unit, so they broadcast across the
  # third dimension the same way a time-constant coefficient broadcasts across time
  out <- bind_global(out, object$coefficients)
  # Individual coefficients are specific to each unit, so they slot into their own slice
  out <- bind_ind(out, object$coefficients)
  return(out)
}


#' @name fuse_time
#' @param object An object of class \code{fusetime}.
#' @method residuals fusetime
#' @export
residuals.fusetime <- function(object, ...) {
  resid_vec <- object$residuals
  i_index <- object$args$labs$i
  t_index <- object$args$labs$t
  resid_df <- data.frame(
    residuals = resid_vec,
    i_index = i_index,
    t_index = t_index
  )
  colnames(resid_df)[-1] <- object$args$labs$index
  return(resid_df)
}


#' @name fuse_time
#' @param object An object of class \code{fusetime}.
#' @method fitted fusetime
#' @export
fitted.fusetime <- function(object, ...) {
  fitted_vec <- object$fitted
  i_index <- object$args$labs$i
  t_index <- object$args$labs$t
  fitted_df <- data.frame(
    fit = fitted_vec,
    i_index = i_index,
    t_index = t_index
  )
  plot_df <- fitted_df
  colnames(fitted_df)[-1] <- object$args$labs$index
  # Plot the fit if feasible
  if (length(unique(i_index)) <= 20) {
    if (!is.numeric(t_index)) {
      suppressWarnings(t_index <- as.numeric(t_index))
      if (all(is.na(t_index))) t_index <- as.integer(factor(object$args$labs$t))
      plot_df$t_index <- t_index
    }
    plot_df$i_index <- as.character(plot_df$i_index)
    plot_df$y <- object$model[[1]]
    plot_df <- plot_df[order(plot_df$i_index), ]
    y_name <- colnames(object$model)[1]
    col_map <- c("red", "black")
    names(col_map) <- c("fit", y_name)
    fit_plot <- gen_fit_plot_fusetime(plot_df, y_name, col_map)
    print(fit_plot)
  }
  return(fitted_df)
}

gen_fit_plot_fusetime <- function(plot_df, y_name, col_map) {
  t_index <- plot_df$t_index
  y <- plot_df$y
  fit <- plot_df$fit
  ggplot2::ggplot(plot_df, ggplot2::aes(x = t_index)) +
    ggplot2::geom_line(ggplot2::aes(y = y, color = y_name)) +
    ggplot2::geom_line(ggplot2::aes(y = fit, color = "fit")) +
    ggplot2::facet_wrap(~i_index, scales = "free") +
    ggplot2::xlab("") +
    ggplot2::ylab(y_name) +
    ggplot2::scale_color_manual(values = col_map) +
    ggplot2::labs(colour = "") +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(colour = NA, fill = NA),
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(colour = "black"),
      axis.text = ggplot2::element_text(size = ggplot2::rel(1), colour = "black"),
      axis.ticks.length = ggplot2::unit(-6, "pt"),
      legend.position = "bottom",
      strip.background = ggplot2::element_rect(colour = NA, fill = NA),
      strip.text = ggplot2::element_text(face = "bold", size = ggplot2::rel(1)),
      legend.margin = ggplot2::margin(t = -25),
      legend.title = ggplot2::element_text(colour = "black", size = ggplot2::rel(1)),
      legend.text = ggplot2::element_text(size = ggplot2::rel(1), colour = "black")
    )
}
