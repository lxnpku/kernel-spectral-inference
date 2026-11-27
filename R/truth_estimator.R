# Golub-Welsch Gauss-Legendre nodes and probability weights for U(lower, upper).
truth_gauss_rule <- function(q, lower, upper) {
  j <- seq_len(q - 1L)
  beta <- j / sqrt(4 * j^2 - 1)
  J <- matrix(0, nrow = q, ncol = q)
  J[cbind(j, j + 1L)] <- beta
  J[cbind(j + 1L, j)] <- beta
  eig <- eigen(J, symmetric = TRUE)
  list(
    nodes = (lower + upper) / 2 + (upper - lower) * eig$values / 2,
    weights = eig$vectors[1, ]^2
  )
}

# Deterministic quadrature nodes and probability weights for each latent law.
truth_grid <- function(model, params, q) {
  angle <- 2 * pi * (0:(q - 1L)) / q
  if (model == "Ellipse") {
    return(list(
      x = cbind(params$a * cos(angle), params$b * sin(angle)),
      weights = rep(1 / q, q)
    ))
  }
  if (model == "Torus") {
    uv <- expand.grid(u = angle, v = angle)
    denom <- sqrt((params$R1 * cos(uv$v))^2 + (params$R2 * sin(uv$v))^2)
    return(list(
      x = cbind(
        params$R1 * cos(uv$v) + params$r1 * cos(uv$u) * params$R1 * cos(uv$v) / denom,
        params$R2 * sin(uv$v) + params$r1 * cos(uv$u) * params$R2 * sin(uv$v) / denom,
        params$r2 * sin(uv$u)
      ),
      weights = rep(1 / q^2, q^2)
    ))
  }
  t_rule <- truth_gauss_rule(q, params$t_min, params$t_max)
  z_rule <- truth_gauss_rule(q, 0, params$height)
  ij <- expand.grid(i = seq_len(q), j = seq_len(q))
  t <- t_rule$nodes[ij$i]
  list(
    x = cbind(params$x_scale * t * cos(t), z_rule$nodes[ij$j], params$z_scale * t * sin(t)),
    weights = t_rule$weights[ij$i] * z_rule$weights[ij$j]
  )
}

# Leading eigenvalues of the probability-weighted Nystrom matrix W^{1/2} K W^{1/2}.
truth_nystrom_eigenvalues <- function(x, weights, K_builder, r_max) {
  K <- K_builder(x)
  sw <- sqrt(weights)
  A <- sweep(sweep(K, 1, sw, "*"), 2, sw, "*")
  get_top_eigenvalues(A, r_max)
}

#' Approximate population kernel eigenvalues by Nystrom quadrature
#'
#' Uses periodic quadrature for Ellipse and Torus and Gauss-Legendre quadrature
#' for Swiss Roll (factorizing the Gaussian kernel across the independent angle
#' and height coordinates). Refines until the maximum absolute change across
#' the first `r_max` eigenvalues stays below `tol` for two consecutive steps.
#'
#' @param model One of `"Ellipse"`, `"Torus"`, or `"Swissroll"`.
#' @param params List of geometric parameters.
#' @param signal Signal scale.
#' @param kernel Kernel type or custom kernel function.
#' @param h_fixed Bandwidth at which to evaluate the population operator.
#' @param r_max Number of leading eigenvalues.
#' @param grid_sizes Increasing sequence of node counts per parameter.
#' @param tol Convergence tolerance on maximum eigenvalue change.
#'
#' @return A list with `mode`, `h_fixed`, `truth_est`, `grid_size`,
#'   `max_change`, and `history`.
#' @export
estimate_eigenvalue_truth <- function(model, params = list(), signal = 1,
                                      kernel = "gaussian", h_fixed, r_max,
                                      grid_sizes = NULL, tol = 1e-6) {
  r_max <- as.integer(r_max)
  swiss_product <- model == "Swissroll" && identical(kernel, "gaussian")
  if (is.null(grid_sizes)) {
    grid_sizes <- if (model == "Ellipse" || swiss_product) {
      c(16L, 32L, 64L, 128L, 256L)
    } else {
      c(8L, 16L, 24L, 32L, 48L, 64L)
    }
  }
  grid_sizes <- as.integer(grid_sizes)
  K_builder_truth <- make_K_builder(kernel = kernel, h = h_fixed)

  eig_previous <- NULL
  stable_steps <- 0L
  history <- vector("list", length(grid_sizes))

  for (i in seq_along(grid_sizes)) {
    q <- grid_sizes[i]
    if (swiss_product) {
      # Tensor factorization of the Gaussian kernel over independent (t, height).
      t_rule <- truth_gauss_rule(q, params$t_min, params$t_max)
      z_rule <- truth_gauss_rule(q, 0, params$height)
      t <- t_rule$nodes
      plane <- cbind(params$x_scale * t * cos(t), params$z_scale * t * sin(t))
      eig_t <- truth_nystrom_eigenvalues(plane * signal, t_rule$weights, K_builder_truth, r_max)
      eig_z <- truth_nystrom_eigenvalues(
        matrix(z_rule$nodes * signal, ncol = 1), z_rule$weights, K_builder_truth, r_max
      )
      truth_est <- sort(as.vector(outer(eig_t, eig_z)), decreasing = TRUE)[seq_len(r_max)]
    } else {
      grid <- truth_grid(model, params, q)
      truth_est <- truth_nystrom_eigenvalues(grid$x * signal, grid$weights, K_builder_truth, r_max)
    }

    names(truth_est) <- paste0("eig_", seq_len(r_max))
    max_change <- if (is.null(eig_previous)) NA_real_ else max(abs(truth_est - eig_previous))
    history[[i]] <- data.frame(grid_size = q, t(truth_est), max_change = max_change)
    stable_steps <- if (!is.na(max_change) && max_change < tol) stable_steps + 1L else 0L

    if (stable_steps >= 2L) {
      return(list(
        mode = "eigenvalues",
        h_fixed = h_fixed,
        truth_est = truth_est,
        grid_size = q,
        max_change = max_change,
        history = do.call(rbind, history[seq_len(i)])
      ))
    }
    eig_previous <- truth_est
  }
  stop("Nystrom quadrature did not converge. Increase grid_sizes.", call. = FALSE)
}

#' Evaluate a scalar functional at the population eigenvalue target
#'
#' @param eig_truth_out Output from [estimate_eigenvalue_truth()].
#' @param f Scalar-valued function applied to `eig_truth_out$truth_est`.
#'
#' @return A list with `mode`, `h_fixed`, and `truth_est`.
#' @export
estimate_functional_truth <- function(eig_truth_out, f) {
  list(
    mode = "functional",
    h_fixed = eig_truth_out$h_fixed,
    truth_est = as.numeric(f(eig_truth_out$truth_est))
  )
}
