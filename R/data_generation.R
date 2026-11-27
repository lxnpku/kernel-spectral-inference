# Latent manifold generators for the three simulation models in Section 4.1.

generate_x_ellipse <- function(n, params, signal = 1) {
  u <- stats::runif(n, 0, 2 * pi)
  x <- cbind(params$a * cos(u), params$b * sin(u)) * signal
  colnames(x) <- c("x1", "x2")
  x
}

generate_x_torus <- function(n, params, signal = 1) {
  u <- stats::runif(n, 0, 2 * pi)
  v <- stats::runif(n, 0, 2 * pi)
  denom <- sqrt((params$R1 * cos(v))^2 + (params$R2 * sin(v))^2)
  nx <- params$R1 * cos(v) / denom
  ny <- params$R2 * sin(v) / denom
  x <- cbind(
    params$R1 * cos(v) + params$r1 * cos(u) * nx,
    params$R2 * sin(v) + params$r1 * cos(u) * ny,
    params$r2 * sin(u)
  ) * signal
  colnames(x) <- c("x1", "x2", "x3")
  x
}

generate_x_swiss <- function(n, params, signal = 1) {
  t <- stats::runif(n, params$t_min, params$t_max)
  h <- stats::runif(n, 0, params$height)
  x <- cbind(
    params$x_scale * t * cos(t),
    h,
    params$z_scale * t * sin(t)
  ) * signal
  colnames(x) <- c("x1", "x2", "x3")
  x
}

#' Generate latent manifold observations
#'
#' @param n Sample size.
#' @param model One of `"Ellipse"`, `"Torus"`, or `"Swissroll"`.
#' @param params List of geometric parameters.
#' @param signal Multiplicative signal scale (e.g., `n^(2/3)`).
#'
#' @return An `n` by `r` numeric matrix of latent vectors.
#' @export
generate_x <- function(n, model, params = list(), signal = 1) {
  generator <- switch(
    model,
    Ellipse   = generate_x_ellipse,
    Torus     = generate_x_torus,
    Swissroll = generate_x_swiss,
    stop("Unknown model: ", model, call. = FALSE)
  )
  generator(n = n, params = params, signal = signal)
}

# Zero-pad latent coordinates to dimension D and add i.i.d. N(0, sigma^2) noise.
embed_with_noise <- function(x, D, sigma = 0) {
  x <- as.matrix(x)
  n <- nrow(x)
  d <- ncol(x)
  y <- matrix(0, n, D)
  y[, seq_len(d)] <- x
  if (sigma > 0) {
    y <- y + matrix(stats::rnorm(n * D, sd = sigma), nrow = n, ncol = D)
  }
  colnames(y) <- paste0("y", seq_len(D))
  y
}

#' Generate noisy embedded observations for simulation studies
#'
#' @inheritParams generate_x
#' @param D Ambient dimension (`D >= ncol(x)`).
#' @param sigma Standard deviation of additive Gaussian noise.
#'
#' @return An `n` by `D` numeric matrix of noisy observations.
#' @export
generate_y <- function(n, model, params = list(), signal = 1, D, sigma = 0) {
  x_low <- generate_x(n = n, model = model, params = params, signal = signal)
  embed_with_noise(x = x_low, D = D, sigma = sigma)
}
