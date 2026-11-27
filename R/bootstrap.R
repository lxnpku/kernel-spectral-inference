# Resolve multiplier distribution (mean 1, standard deviation sigma_w).
resolve_w_sampler <- function(w_sampler, sigma_w = NULL) {
  if (is.function(w_sampler)) {
    if (is.null(sigma_w) || sigma_w <= 0) {
      stop("Custom w_sampler requires a positive sigma_w.", call. = FALSE)
    }
    return(list(fun = w_sampler, sigma_w = sigma_w))
  }
  switch(
    w_sampler,
    exp  = list(fun = function(n) stats::rexp(n, rate = 1), sigma_w = 1),
    unif = list(fun = function(n) stats::runif(n, min = 0, max = 2), sigma_w = sqrt(1 / 3)),
    stop("Unknown w_sampler. Use 'exp', 'unif', or a custom function.", call. = FALSE)
  )
}

# One mass-corrected weighted bootstrap draw for the top r_max eigenvalues.
# Returns lambda(W^{1/2} K W^{1/2}) / n - w_bar * lambda(K) / n
# (the negative of r_b in Eq. (3) of the paper).
boot_one_eigen <- function(K, r_max, w, eig_top_K = NULL) {
  n <- nrow(K)
  if (is.null(eig_top_K)) {
    eig_top_K <- get_top_eigenvalues(K, r_max)
  }
  w_bar <- mean(w)
  sw <- sqrt(w)
  M <- sweep(sweep(K, 1, sw, "*"), 2, sw, "*")
  M <- (M + t(M)) / 2
  eig_top_M <- get_top_eigenvalues(M, r_max)
  list(
    r_boot = as.numeric(eig_top_M / n - w_bar * eig_top_K / n),
    w_bar = w_bar
  )
}

#' Mass-corrected weighted bootstrap for leading kernel eigenvalues
#'
#' @param K Symmetric kernel matrix evaluated at the selected bandwidth.
#' @param r_max Number of leading eigenvalues.
#' @param B Number of bootstrap replications.
#' @param w_sampler Multiplier distribution: `"exp"`, `"unif"` (U(0, 2)), or a
#'   custom function `function(n)`.
#' @param sigma_w Standard deviation of the multipliers (only needed for a
#'   custom `w_sampler`).
#'
#' @return A list with plug-in eigenvalues `T_hat`, raw bootstrap fluctuations
#'   `r_boot`, mean weights `w_bar_boot`, and `sigma_w`.
#' @export
bootstrap_eigen_serial <- function(K, r_max, B, w_sampler = "exp", sigma_w = NULL) {
  K <- as.matrix(K)
  K <- (K + t(K)) / 2
  n <- nrow(K)
  r_max <- as.integer(r_max)
  B <- as.integer(B)
  sampler <- resolve_w_sampler(w_sampler, sigma_w)

  eig_top_K <- get_top_eigenvalues(K, r_max)
  boot_list <- replicate(
    B,
    boot_one_eigen(K = K, r_max = r_max, w = sampler$fun(n), eig_top_K = eig_top_K),
    simplify = FALSE
  )

  r_boot <- t(vapply(boot_list, `[[`, numeric(r_max), "r_boot"))
  w_bar_boot <- vapply(boot_list, `[[`, numeric(1), "w_bar")
  colnames(r_boot) <- paste0("eig_", seq_len(r_max))

  list(
    mode = "eigenvalues",
    T_hat = eig_top_K / n,
    r_boot = r_boot,
    w_bar_boot = w_bar_boot,
    sigma_w = sampler$sigma_w
  )
}

#' Apply a smooth scalar functional to eigenvalue bootstrap draws
#'
#' Computes `(f(lambda_boot / n) - f(w_bar * lambda_hat / n)) / sigma_w`,
#' i.e., `-r_b / sigma_w` in Eq. (3) of the paper.
#'
#' @param boot_out Output from [bootstrap_eigen_serial()].
#' @param f Scalar-valued function of the leading eigenvalue vector.
#'
#' @return A list with plug-in estimate `T_hat`, scaled bootstrap draws
#'   `r_boot`, and `sigma_w`.
#' @export
bootstrap_apply_f <- function(boot_out, f) {
  T_hat <- boot_out$T_hat
  r_boot <- boot_out$r_boot
  w_bar_boot <- boot_out$w_bar_boot
  sigma_w <- boot_out$sigma_w

  f_hat <- as.numeric(f(T_hat))
  f_boot <- vapply(seq_len(nrow(r_boot)), function(b) {
    lambda_K_scaled <- w_bar_boot[b] * T_hat
    lambda_M_over_n <- r_boot[b, ] + lambda_K_scaled
    as.numeric((f(lambda_M_over_n) - f(lambda_K_scaled)) / sigma_w)
  }, numeric(1))

  list(
    mode = "functional",
    T_hat = f_hat,
    r_boot = f_boot,
    sigma_w = sigma_w
  )
}
